// SPDX-License-Identifier: MIT
#include "distributed_contact_broad_phase.hpp"

#include <mfem.hpp>

#include <fstream>
#include <iostream>

namespace {
using namespace distributed_contact;
using json = nlohmann::json;
constexpr Id master_a = 9000000011ULL, master_b = 9000000017ULL, slave_element = 9000000023ULL;
constexpr double penalty = 2000., padding = .5, tolerance = 1e-10;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

const job_reader::SurfaceContact serial{
    {{"slave", {{0, 0, {4, 5, 6}}}}, {"master", {{1, 1, {0, 1, 2}}, {2, 3, {0, 2, 3}}}}},
    {{"pair", 0, 1, penalty, padding}}};

Id vertex_id(std::size_t row) { return 5000000037ULL + 7 * row; }

std::string select_device(bool cuda, int rank, int ranks) {
  if (!cuda)
    return {};
#ifdef __CUDACC__
  using distributed_tet4::halo_detail::cuda_check;
  int count = 0;
  const auto status = cudaGetDeviceCount(&count);
  if (status != cudaSuccess || count < ranks)
    throw std::runtime_error(std::string("CUDA discovery ") + cudaGetErrorName(status) +
                             ", visible=" + std::to_string(count) +
                             ", required=" + std::to_string(ranks));
  cuda_check(cudaSetDevice(rank), "Select distributed contact device");
  cudaDeviceProp props{};
  cuda_check(cudaGetDeviceProperties(&props, rank), "Read distributed contact device identity");
  const char hex[] = "0123456789abcdef";
  std::string uuid;
  for (unsigned char byte : props.uuid.bytes) {
    uuid.push_back(hex[byte >> 4]);
    uuid.push_back(hex[byte & 15]);
  }
  return uuid;
#else
  (void)rank;
  (void)ranks;
  throw std::runtime_error("Distributed contact check was built without CUDA");
#endif
}

struct Metrics {
  std::array<char, 33> uuid{};
  StageWork work;
  double wall_s = 0.;
};

json pose(MPI_Comm comm, int rank, int ranks, bool cuda, const std::string &uuid, double gap) {
  const bool near = std::abs(gap) <= padding;
  const bool closed = near && gap < 0.;
  const std::vector<Position> positions{{0, 0, 0},     {2, 0, 0},      {2, 2, 0},     {0, 2, 0},
                                        {.5, .5, gap}, {.5, 1.5, gap}, {1.5, .5, gap}};
  const int opposite = ranks - 1;
  const std::array<int, 7> owners{0, 0, 0, opposite, opposite, opposite, opposite};
  const auto vertex = [&](std::size_t row) {
    return Vertex{vertex_id(row), owners[row], positions[row]};
  };
  // Deliberately mirror all facets as ghosts on the opposite rank. Invalid
  // stale ghost geometry must never reach search or quadrature.
  const auto facet = [&](Id id, int face, int owner, const std::array<int, 3> &nodes) {
    Facet result{id, face, owner, {vertex(nodes[0]), vertex(nodes[1]), vertex(nodes[2])}};
    if (owner != rank)
      for (auto &node : result.vertices)
        node.current_mm[2] += 10.;
    return result;
  };
  const std::vector<Facet> slaves{facet(slave_element, 0, opposite, {4, 5, 6})};
  const std::vector<Facet> masters{facet(master_b, 3, opposite, {0, 2, 3}),
                                   facet(master_a, 1, 0, {0, 1, 2})};
  const auto search = [&](const auto &contact, const auto &coordinates, StageWork &work) {
#ifdef __CUDACC__
    if (cuda)
      return cuda_candidates(contact, coordinates, work);
#else
    (void)work;
#endif
    return contact_search::broad_phase(contact, coordinates);
  };
  Metrics row;
  std::copy(uuid.begin(), uuid.end(), row.uuid.begin());
  const double start = MPI_Wtime();
  const auto result =
      evaluate_with_search(comm, slaves, masters, penalty, padding, search, row.work);
  row.wall_s = MPI_Wtime() - start;
  const auto &work = row.work;
  const bool on_device = cuda && rank == opposite;
  require(work.local_slaves == static_cast<unsigned>(rank == opposite),
          "wrong number of owner slave facets");
  constexpr std::size_t candidate_bytes = 3 * sizeof(std::uint32_t);
  require(on_device ? work.device_storage && work.launches == 2 && work.device_bytes > 0 &&
                          work.upload_bytes > 0 &&
                          work.download_bytes ==
                              sizeof(unsigned long long) + (near ? 2 * candidate_bytes : 0)
                    : !work.device_storage && work.launches == 0 && work.device_bytes == 0 &&
                          work.upload_bytes == 0 && work.download_bytes == 0,
          "wrong CUDA work, transfer or storage for the local slave count");
  std::vector<Metrics> measured(ranks);
  detail::mpi_check(
      MPI_Allgather(&row, sizeof(row), MPI_BYTE, measured.data(), sizeof(row), MPI_BYTE, comm));
  if (cuda && ranks == 2)
    require(measured[0].uuid != measured[1].uuid, "contact ranks selected the same CUDA device");

  const auto cpu = evaluate(comm, slaves, masters, penalty, padding);
  require(cpu.candidates == result.candidates && cpu.active_samples == result.active_samples &&
              cpu.remote_contributions == result.remote_contributions &&
              cpu.owned_residual_N == result.owned_residual_N,
          "candidate IDs, active IDs or nodal residual differ from accepted distributed CPU path");
  require(result.candidates.size() == (rank == opposite && near ? 2 : 0),
          "candidate ownership does not follow the slave facet");
  require(result.active_samples.size() == (rank == opposite && closed ? 3 : 0),
          "expected exactly one contact sample per active slave quadrature point");
  require(result.remote_contributions == (ranks == 2 && rank == opposite && closed ? 3 : 0),
          "unexpected remote force return count");

  const auto candidates = detail::gather(comm, result.candidates);
  const auto samples = detail::gather(comm, result.active_samples);
  const std::set<PairKey> expected_candidates{{slave_element, 0, master_a, 1},
                                              {slave_element, 0, master_b, 3}};
  require(near ? candidates.size() == 2 &&
                     std::set<PairKey>(candidates.begin(), candidates.end()) == expected_candidates
               : candidates.empty(),
          "duplicated or missing distributed pair key");
  std::set<Id> used_masters, used_quadrature;
  for (const auto &sample : samples) {
    used_masters.insert(sample[2]);
    used_quadrature.insert(sample[4]);
  }
  require(closed ? samples.size() == 3 && used_masters == std::set<Id>{master_a, master_b} &&
                       used_quadrature == std::set<Id>{0, 1, 2}
                 : samples.empty(),
          "master seam selection duplicated or lost a quadrature point");

  const auto expected = contact_search::assemble_linear_penalty_residual(serial, positions);
  std::vector<detail::Contribution> local;
  for (const auto &[id, value] : result.owned_residual_N) {
    const auto row = (id - vertex_id(0)) / 7;
    require(row < owners.size() && owners[row] == rank, "force returned to a nonowner");
    local.push_back({id, value});
  }
  const auto global = detail::gather(comm, local);
  std::map<Id, Position> by_id;
  double error = 0., slave_force = 0., master_force = 0.;
  Position force{}, moment{};
  for (const auto &[id, value] : global) {
    const auto row = (id - vertex_id(0)) / 7;
    require(by_id.emplace(id, value).second, "duplicate final force owner");
    for (int d = 0; d < 3; ++d) {
      error = std::max(error, std::abs(value[d] - expected.at(row)[d]));
      force[d] += value[d];
      const int a = (d + 1) % 3, b = (d + 2) % 3;
      moment[d] += positions[row][a] * value[b] - positions[row][b] * value[a];
    }
    if (row < 4)
      master_force -= value[2];
    else
      slave_force -= value[2];
  }
  const double target = closed ? 100. : 0.;
  const double force_error = std::hypot(force[0], force[1], force[2]);
  const double moment_error = std::hypot(moment[0], moment[1], moment[2]);
  require(by_id.size() == positions.size() && error <= tolerance && force_error <= tolerance &&
              moment_error <= tolerance && std::abs(slave_force - target) <= tolerance &&
              std::abs(master_force + target) <= tolerance,
          "distributed contact force, moment or serial parity failed");

  json rank_metrics = json::array();
  for (const auto &entry : measured) {
    const auto &m = entry.work;
    rank_metrics.push_back({{"uuid", entry.uuid.data()},
                            {"local_slaves", m.local_slaves},
                            {"broad_phase", cuda ? (m.device_storage ? "cuda" : "idle") : "cpu"},
                            {"device_storage_verified", m.device_storage},
                            {"kernel_launches", m.launches},
                            {"device_bytes", m.device_bytes},
                            {"upload_bytes", m.upload_bytes},
                            {"download_bytes", m.download_bytes},
                            {"mpi_facet_bytes", m.mpi_facet_bytes},
                            {"mpi_force_bytes", m.mpi_force_bytes},
                            {"wall_s", entry.wall_s},
                            {"facet_mpi_s", m.facet_mpi_s},
                            {"search_s", m.search_s},
                            {"launch_and_sync_s", m.kernels_s},
                            {"cpu_projection_and_scatter_s", m.projection_and_scatter_s},
                            {"force_mpi_s", m.force_mpi_s}});
  }
  json residual = json::object();
  for (const auto &[id, value] : by_id)
    residual[std::to_string(id)] = value;
  return {{"rank_metrics", rank_metrics},
          {"candidate_pairs", candidates},
          {"active_samples", samples},
          {"residual_by_id_N", residual},
          {"max_serial_error_N", error},
          {"slave_force_N", slave_force},
          {"master_force_N", master_force},
          {"net_force_N", force_error},
          {"net_moment_N_mm", moment_error},
          {"remote_node_contributions", closed && ranks == 2 ? 3 : 0}};
}
} // namespace

int main(int argc, char **argv) {
  mfem::Mpi::Init(argc, argv);
  const int rank = mfem::Mpi::WorldRank(), ranks = mfem::Mpi::WorldSize();
  try {
    const std::string mode = argc == 4 ? argv[1] : "";
    require((ranks == 1 || ranks == 2) && (mode == "cpu" || mode == "cuda"),
            "usage: check_mpi_contact_broad_phase cpu|cuda OUTPUT.json CPU_REFERENCE.json");
    const bool cuda = mode == "cuda";
    const auto uuid = select_device(cuda, rank, ranks);
    const json result{{"ranks", ranks},
                      {"requested_search_backend", mode},
                      {"projection_and_integration", "cpu"},
                      {"force_routing", "host_mpi"},
                      {"facet_exchange", "host_mpi"},
                      {"closed", pose(MPI_COMM_WORLD, rank, ranks, cuda, uuid, -.1)},
                      {"open", pose(MPI_COMM_WORLD, rank, ranks, cuda, uuid, .1)},
                      {"separated", pose(MPI_COMM_WORLD, rank, ranks, cuda, uuid, -.75)}};
    if (rank == 0) {
      std::ifstream input(argv[3]);
      const auto baseline = json::parse(input);
      for (const auto *stage : {"closed", "open"})
        for (const auto *field : {"candidate_pairs", "active_samples", "residual_by_id_N"})
          require(result.at(stage).at(field) == baseline.at(stage).at(field),
                  "contact result differs from the saved one-rank CPU result");
      std::ofstream output(argv[2]);
      require(bool(output << result.dump(2) << '\n'
                          << std::flush),
              "cannot write contact broad-phase result");
      const auto &closed = result.at("closed");
      std::cout << "PASS " << mode << ' ' << ranks << " rank(s) distributed Tri3 candidate stage"
                << "\nclosed stable pair IDs " << closed["candidate_pairs"]
                << ", active sample IDs " << closed["active_samples"] << ", serial error "
                << closed["max_serial_error_N"] << " N\n"
                << closed["rank_metrics"].dump(2) << '\n';
    }
  } catch (const std::exception &error) {
    std::cerr << "rank " << rank << ". " << error.what() << '\n';
    if (ranks > 1)
      MPI_Abort(MPI_COMM_WORLD, 1);
    mfem::Mpi::Finalize();
    return 1;
  }
  mfem::Mpi::Finalize();
  return 0;
}
