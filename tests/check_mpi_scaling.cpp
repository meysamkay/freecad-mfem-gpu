// SPDX-License-Identifier: MIT
#include "distributed_contact.hpp"
#include "distributed_tet4_halo.hpp"

#include <nlohmann/json.hpp>
#include <sys/resource.h>

#include <fstream>
#include <iostream>

namespace {
struct Measurement {
  double wall_s = 0., mpi_s = 0.;
  std::uint64_t off_rank_bytes = 0;
  int bulk_collectives = 0;
};
Measurement *record = nullptr;
} // namespace

// Keep the existing operators intact. Profile the two bulk MPI calls used
// by the halo and contact paths. Bytes are logical payload, excluding self.
extern "C" int MPI_Alltoallv(const void *send, const int counts[], const int offsets[],
                             MPI_Datatype type, void *receive, const int recv_counts[],
                             const int recv_offsets[], MPI_Datatype recv_type, MPI_Comm comm) {
  const double start = record ? MPI_Wtime() : 0.;
  const int status = PMPI_Alltoallv(send, counts, offsets, type, receive, recv_counts, recv_offsets,
                                    recv_type, comm);
  if (record) {
    record->mpi_s += MPI_Wtime() - start;
    ++record->bulk_collectives;
    int rank = 0, ranks = 0, bytes = 0;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &ranks);
    MPI_Type_size(type, &bytes);
    for (int peer = 0; peer < ranks; ++peer)
      if (peer != rank)
        record->off_rank_bytes += static_cast<std::uint64_t>(bytes) * counts[peer];
  }
  return status;
}

extern "C" int MPI_Allgatherv(const void *send, int count, MPI_Datatype type, void *receive,
                              const int counts[], const int offsets[], MPI_Datatype recv_type,
                              MPI_Comm comm) {
  const double start = record ? MPI_Wtime() : 0.;
  const int status = PMPI_Allgatherv(send, count, type, receive, counts, offsets, recv_type, comm);
  if (record) {
    record->mpi_s += MPI_Wtime() - start;
    ++record->bulk_collectives;
    int ranks = 0, bytes = 0;
    MPI_Comm_size(comm, &ranks);
    MPI_Type_size(type, &bytes);
    record->off_rank_bytes += static_cast<std::uint64_t>(bytes) * count * (ranks - 1);
  }
  return status;
}

namespace {
using json = nlohmann::json;
constexpr int repetitions = 24;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

template <typename Run> Measurement measure(const Run &run) {
  Measurement sample;
  MPI_Barrier(MPI_COMM_WORLD);
  const double start = MPI_Wtime();
  record = &sample;
  try {
    for (int i = 0; i < repetitions; ++i)
      run();
  } catch (...) {
    record = nullptr;
    throw;
  }
  record = nullptr;
  sample.wall_s = MPI_Wtime() - start;
  require(sample.wall_s >= sample.mpi_s && sample.bulk_collectives == 2 * repetitions,
          "incomplete bulk collective measurement");
  return sample;
}

json metric(const Measurement &sample) {
  return {{"seconds", sample.wall_s},
          {"bulk_mpi_seconds", sample.mpi_s},
          {"off_rank_payload_bytes", sample.off_rank_bytes},
          {"bulk_collectives", sample.bulk_collectives}};
}

std::string choose_cuda(bool cuda, int rank, int ranks) {
  if (!cuda)
    return {};
#ifdef __CUDACC__
  using distributed_tet4::halo_detail::cuda_check;
  int devices = 0;
  const auto status = cudaGetDeviceCount(&devices);
  if (status != cudaSuccess || devices < ranks)
    throw std::runtime_error(std::string("CUDA discovery ") + cudaGetErrorName(status) +
                             ", visible=" + std::to_string(devices) +
                             ", required=" + std::to_string(ranks));
  cuda_check(cudaSetDevice(rank), "Select rank GPU");
  cudaDeviceProp info{};
  cuda_check(cudaGetDeviceProperties(&info, rank), "Read GPU UUID");
  constexpr char hex[] = "0123456789abcdef";
  std::string uuid;
  for (unsigned char byte : info.uuid.bytes) {
    uuid += hex[byte >> 4];
    uuid += hex[byte & 15];
  }
  return uuid;
#else
  (void)rank;
  (void)ranks;
  throw std::runtime_error("Scaling check was built without CUDA");
#endif
}

std::size_t free_cuda_bytes(bool cuda) {
#ifdef __CUDACC__
  if (cuda) {
    std::size_t available = 0, total = 0;
    distributed_tet4::halo_detail::cuda_check(cudaMemGetInfo(&available, &total),
                                              "Read CUDA memory");
    return available;
  }
#else
  (void)cuda;
#endif
  return 0;
}

double displacement(const double *p, int c) {
  return .01 * (c + 1) * (p[0] * p[0] + p[1] * p[2]) + .03 * p[c];
}

json structure(bool cuda, int rank, int ranks) {
  using namespace distributed_tet4;
  auto source = mfem::Mesh::MakeCartesian3D(16, 8, 8, mfem::Element::TETRAHEDRON, 2., 1., 1.);
  std::vector<GlobalId> node_ids(source.GetNV()), element_ids(source.GetNE());
  std::iota(node_ids.begin(), node_ids.end(), 5000000000ULL);
  std::iota(element_ids.begin(), element_ids.end(), 9000000000ULL);
  Mesh mesh(MPI_COMM_WORLD, source, node_ids, element_ids);
  const auto before = free_cuda_bytes(cuda);
  HaloElasticity action(mesh, 400., 300., cuda ? Backend::cuda : Backend::cpu);
  const auto after = free_cuda_bytes(cuda);
  std::vector<double> x(3 * mesh.vertices().size(), std::numeric_limits<double>::quiet_NaN());
  for (std::size_t i = 0; i < mesh.vertices().size(); ++i)
    if (mesh.vertices()[i].owner == rank)
      for (int c = 0; c < 3; ++c)
        x[3 * i + c] = displacement(source.GetVertex(mesh.vertices()[i].source_row), c);
  const std::vector<double> *y = &action.apply(x);
  const auto sample = measure([&] { y = &action.apply(x); });
  const auto work = action.work();
  require(sample.off_rank_bytes ==
              repetitions * sizeof(double) * (work.forward_values + work.reverse_values),
          "structural MPI payload disagrees with the halo plan");
  require((cuda && work.device_kernel_launches > 0) || (!cuda && work.device_kernel_launches == 0),
          "unexpected structural kernel count");

  rusage usage{};
  require(getrusage(RUSAGE_SELF, &usage) == 0, "cannot sample process peak RSS");
  auto row = metric(sample);
  row["backend"] = cuda ? "cuda" : "cpu";
  row["transport"] = cuda ? "host_staged_mpi" : "host_mpi";
  row["host_process_peak_rss_KiB"] = usage.ru_maxrss;
  row["local_elements"] = mesh.elements().size();
  row["local_vertices"] = mesh.vertices().size();
  row["kernel_launches_per_action"] = work.device_kernel_launches;
  row["device_storage_verified"] = cuda;
  if (cuda) {
    // These are exactly the Buffer allocations for matrices, maps, x/y
    // and the two halo row/value buffers. Free-memory samples include context.
    const auto slots = (work.forward_values + work.reverse_values) / 3;
    row["device_operator_buffer_bytes"] =
        mesh.elements().size() * (144 * sizeof(double) + 12 * sizeof(int)) +
        mesh.vertices().size() * 6 * sizeof(double) + slots * (3 * sizeof(double) + sizeof(int));
    row["device_free_before_operator_bytes"] = before;
    row["device_free_after_operator_bytes"] = after;
  }

  std::vector<double> local(3 * source.GetNV(), 0.), global(local.size());
  for (std::size_t i = 0; i < mesh.vertices().size(); ++i)
    for (int c = 0; c < 3; ++c) {
      const double value = (*y)[3 * i + c];
      require(std::isfinite(value), "nonfinite distributed structural action");
      if (mesh.vertices()[i].owner == rank)
        local[3 * mesh.vertices()[i].source_row + c] = value;
      else
        require(value == 0., "ghost output was retained");
    }
  MPI_Reduce(local.data(), global.data(), global.size(), MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  if (rank == 0) {
    mfem::H1_FECollection basis(1, 3);
    mfem::FiniteElementSpace space(&source, &basis, 3);
    mfem::ConstantCoefficient lambda(400.), mu(300.);
    mfem::BilinearForm form(&space);
    form.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
    form.Assemble();
    form.Finalize();
    mfem::Vector u(space.GetVSize()), force(space.GetVSize());
    mfem::Array<int> dof;
    for (int v = 0; v < source.GetNV(); ++v) {
      space.GetVertexDofs(v, dof);
      for (int c = 0; c < 3; ++c)
        u[space.DofToVDof(dof[0], c)] = displacement(source.GetVertex(v), c);
    }
    form.Mult(u, force);
    double error = 0.;
    json by_id = json::object();
    for (int v = 0; v < source.GetNV(); ++v) {
      space.GetVertexDofs(v, dof);
      for (int c = 0; c < 3; ++c)
        error = std::max(error, std::abs(force[space.DofToVDof(dof[0], c)] - global[3 * v + c]));
      by_id[std::to_string(node_ids[v])] = {global[3 * v], global[3 * v + 1], global[3 * v + 2]};
    }
    require(error <= 1e-9 && force.Normlinf() > 1e-4, "structural action differs from serial CPU");
    row["max_serial_error_N"] = error;
    row["force_by_id_N"] = std::move(by_id);
  }
  require(ranks == 2 || sample.off_rank_bytes == 0, "one rank received off-rank data");
  return row;
}

json contact(int rank, int ranks) {
  using namespace distributed_contact;
  const int other = ranks - 1;
  const std::vector<Facet> master{
      {1, 0, 0, {{{1, 0, {0., 0., 0.}}, {2, 0, {2., 0., 0.}}, {3, 0, {0., 2., 0.}}}}}};
  const std::vector<Facet> slave{
      {2,
       0,
       other,
       {{{4, other, {.25, .25, -.1}}, {5, other, {.25, .75, -.1}}, {6, other, {.75, .25, -.1}}}}}};
  const auto run = [&] { return evaluate(MPI_COMM_WORLD, slave, master, 2000., .5); };
  auto result = run();
  const auto sample = measure([&] { result = run(); });
  require(result.active_samples.size() == (rank == other ? 3 : 0),
          "invalid contact quadrature count");
  double forces[2]{}, totals[2]{};
  for (const auto &[id, value] : result.owned_residual_N)
    forces[id >= 4] -= value[2];
  MPI_Allreduce(forces, totals, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  require(std::abs(totals[0] + 25.) <= 1e-10 && std::abs(totals[1] - 25.) <= 1e-10,
          "distributed contact forces did not balance");
  require(ranks == 2 ? sample.off_rank_bytes > 0 : sample.off_rank_bytes == 0,
          "unexpected contact payload");
  auto row = metric(sample);
  row["backend"] = "cpu";
  row["master_and_slave_force_N"] = {totals[0], totals[1]};
  row["owned_candidates"] = result.candidates.size();
  row["remote_node_contributions"] = result.remote_contributions;
  return row;
}

json gather_rows(const json &row, int rank, int ranks) {
  const std::string data = row.dump();
  const int size = data.size();
  std::vector<int> sizes(ranks), offsets(ranks);
  MPI_Gather(&size, 1, MPI_INT, sizes.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
  std::partial_sum(sizes.begin(), sizes.end() - 1, offsets.begin() + 1);
  std::vector<char> buffer(std::accumulate(sizes.begin(), sizes.end(), 0));
  MPI_Gatherv(data.data(), size, MPI_CHAR, buffer.data(), sizes.data(), offsets.data(), MPI_CHAR, 0,
              MPI_COMM_WORLD);
  auto result = json::array();
  if (rank == 0)
    for (int r = 0; r < ranks; ++r)
      result.push_back(
          json::parse(buffer.data() + offsets[r], buffer.data() + offsets[r] + sizes[r]));
  return result;
}
} // namespace

int main(int argc, char **argv) {
  mfem::Mpi::Init(argc, argv);
  const int rank = mfem::Mpi::WorldRank(), ranks = mfem::Mpi::WorldSize();
  try {
    const std::string mode = argc == 3 ? argv[1] : "";
    require((mode == "cpu" || mode == "cuda") && (ranks == 1 || ranks == 2),
            "usage: check_mpi_scaling cpu|cuda RESULT.json");
    const bool cuda = mode == "cuda";
    const auto uuid = choose_cuda(cuda, rank, ranks);
    auto elasticity = structure(cuda, rank, ranks);
    json fields;
    if (rank == 0) {
      fields = std::move(elasticity["force_by_id_N"]);
      elasticity.erase("force_by_id_N");
    }
    const auto rows = gather_rows(
        {{"gpu_uuid", uuid}, {"structure", elasticity}, {"contact", contact(rank, ranks)}}, rank,
        ranks);
    if (rank == 0) {
      if (cuda && ranks == 2)
        require(rows[0]["gpu_uuid"] != rows[1]["gpu_uuid"], "CUDA ranks share a device UUID");
      const json result{{"ranks", ranks},
                        {"repetitions", repetitions},
                        {"rank_metrics", rows},
                        {"structural_force_by_id_N", fields}};
      std::ofstream output(argv[2]);
      require(bool(output << result.dump(2) << '\n' << std::flush), "cannot save scaling result");
      std::cout << "PASS " << mode << ' ' << ranks
                << " rank(s) structural and CPU contact measurements\n"
                << rows.dump(2) << '\n';
    }
  } catch (const std::exception &error) {
    std::cerr << "rank " << rank << ". " << error.what() << '\n';
    if (ranks > 1)
      MPI_Abort(MPI_COMM_WORLD, 1);
    else
      mfem::Mpi::Finalize();
    return 1;
  }
  mfem::Mpi::Finalize();
  return 0;
}
