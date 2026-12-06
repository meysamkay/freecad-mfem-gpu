// SPDX-License-Identifier: MIT
#include "distributed_contact.hpp"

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

json pose(MPI_Comm comm, int rank, int ranks, bool closed) {
  const double gap = closed ? -.1 : .1;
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
  const auto result = evaluate(comm, slaves, masters, penalty, padding);
  require(result.candidates.size() == (rank == opposite ? 2 : 0),
          "candidate ownership does not follow the slave facet");
  require(result.active_samples.size() == (rank == opposite && closed ? 3 : 0),
          "expected exactly one contact sample per active slave quadrature point");
  require(result.remote_contributions == (ranks == 2 && rank == opposite && closed ? 3 : 0),
          "unexpected remote force return count");

  const auto candidates = detail::gather(comm, result.candidates);
  const auto samples = detail::gather(comm, result.active_samples);
  const std::set<PairKey> expected_candidates{{slave_element, 0, master_a, 1},
                                              {slave_element, 0, master_b, 3}};
  require(candidates.size() == 2 &&
              std::set<PairKey>(candidates.begin(), candidates.end()) == expected_candidates,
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

  auto duplicates = masters;
  duplicates.push_back(masters.back());
  try {
    evaluate(comm, slaves, duplicates, penalty, padding);
    throw std::logic_error("duplicate owned facet was accepted");
  } catch (const std::invalid_argument &error) {
    require(std::string_view(error.what()).find("Duplicate") != std::string_view::npos,
            "wrong duplicate facet diagnostic");
  }

  json residual = json::object();
  for (const auto &[id, value] : by_id)
    residual[std::to_string(id)] = value;
  return {{"candidate_pairs", candidates},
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
    require((ranks == 1 && argc == 2) || (ranks == 2 && argc == 3),
            "usage: check_mpi_contact OUTPUT.json [ONE_RANK.json]");
    const json result{{"closed", pose(MPI_COMM_WORLD, rank, ranks, true)},
                      {"open", pose(MPI_COMM_WORLD, rank, ranks, false)}};
    if (rank == 0) {
      if (ranks == 2) {
        std::ifstream input(argv[2]);
        const auto one_rank = json::parse(input);
        for (const auto *stage : {"closed", "open"})
          for (const auto *field : {"candidate_pairs", "active_samples", "residual_by_id_N"})
            require(result.at(stage).at(field) == one_rank.at(stage).at(field),
                    "two-rank contact result differs from one rank");
      }
      std::ofstream output(argv[1]);
      require(bool(output << result.dump(2) << '\n'
                          << std::flush),
              "cannot write MPI contact result");
      const auto &closed = result["closed"];
      std::cout << ranks << " rank(s), pairs " << closed["candidate_pairs"].size()
                << ", active samples " << closed["active_samples"].size()
                << ", remote node contributions " << closed["remote_node_contributions"]
                << ", slave/master force " << closed["slave_force_N"] << '/'
                << closed["master_force_N"] << " N, serial error " << closed["max_serial_error_N"]
                << " N, net force " << closed["net_force_N"] << " N, net moment "
                << closed["net_moment_N_mm"]
                << " N mm\nPASS distributed Tri3 contact candidates, ownership and force balance\n";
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
