// SPDX-License-Identifier: MIT
#include "distributed_tet4.hpp"

#include <nlohmann/json.hpp>

#include <fstream>
#include <iostream>
#include <memory>

namespace {
using json = nlohmann::json;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

double displacement(const double *point, int component) {
  const double x = point[0], y = point[1], z = point[2];
  return .01 * (component + 1) * (x * x + .5 * x * y + z) - .004 * (2 - component) * y * z;
}

json check(MPI_Comm comm, int rank, int ranks) {
  using distributed_tet4::GlobalId;
  auto source = mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::TETRAHEDRON, 2., 1., 1.);
  std::vector<GlobalId> node_ids(source.GetNV()), element_ids(source.GetNE());
  for (int v = 0; v < source.GetNV(); ++v)
    node_ids[v] = 5000000001ULL + 31 * (source.GetNV() - v);
  for (int e = 0; e < source.GetNE(); ++e)
    element_ids[e] = 9000000009ULL + 37 * (source.GetNE() - e);

  distributed_tet4::Mesh distributed(comm, source, node_ids, element_ids);
  auto &mesh = distributed.parallel_mesh();
  mfem::H1_FECollection basis(1, 3);
  mfem::ParFiniteElementSpace space(&mesh, &basis, 3);
  require(space.GlobalTrueVSize() == 3 * source.GetNV(), "global P1 DOF count is wrong");
  mfem::ConstantCoefficient lambda(400.), mu(300.);
  mfem::ParBilinearForm form(&space);
  form.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
  form.Assemble();
  form.Finalize();
  const std::unique_ptr<mfem::HypreParMatrix> matrix(form.ParallelAssemble());

  mfem::Vector x(space.GetTrueVSize()), y(space.GetTrueVSize());
  std::vector<int> member(source.GetNV(), 0), owner(source.GetNV(), 0),
      element_seen(source.GetNE(), 0);
  std::vector<int> tdofs(3 * source.GetNV(), -1);
  std::vector<bool> true_seen(x.Size(), false);
  mfem::Array<int> dofs;
  require(mesh.GetNE() == source.GetNE() / ranks, "element partition is not balanced");
  for (const auto &element : distributed.elements()) {
    require(element.id == element_ids[element.source_row], "element ID was renumbered");
    require((source.GetNE() - 1 - element.source_row) / mesh.GetNE() == rank,
            "element ownership does not follow stable ID order");
    element_seen[element.source_row] = 1;
  }
  for (int i = 0; i < mesh.GetNV(); ++i) {
    const auto vertex = distributed.vertices()[i];
    const int row = vertex.source_row;
    require(vertex.id == node_ids[row], "vertex ID was renumbered");
    member[row] = 1;
    owner[row] = vertex.owner == rank ? 1 : 0;
    space.GetVertexDofs(i, dofs);
    require(dofs.Size() == 1, "expected a vertex-nodal P1 space");
    for (int c = 0; c < 3; ++c) {
      const int tdof = space.GetLocalTDofNumber(space.DofToVDof(dofs[0], c));
      require((tdof >= 0) == (vertex.owner == rank), "vertex owner disagrees with MFEM true DOF");
      if (tdof >= 0) {
        require(tdof < x.Size() && !true_seen[tdof], "invalid or repeated local true DOF");
        true_seen[tdof] = true;
        tdofs[3 * row + c] = tdof;
        x[tdof] = displacement(source.GetVertex(row), c);
      }
    }
  }
  require(std::all_of(true_seen.begin(), true_seen.end(), [](bool seen) { return seen; }),
          "local true DOF coverage is incomplete");
  matrix->Mult(x, y);

  std::vector<double> local_force(tdofs.size(), 0.), force(tdofs.size());
  for (std::size_t i = 0; i < tdofs.size(); ++i)
    if (tdofs[i] >= 0)
      local_force[i] = y[tdofs[i]];
  std::vector<int> vertex_members(member.size()), vertex_owners(owner.size()),
      element_owners(element_seen.size());
  MPI_Reduce(local_force.data(), force.data(), static_cast<int>(force.size()), MPI_DOUBLE, MPI_SUM,
             0, comm);
  MPI_Reduce(member.data(), vertex_members.data(), source.GetNV(), MPI_INT, MPI_SUM, 0, comm);
  MPI_Reduce(owner.data(), vertex_owners.data(), source.GetNV(), MPI_INT, MPI_SUM, 0, comm);
  MPI_Reduce(element_seen.data(), element_owners.data(), source.GetNE(), MPI_INT, MPI_SUM, 0, comm);
  const int local_counts[]{mesh.GetNE(), x.Size() / 3};
  std::vector<int> rank_counts(2 * ranks);
  MPI_Gather(local_counts, 2, MPI_INT, rank_counts.data(), 2, MPI_INT, 0, comm);
  if (rank != 0)
    return {};

  mfem::FiniteElementSpace serial_space(&source, &basis, 3);
  mfem::BilinearForm serial(&serial_space);
  serial.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
  serial.Assemble();
  serial.Finalize();
  mfem::Vector serial_x(serial_space.GetVSize()), serial_y(serial_space.GetVSize());
  for (int v = 0; v < source.GetNV(); ++v) {
    serial_space.GetVertexDofs(v, dofs);
    for (int c = 0; c < 3; ++c)
      serial_x[serial_space.DofToVDof(dofs[0], c)] = displacement(source.GetVertex(v), c);
  }
  serial.Mult(serial_x, serial_y);

  json nodes = json::object();
  double error = 0., norm = 0.;
  int shared = 0;
  for (int v = 0; v < source.GetNV(); ++v) {
    require(vertex_owners[v] == 1 && vertex_members[v] > 0, "wrong number of node owners");
    shared += vertex_members[v] > 1;
    serial_space.GetVertexDofs(v, dofs);
    for (int c = 0; c < 3; ++c) {
      const double actual = force[3 * v + c];
      require(std::isfinite(actual), "nonfinite distributed action");
      error = std::max(error, std::abs(actual - serial_y[serial_space.DofToVDof(dofs[0], c)]));
      norm = std::max(norm, std::abs(actual));
    }
    nodes[std::to_string(node_ids[v])] = {force[3 * v], force[3 * v + 1], force[3 * v + 2]};
  }
  for (int count : element_owners)
    require(count == 1, "element must have exactly one owner");
  require(shared == (ranks == 1 ? 0 : 4), "unexpected shared interface size");
  require(norm > 1. && error <= 1e-10,
          "distributed elasticity action differs from serial assembly");
  return {{"ranks", ranks},
          {"element_and_vertex_owner_counts_by_rank",
           [&] {
             json counts = json::array();
             for (int p = 0; p < ranks; ++p)
               counts.push_back({rank_counts[2 * p], rank_counts[2 * p + 1]});
             return counts;
           }()},
          {"shared_nodes", shared},
          {"element_ids", element_ids},
          {"force_by_node_id_N", nodes},
          {"max_serial_action_error_N", error}};
}

void compare(const json &actual, const json &reference) {
  require(actual.at("ranks") == 2 && reference.at("ranks") == 1,
          "expected two-rank and one-rank results");
  require(actual.at("element_ids") == reference.at("element_ids"),
          "element IDs differ across rank counts");
  const auto &nodes = actual.at("force_by_node_id_N");
  const auto &old = reference.at("force_by_node_id_N");
  require(nodes.size() == old.size(), "node ID count changed with rank count");
  double error = 0.;
  for (const auto &[id, value] : nodes.items())
    for (int c = 0; c < 3; ++c)
      error = std::max(error, std::abs(value[c].get<double>() - old.at(id)[c].get<double>()));
  require(error <= 1e-10, "two-rank action differs from the one-rank reference");
  std::cout << "two-rank versus one-rank maximum error " << error << " N\n";
}
} // namespace

int main(int argc, char **argv) {
  mfem::Mpi::Init(argc, argv);
  mfem::Hypre::Init();
  const int rank = mfem::Mpi::WorldRank(), ranks = mfem::Mpi::WorldSize();
  try {
    require((ranks == 1 && argc == 2) || (ranks == 2 && argc == 3),
            "usage: check_mpi_partition OUTPUT.json [ONE_RANK_REFERENCE.json]");
    const auto result = check(MPI_COMM_WORLD, rank, ranks);
    if (rank == 0) {
      if (ranks == 2) {
        std::ifstream input(argv[2]);
        compare(result, json::parse(input));
      }
      std::ofstream output(argv[1]);
      require(bool(output << result.dump(2) << '\n' << std::flush), "could not write MPI result");
      std::cout << ranks << " rank(s), " << result.at("shared_nodes")
                << " shared nodes, maximum serial action error "
                << result.at("max_serial_action_error_N")
                << " N\nPASS MPI Tet4 partition, stable IDs, ownership and CPU action\n";
    }
  } catch (const std::exception &error) {
    std::cerr << "rank " << rank << ". " << error.what() << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
    return 1;
  }
  mfem::Hypre::Finalize();
  mfem::Mpi::Finalize();
  return 0;
}
