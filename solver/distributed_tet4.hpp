// SPDX-License-Identifier: MIT
#pragma once

#include <mfem.hpp>

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace distributed_tet4 {

using GlobalId = std::uint64_t;

struct Vertex {
  GlobalId id;
  int source_row, owner;
};

struct Element {
  GlobalId id;
  int source_row; // The owning rank is the rank storing this element.
};

namespace detail {

struct Layout {
  std::vector<int> element_ranks;
  std::vector<Vertex> vertices;
  std::vector<Element> elements;
};

inline Layout partition(const mfem::Mesh &source, const std::vector<GlobalId> &node_ids,
                        const std::vector<GlobalId> &element_ids, int rank, int ranks) {
  if (source.Dimension() != 3 || source.SpaceDimension() != 3 || source.GetNodes() ||
      source.Nonconforming() || ranks < 1 || ranks > source.GetNE() || rank < 0 || rank >= ranks)
    throw std::invalid_argument(
        "Partition requires a straight conforming Tet4 mesh and nonempty ranks");
  if (node_ids.size() != static_cast<std::size_t>(source.GetNV()) ||
      element_ids.size() != static_cast<std::size_t>(source.GetNE()) ||
      std::unordered_set<GlobalId>(node_ids.begin(), node_ids.end()).size() != node_ids.size() ||
      std::unordered_set<GlobalId>(element_ids.begin(), element_ids.end()).size() !=
          element_ids.size())
    throw std::invalid_argument("Partition requires one unique source ID per node and element");

  Layout layout;
  auto &assign = layout.element_ranks;
  assign.resize(source.GetNE());
  std::vector<int> order(source.GetNE());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
            [&](int a, int b) { return element_ids[a] < element_ids[b]; });
  const int base = source.GetNE() / ranks, extra = source.GetNE() % ranks;
  int element = 0;
  for (int owner = 0; owner < ranks; ++owner)
    for (int n = 0; n < base + (owner < extra); ++n)
      assign[order[element++]] = owner;

  std::vector<int> owners(source.GetNV(), ranks);
  std::vector<bool> present(source.GetNV(), false);
  mfem::Array<int> connectivity;
  for (int e = 0; e < source.GetNE(); ++e) {
    if (source.GetElementBaseGeometry(e) != mfem::Geometry::TETRAHEDRON)
      throw std::invalid_argument("Partition requires Tet4 elements");
    source.GetElementVertices(e, connectivity);
    for (int node : connectivity) {
      owners[node] = std::min(owners[node], assign[e]);
      if (assign[e] == rank)
        present[node] = true;
    }
    if (assign[e] == rank)
      layout.elements.push_back({element_ids[e], e});
  }
  for (int v = 0; v < source.GetNV(); ++v) {
    if (owners[v] == ranks)
      throw std::invalid_argument("Partition cannot assign an orphan vertex");
    if (present[v])
      layout.vertices.push_back({node_ids[v], v, owners[v]});
  }
  return layout;
}

inline Layout partition(MPI_Comm comm, const mfem::Mesh &source,
                        const std::vector<GlobalId> &node_ids,
                        const std::vector<GlobalId> &element_ids) {
  int rank = 0, ranks = 0;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &ranks);
  return partition(source, node_ids, element_ids, rank, ranks);
}
} // namespace detail

// Each rank supplies the same serial mesh and IDs. Identity is inherited
// from the source rows and stays independent of MPI/HYPRE numbering.
class Mesh {
public:
  Mesh(MPI_Comm comm, mfem::Mesh &source, const std::vector<GlobalId> &node_ids,
       const std::vector<GlobalId> &element_ids)
      : layout_(detail::partition(comm, source, node_ids, element_ids)),
        mesh_(comm, source, layout_.element_ranks.data()) {
    // The pinned conforming ParMesh constructor keeps source row order for
    // local vertices and elements. Check its topology before exposing IDs.
    if (vertices().size() != static_cast<std::size_t>(mesh_.GetNV()) ||
        elements().size() != static_cast<std::size_t>(mesh_.GetNE()))
      throw std::runtime_error("Parallel Tet4 mesh does not match the source layout");
    mfem::Array<int> local, original;
    for (int e = 0; e < mesh_.GetNE(); ++e) {
      mesh_.GetElementVertices(e, local);
      source.GetElementVertices(elements()[e].source_row, original);
      for (int k = 0; k < 4; ++k)
        if (vertices()[local[k]].source_row != original[k])
          throw std::runtime_error(
              "Parallel Tet4 connectivity does not preserve the source layout");
    }
  }

  // The mapping describes this fixed mesh. Repartitioning or refinement
  // requires rebuilding the mesh and its source IDs.
  mfem::ParMesh &parallel_mesh() { return mesh_; }
  const std::vector<Vertex> &vertices() const { return layout_.vertices; }
  const std::vector<Element> &elements() const { return layout_.elements; }

private:
  detail::Layout layout_;
  mfem::ParMesh mesh_;
};

} // namespace distributed_tet4
