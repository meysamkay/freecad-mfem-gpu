// SPDX-License-Identifier: MIT
#pragma once

#include "contact_penalty.hpp"

#include <mpi.h>

#include <climits>
#include <type_traits>

namespace distributed_contact {

using Id = std::uint64_t;
using Position = contact_search::Position;
using PairKey = std::array<Id, 4>;   // Slave element/face, master element/face.
using SampleKey = std::array<Id, 5>; // Pair followed by the slave quadrature index.

struct Vertex {
  Id id;
  int owner;
  Position current_mm;
};

struct Facet {
  Id element;
  int face, owner;
  std::array<Vertex, 3> vertices;
};

struct Result {
  std::vector<PairKey> candidates;
  std::vector<SampleKey> active_samples;
  std::map<Id, Position> owned_residual_N;
  int remote_contributions = 0;
};

namespace detail {

inline void mpi_check(int status) {
  if (status != MPI_SUCCESS)
    throw std::runtime_error("Distributed contact MPI exchange failed");
}

// Bounded CPU reference for homogeneous ranks. The replicated exchange
// carries only owner records, which use the same trivial layout on all ranks.
template <typename Record>
std::vector<Record> gather(MPI_Comm comm, const std::vector<Record> &local) {
  static_assert(std::is_trivially_copyable_v<Record>);
  if (local.size() > INT_MAX / sizeof(Record))
    throw std::length_error("Distributed contact exceeds MPI byte counts");
  int ranks = 0;
  mpi_check(MPI_Comm_size(comm, &ranks));
  const int bytes = static_cast<int>(local.size() * sizeof(Record));
  std::vector<int> counts(ranks), offsets(ranks);
  mpi_check(MPI_Allgather(&bytes, 1, MPI_INT, counts.data(), 1, MPI_INT, comm));
  int total = 0;
  for (int rank = 0; rank < ranks; ++rank) {
    if (counts[rank] > INT_MAX - total)
      throw std::length_error("Distributed contact exceeds MPI byte offsets");
    offsets[rank] = total;
    total += counts[rank];
  }
  std::vector<Record> gathered(total / sizeof(Record));
  mpi_check(MPI_Allgatherv(local.data(), bytes, MPI_BYTE, gathered.data(), counts.data(),
                           offsets.data(), MPI_BYTE, comm));
  return gathered;
}

struct FacetRecord {
  Facet facet;
  int side; // 0 for slave, 1 for master.
};

struct Contribution {
  Id node;
  Position residual_N;
};

} // namespace detail

// One explicit, frictionless Tri3 interface. A slave facet's element owner
// owns each directed candidate and decides the closest eligible master for
// each of its quadrature points. Ghost facet copies never participate.
inline Result evaluate(MPI_Comm comm, const std::vector<Facet> &slaves,
                       const std::vector<Facet> &masters, double penalty_N_per_mm3,
                       double search_distance_mm) {
  int rank = 0, ranks = 0;
  detail::mpi_check(MPI_Comm_rank(comm, &rank));
  detail::mpi_check(MPI_Comm_size(comm, &ranks));
  std::vector<detail::FacetRecord> local;
  for (int side = 0; side < 2; ++side)
    for (const auto &facet : side == 0 ? slaves : masters) {
      if (facet.owner < 0 || facet.owner >= ranks)
        throw std::invalid_argument("Invalid contact facet owner");
      if (facet.owner == rank)
        local.push_back({facet, side});
    }
  auto facets = detail::gather(comm, local);
  std::sort(facets.begin(), facets.end(), [](const auto &a, const auto &b) {
    return std::tie(a.facet.element, a.facet.face) < std::tie(b.facet.element, b.facet.face);
  });

  std::map<Id, std::size_t> rows;
  std::vector<Vertex> vertices;
  std::vector<Position> positions;
  job_reader::SurfaceContact contact{{{"slave", {}}, {"master", {}}},
                                     {{"pair", 0, 1, penalty_N_per_mm3, search_distance_mm}}};
  std::array<std::vector<std::array<Id, 2>>, 2> keys;
  for (std::size_t i = 0; i < facets.size(); ++i) {
    const auto &[facet, side] = facets[i];
    if (facet.face < 0 || facet.face >= 4 ||
        (i > 0 && facet.element == facets[i - 1].facet.element &&
         facet.face == facets[i - 1].facet.face))
      throw std::invalid_argument("Duplicate or invalid contact facet identity");
    auto connectivity = std::vector<std::size_t>{};
    for (const auto &vertex : facet.vertices) {
      if (vertex.owner < 0 || vertex.owner >= ranks)
        throw std::invalid_argument("Invalid contact vertex owner");
      const auto [at, inserted] = rows.emplace(vertex.id, rows.size());
      const auto row = at->second;
      if (inserted) {
        vertices.push_back(vertex);
        positions.push_back(vertex.current_mm);
      } else if (vertices[row].owner != vertex.owner || positions[row] != vertex.current_mm) {
        throw std::invalid_argument("Inconsistent shared contact vertex");
      }
      connectivity.push_back(row);
    }
    if (side == 0 && facet.owner != rank)
      continue;
    contact.surfaces[side].facets.push_back({i, facet.face, std::move(connectivity)});
    keys[side].push_back({facet.element, static_cast<Id>(facet.face)});
  }

  Result result;
  const auto key = [&](std::size_t s, std::size_t m) -> PairKey {
    return {keys[0][s][0], keys[0][s][1], keys[1][m][0], keys[1][m][1]};
  };
  const auto candidates = contact_search::broad_phase(contact, positions);
  for (const auto &[s, m] : candidates[0])
    result.candidates.push_back(key(s, m));
  std::vector<contact_search::detail::WidePosition> residual(rows.size());
  contact_search::detail::visit_linear_contact(
      contact, positions,
      [&](const auto &id, const auto &slave, const auto &master, const auto &slave_weights,
          const auto &master_weights, const auto &normal, auto gap, auto area, const auto &pair) {
        if (gap < 0.) {
          const auto pair_key = key(id.slave_face, id.master_face);
          result.active_samples.push_back(
              {pair_key[0], pair_key[1], pair_key[2], pair_key[3], id.quadrature});
          contact_search::detail::scatter_penalty<3>(residual, slave, master, slave_weights,
                                                     master_weights, normal,
                                                     pair.penalty_N_per_mm3 * gap * area);
        }
      },
      &candidates);
  const auto values = contact_search::detail::checked_penalty_residual(residual);
  std::vector<detail::Contribution> contributions;
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (values[i] != Position{}) {
      contributions.push_back({vertices[i].id, values[i]});
      result.remote_contributions += vertices[i].owner != rank;
    }
    if (vertices[i].owner == rank)
      result.owned_residual_N.emplace(vertices[i].id, Position{});
  }
  for (const auto &value : detail::gather(comm, contributions)) {
    const auto owned = result.owned_residual_N.find(value.node);
    if (owned != result.owned_residual_N.end())
      for (int d = 0; d < 3; ++d) {
        owned->second[d] += value.residual_N[d];
        if (!std::isfinite(owned->second[d]))
          throw std::runtime_error("Distributed contact residual exceeds the numeric range");
      }
  }
  return result;
}

} // namespace distributed_contact
