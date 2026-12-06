// SPDX-License-Identifier: MIT
#pragma once

#include "distributed_contact.hpp"

#ifdef __CUDACC__
#include "contact_broad_phase_cuda.cuh"
#include "distributed_tet4_halo.hpp"
#endif

namespace distributed_contact {

struct StageWork {
  std::size_t local_slaves = 0, mpi_facet_bytes = 0, mpi_force_bytes = 0;
  std::size_t device_bytes = 0, upload_bytes = 0, download_bytes = 0;
  int launches = 0;
  bool device_storage = false;
  double facet_mpi_s = 0., search_s = 0., kernels_s = 0., projection_and_scatter_s = 0.,
         force_mpi_s = 0.;
};

#ifdef __CUDACC__
inline std::vector<std::vector<contact_search::FacetPair>>
cuda_candidates(const job_reader::SurfaceContact &contact, const std::vector<Position> &positions,
                StageWork &work) {
  using namespace contact_search::device;
  using distributed_tet4::Backend;
  using distributed_tet4::halo_detail::Buffer;
  using distributed_tet4::halo_detail::cuda_check;
  if (contact.pairs.size() != 1 || contact.surfaces.size() != 2)
    throw std::invalid_argument("Distributed CUDA broad phase requires one explicit pair");
  const auto &pair = contact.pairs.at(0);
  if (pair.slave != 0 || pair.master != 1 || pair.self_contact || pair.initial_gap_offset_mm != 0.)
    throw std::invalid_argument("Unsupported distributed CUDA pair controls");
  const auto &slaves = contact.surfaces.at(0).facets;
  const auto &masters = contact.surfaces.at(1).facets;
  std::vector<std::vector<contact_search::FacetPair>> result(1);
  // An empty combination set has no device work or transfers.
  if (slaves.empty() || masters.empty())
    return result;
  if (positions.size() > INT_MAX || masters.size() > INT_MAX ||
      slaves.size() > INT_MAX - masters.size() || slaves.size() > INT_MAX / masters.size())
    throw std::invalid_argument("Unsupported distributed CUDA broad-phase dimensions");

  const auto capacity = slaves.size() * masters.size();
  Buffer<Point> points(positions.size(), Backend::cuda);
  Buffer<contact_search::device::Facet> facets(slaves.size() + masters.size(), Backend::cuda);
  Buffer<Bounds> bounds(facets.host.size(), Backend::cuda);
  Buffer<Candidate> output(capacity, Backend::cuda);
  Buffer<Count> required(1, Backend::cuda);
  for (std::size_t i = 0; i < positions.size(); ++i)
    for (int d = 0; d < 3; ++d) {
      const double value = positions[i][d];
      if (!std::isfinite(value))
        throw std::invalid_argument("Nonfinite CUDA contact coordinate");
      points.host[i].xyz[d] = value;
    }
  std::size_t row = 0;
  for (const auto *side : {&slaves, &masters})
    for (const auto &facet : *side) {
      auto &packed = facets.host[row++];
      if (facet.nodes.size() != 3)
        throw std::invalid_argument("Distributed CUDA fixture requires Tri3 facets");
      packed.count = 3;
      for (int j = 0; j < 3; ++j) {
        if (facet.nodes[j] >= positions.size())
          throw std::invalid_argument("Invalid CUDA contact vertex row");
        packed.nodes[j] = static_cast<Index>(facet.nodes[j]);
      }
    }
  points.upload();
  facets.upload();
  work.upload_bytes = points.host.size() * sizeof(Point) +
                      facets.host.size() * sizeof(contact_search::device::Facet);
  work.device_bytes = work.upload_bytes + bounds.host.size() * sizeof(Bounds) +
                      capacity * sizeof(Candidate) + sizeof(Count);
  work.device_storage = true;
  const auto s = static_cast<Index>(slaves.size()), m = static_cast<Index>(masters.size());
  const double kernel_start = MPI_Wtime();
  cuda_check(generate(points.data(), facets.data(), s + m, {{0, s, s, m, pair.search_distance_mm}},
                      bounds.data(), output.data(), capacity, required.data()),
             "Generate distributed CUDA contact candidates");
  cuda_check(cudaDeviceSynchronize(), "Complete distributed CUDA contact candidates");
  work.kernels_s = MPI_Wtime() - kernel_start;
  work.launches = 2; // One bounds launch and one nonempty interface launch.
  required.download();
  const auto count = required.host[0];
  if (count > capacity)
    throw std::runtime_error("Distributed CUDA candidate count exceeds pair capacity");
  work.download_bytes = sizeof(Count) + count * sizeof(Candidate);
  if (count != 0)
    cuda_check(cudaMemcpy(output.host.data(), output.data(), count * sizeof(Candidate),
                          cudaMemcpyDeviceToHost),
               "Download distributed CUDA candidates");
  for (std::size_t i = 0; i < count; ++i) {
    const auto hit = output.host[i];
    if (hit.interface != 0 || hit.slave >= s || hit.master >= m)
      throw std::runtime_error("CUDA contact candidate has an invalid facet row");
    result[0].emplace_back(hit.slave, hit.master);
  }
  std::sort(result[0].begin(), result[0].end());
  if (std::adjacent_find(result[0].begin(), result[0].end()) != result[0].end())
    throw std::runtime_error("Duplicate CUDA contact candidate");
  return result;
}
#endif

// Opt-in stage qualification for the W39D3 reference. The original driver stays
// byte-identical for archived checksums. Reuse its records and MPI transport,
// and pass the provided candidate list to the same CPU Tri3 residual operator.
template <typename Search>
Result evaluate_with_search(MPI_Comm comm, const std::vector<Facet> &slaves,
                            const std::vector<Facet> &masters, double penalty_N_per_mm3,
                            double search_distance_mm, Search &&search, StageWork &work) {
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
  const double facet_start = MPI_Wtime();
  auto facets = detail::gather(comm, local);
  work.facet_mpi_s = MPI_Wtime() - facet_start;
  work.mpi_facet_bytes = local.size() * sizeof(detail::FacetRecord) * (ranks - 1);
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
  work.local_slaves = keys[0].size();
  const double search_start = MPI_Wtime();
  const auto candidates = search(contact, positions, work);
  work.search_s = MPI_Wtime() - search_start;
  for (const auto &[s, m] : candidates[0])
    result.candidates.push_back(key(s, m));
  const double projection_start = MPI_Wtime();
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
  work.projection_and_scatter_s = MPI_Wtime() - projection_start;
  const double force_start = MPI_Wtime();
  const auto gathered = detail::gather(comm, contributions);
  work.force_mpi_s = MPI_Wtime() - force_start;
  work.mpi_force_bytes = contributions.size() * sizeof(detail::Contribution) * (ranks - 1);
  for (const auto &value : gathered) {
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
