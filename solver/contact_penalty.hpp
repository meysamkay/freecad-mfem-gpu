// SPDX-License-Identifier: MIT
#pragma once

#include "contact_normal_linearization.hpp"

namespace contact_search {
namespace detail {

template <std::size_t N, class SlaveWeights, class MasterWeights, class Normal>
void scatter_penalty(std::vector<WidePosition> &residual, const job_reader::ContactFacet &slave,
                     const job_reader::ContactFacet &master, const SlaveWeights &slave_weights,
                     const MasterWeights &master_weights, const Normal &normal, long double magnitude) {
  for (int d = 0; d < 3; ++d) {
    const auto force = magnitude * normal[d];
    for (std::size_t a = 0; a < N; ++a) {
      residual[slave.nodes[a]][d] += slave_weights[a] * force;
      residual[master.nodes[a]][d] -= master_weights[a] * force;
    }
  }
}

inline LinearFrame contact_frame(const job_reader::ContactFacet &facet,
                                 const std::vector<Position> &positions) {
  return LinearFrame({positions.at(facet.nodes[0]), positions.at(facet.nodes[1]),
                      positions.at(facet.nodes[2])});
}

// A normal ray must hit the closed master face. Clamped closest points off that
// ray would apply a penalty even after the slave slid past the face boundary.
inline bool normal_projection(const LinearFrame &frame, const WidePosition &point,
                              WidePosition &weights, long double &gap) {
  const auto delta = difference(point, frame.origin);
  gap = dot(delta, frame.normal);
  auto planar = delta;
  for (int d = 0; d < 3; ++d)
    planar[d] -= gap * frame.normal[d];
  const auto u = dot(cross(planar, frame.offsets[2]), frame.normal) / frame.area_scale;
  const auto v = dot(cross(frame.offsets[1], planar), frame.normal) / frame.area_scale;
  weights = {1 - u - v, u, v};
  constexpr long double tolerance = 64 * std::numeric_limits<double>::epsilon();
  if (std::min({weights[0], weights[1], weights[2]}) < -tolerance)
    return false;
  long double sum = 0;
  for (auto &weight : weights) {
    weight = std::max(0.0L, weight);
    sum += weight;
  }
  for (auto &weight : weights)
    weight /= sum;
  return true;
}

template <class Visit>
void visit_linear_contact(const job_reader::SurfaceContact &contact,
                          const std::vector<Position> &positions, const Visit &visit,
                          const std::vector<std::vector<FacetPair>> *precomputed = nullptr) {
  for (const auto &surface : contact.surfaces)
    for (const auto &facet : surface.facets)
      if (facet.nodes.size() != 3)
        throw std::runtime_error("linear contact penalty requires Tri3 facets");
  const auto generated = precomputed ? std::vector<std::vector<FacetPair>>{} :
                                       broad_phase(contact, positions);
  const auto &candidates = precomputed ? *precomputed : generated;
  constexpr long double points[3][3] = {{2.L / 3, 1.L / 6, 1.L / 6},
                                        {1.L / 6, 2.L / 3, 1.L / 6},
                                        {1.L / 6, 1.L / 6, 2.L / 3}};
  for (std::size_t i = 0; i < contact.pairs.size(); ++i) {
    const auto &pair = contact.pairs[i];
    if (!std::isfinite(pair.penalty_N_per_mm3) || pair.penalty_N_per_mm3 <= 0)
      throw std::runtime_error("contact penalty must be finite and positive");
    const auto pairs = filter_linear_facets(contact, i, candidates[i], positions);
    if (pairs.empty())
      continue;
    const auto &slave = contact.surfaces[pair.slave].facets;
    const auto &master = contact.surfaces[pair.master].facets;
    std::vector<LinearFrame> master_frames;
    master_frames.reserve(master.size());
    for (const auto &facet : master)
      master_frames.push_back(contact_frame(facet, positions));

    auto begin = pairs.begin();
    while (begin != pairs.end()) {
      const auto s = begin->first;
      const auto end = std::find_if(begin, pairs.end(), [s](const FacetPair &row) { return row.first != s; });
      const auto frame = contact_frame(slave[s], positions);
      const auto area_weight = frame.area_scale / 6;
      for (std::size_t q = 0; q < 3; ++q) {
        const auto &weights = points[q];
        auto point = frame.origin;
        for (int d = 0; d < 3; ++d)
          point[d] += weights[1] * frame.offsets[1][d] + weights[2] * frame.offsets[2][d];
        auto closest = end;
        long double gap = std::numeric_limits<long double>::infinity();
        WidePosition master_weights{};
        for (auto candidate = begin; candidate != end; ++candidate) {
          WidePosition trial_weights;
          long double trial_gap;
          if (normal_projection(master_frames[candidate->second], point, trial_weights, trial_gap) &&
              std::abs(trial_gap) < std::abs(gap)) {
            closest = candidate;
            gap = trial_gap;
            master_weights = trial_weights;
          }
        }
        if (closest == end)
          continue;
        const auto m = closest->second;
        visit(ContactSampleId{i, s, m, q}, slave[s], master[m], weights, master_weights,
              master_frames[m].normal, gap, area_weight, pair);
      }
      begin = end;
    }
  }
}

template <class Weights>
NormalContactSample<3> linear_contact_sample(
    ContactSampleId id, const job_reader::ContactFacet &slave, const job_reader::ContactFacet &master,
    const std::vector<Position> &positions, const Weights &weights, const WidePosition &master_weights,
    long double gap, long double area, const job_reader::SurfacePair &pair) {
  constexpr long double du[] = {-1, 1, 0}, dv[] = {-1, 0, 1};
  const bool interior = *std::min_element(master_weights.begin(), master_weights.end()) >
                        64 * std::numeric_limits<double>::epsilon();
  return {id, contact_stencil<3>(slave, positions, weights, du, dv),
          contact_stencil<3>(master, positions, master_weights, du, dv),
          {}, {}, {}, gap, area, pair.penalty_N_per_mm3, interior, pair.initial_gap_offset_mm};
}

} // namespace detail

// Current-configuration, frictionless Tri3 penalty residual in N, one vector
// per geometry node. Physical contact forces are its negative. For rigid
// geometry, the caller can sum the prescribed-node contributions as reactions.
inline std::vector<Position> assemble_linear_penalty_residual(
    const job_reader::SurfaceContact &contact, const std::vector<Position> &positions) {
  std::vector<detail::WidePosition> residual(positions.size());
  detail::visit_linear_contact(contact, positions,
      [&](ContactSampleId, const auto &slave, const auto &master, const auto &weights,
          const auto &master_weights, const auto &normal, auto gap, auto area, const auto &pair) {
        const auto effective = gap + pair.initial_gap_offset_mm;
        if (effective < 0)
          detail::scatter_penalty<3>(residual, slave, master, weights, master_weights, normal,
                                     pair.penalty_N_per_mm3 * effective * area);
      });
  return detail::checked_penalty_residual(residual);
}

inline NormalContactState<3> refresh_linear_contact(const job_reader::SurfaceContact &contact,
                                                    const std::vector<Position> &positions) {
  NormalContactState<3> state{positions.size(), {}};
  detail::visit_linear_contact(contact, positions,
      [&](ContactSampleId id, const auto &slave, const auto &master, const auto &weights,
          const auto &master_weights, const auto &, auto gap, auto area, const auto &pair) {
        if (gap + pair.initial_gap_offset_mm < 0)
          state.active.push_back(detail::linear_contact_sample(id, slave, master, positions, weights,
                                                               master_weights, gap, area, pair));
      });
  return state;
}

} // namespace contact_search
