// SPDX-License-Identifier: MIT
#pragma once

#include "contact_friction.hpp"

#include <limits>

namespace contact_search {

using SpatialTangentialVector = std::array<double, 3>;

struct FrictionFrame {
  SpatialTangentialVector u, v, normal;
};

namespace friction_detail {

inline double dot(const SpatialTangentialVector &a, const SpatialTangentialVector &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline SpatialTangentialVector cross(const SpatialTangentialVector &a, const SpatialTangentialVector &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

inline double length(const SpatialTangentialVector &a) { return std::hypot(a[0], a[1], a[2]); }

inline SpatialTangentialVector unit(SpatialTangentialVector a) {
  const double norm = length(a);
  if (!(norm > 0) || !std::isfinite(norm))
    throw std::runtime_error("invalid tangential frame vector");
  for (auto &x : a)
    x /= norm;
  return a;
}

} // namespace friction_detail

// Current surface parameter tangents, ordered by the outward face winding.
inline FrictionFrame make_friction_frame(const SpatialTangentialVector &tangent_u,
                                         const SpatialTangentialVector &tangent_v) {
  using namespace friction_detail;
  const auto u = unit(tangent_u);
  const auto area = cross(u, unit(tangent_v));
  if (length(area) <= 64 * std::numeric_limits<double>::epsilon())
    throw std::runtime_error("degenerate tangential frame");
  const auto normal = unit(area);
  return {u, cross(normal, u), normal};
}

inline SpatialTangentialVector friction_to_global(const FrictionFrame &frame, const TangentialVector &local) {
  SpatialTangentialVector global{};
  for (int d = 0; d < 3; ++d)
    global[d] = local[0] * frame.u[d] + local[1] * frame.v[d];
  return global;
}

inline TangentialVector friction_to_local(const FrictionFrame &frame, const SpatialTangentialVector &global) {
  return {friction_detail::dot(global, frame.u), friction_detail::dot(global, frame.v)};
}

// Source is the committed material frame evaluated in the current geometry.
// Keeping its stored components accounts for material spin. On a facet change,
// take the shortest rotation between outward normals before expressing the slip
// in the destination chart. Frames are constructed with make_friction_frame.
inline TangentialHistory transport_tangential_history(const TangentialHistory &committed,
                                                      const FrictionFrame &source,
                                                      const FrictionFrame &destination) {
  using namespace friction_detail;
  auto slip = friction_to_global(source, committed.elastic_slip_mm);
  auto axis = cross(source.normal, destination.normal);
  const double sine = length(axis), cosine = dot(source.normal, destination.normal);
  if (sine > 64 * std::numeric_limits<double>::epsilon()) {
    const double scale = std::hypot(sine, cosine);
    for (auto &component : axis)
      component /= sine;
    const auto swept = cross(axis, slip);
    const double along = dot(axis, slip), c = cosine / scale, s = sine / scale;
    for (int d = 0; d < 3; ++d)
      slip[d] = c * slip[d] + s * swept[d] + (1 - c) * along * axis[d];
  } else if (cosine < 0) {
    throw std::runtime_error("tangential history transport is ambiguous for opposed facet normals");
  }
  const auto local = friction_to_local(destination, slip);
  if (!std::isfinite(local[0]) || !std::isfinite(local[1]))
    throw std::runtime_error("transported tangential history exceeds the numeric range");
  return {local, committed.accumulated_slip_mm};
}

} // namespace contact_search
