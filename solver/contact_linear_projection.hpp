// SPDX-License-Identifier: MIT
#pragma once

#include "contact_broad_phase.hpp"

namespace contact_search {

enum class TriangleFeature { face, edge, vertex };

struct LinearProjection {
  Position point;
  std::array<double, 3> barycentric;
  Position normal;
  double gap_mm, distance_mm;
  TriangleFeature feature;
};

namespace detail {

using WidePosition = std::array<long double, 3>;

inline WidePosition wide(const Position &p) {
  for (const double value : p)
    if (!std::isfinite(value))
      throw std::runtime_error("non-finite linear contact coordinate");
  return {p[0], p[1], p[2]};
}

inline WidePosition difference(const WidePosition &a, const WidePosition &b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline long double dot(const WidePosition &a, const WidePosition &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline WidePosition cross(const WidePosition &a, const WidePosition &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

inline long double norm(const WidePosition &a) { return std::hypot(a[0], a[1], a[2]); }

struct LinearFrame {
  explicit LinearFrame(const std::array<Position, 3> &vertices)
      : origin(wide(vertices[0])),
        offsets{{{}, difference(wide(vertices[1]), origin), difference(wide(vertices[2]), origin)}},
        normal(cross(offsets[1], offsets[2])), area_scale(norm(normal)) {
    if (!(area_scale > 0) || !std::isfinite(area_scale))
      throw std::runtime_error("degenerate linear contact facet");
    for (auto &component : normal)
      component /= area_scale;
  }

  WidePosition origin;
  std::array<WidePosition, 3> offsets;
  WidePosition normal;
  long double area_scale;
};

inline bool separated(const LinearFrame &plane, const LinearFrame &other, long double padding) {
  const auto origin_to_origin = difference(other.origin, plane.origin);
  const auto origin_gap = dot(origin_to_origin, plane.normal);
  for (const auto &offset : other.offsets)
    if (origin_gap + dot(offset, plane.normal) <= padding)
      return false;
  return true;
}

} // namespace detail

// Closest Euclidean point on the closed triangle. Winding defines the outward normal.
// Gap is the normal component of query - point, including when the point lies on an edge.
inline LinearProjection closest_point_linear(const std::array<Position, 3> &triangle,
                                             const Position &query) {
  using namespace detail;
  const LinearFrame frame(triangle);
  const auto delta = difference(wide(query), frame.origin);
  const auto gap = dot(delta, frame.normal);
  auto planar = delta;
  for (int d = 0; d < 3; ++d)
    planar[d] -= gap * frame.normal[d];
  const auto &ab = frame.offsets[1], &ac = frame.offsets[2];
  const auto beta = dot(cross(planar, ac), frame.normal) / frame.area_scale;
  const auto gamma = dot(cross(ab, planar), frame.normal) / frame.area_scale;
  std::array<long double, 3> weights{1 - beta - gamma, beta, gamma};
  if (std::min({weights[0], weights[1], weights[2]}) < 0) {
    long double best = std::numeric_limits<long double>::infinity();
    for (int a = 0; a < 3; ++a) {
      const int b = (a + 1) % 3;
      const auto edge = difference(frame.offsets[b], frame.offsets[a]);
      auto offset = difference(planar, frame.offsets[a]);
      const auto t = std::clamp(dot(offset, edge) / dot(edge, edge), 0.0L, 1.0L);
      for (int d = 0; d < 3; ++d)
        offset[d] -= t * edge[d];
      const auto distance = norm(offset);
      if (distance < best) {
        best = distance;
        weights = {};
        weights[a] = 1 - t;
        weights[b] = t;
      }
    }
  }
  LinearProjection projection{};
  WidePosition offset;
  int zeros = 0;
  constexpr double boundary_tolerance = 64 * std::numeric_limits<double>::epsilon();
  for (int d = 0; d < 3; ++d) {
    offset[d] = weights[1] * ab[d] + weights[2] * ac[d];
    projection.point[d] = static_cast<double>(frame.origin[d] + offset[d]);
    projection.barycentric[d] = static_cast<double>(weights[d]);
    projection.normal[d] = static_cast<double>(frame.normal[d]);
    zeros += weights[d] <= boundary_tolerance;
  }
  projection.gap_mm = static_cast<double>(gap);
  projection.distance_mm = static_cast<double>(norm(difference(delta, offset)));
  if (!std::isfinite(projection.distance_mm))
    throw std::runtime_error("linear contact projection exceeds the numeric range");
  projection.feature = zeros == 0 ? TriangleFeature::face
                       : zeros == 1 ? TriangleFeature::edge : TriangleFeature::vertex;
  return projection;
}

// Keep pairs with opposed or perpendicular normals. Reject a positive gap beyond padding
// only when all vertices of one face are outside the outward plane of the other.
inline std::vector<FacetPair> filter_linear_facets(const job_reader::SurfaceContact &contact,
                                                  std::size_t pair_index,
                                                  const std::vector<FacetPair> &candidates,
                                                  const std::vector<Position> &positions) {
  const auto &pair = contact.pairs.at(pair_index);
  const auto padding = detail::contact_search_padding(pair);
  const auto frames = [&](std::size_t index) {
    std::vector<detail::LinearFrame> result;
    for (const auto &facet : contact.surfaces.at(index).facets) {
      if (facet.nodes.size() != 3)
        throw std::runtime_error("linear facet filtering requires Tri3 connectivity");
      result.emplace_back(std::array<Position, 3>{
          positions.at(facet.nodes[0]), positions.at(facet.nodes[1]), positions.at(facet.nodes[2])});
    }
    return result;
  };
  if (candidates.empty())
    return {};
  const auto slave = frames(pair.slave), master = frames(pair.master);
  std::vector<FacetPair> result;
  for (const auto &[s, m] : candidates) {
    const auto &a = slave.at(s), &b = master.at(m);
    if (detail::oriented_for_contact(detail::dot(a.normal, b.normal), pair.self_contact) &&
        !detail::separated(a, b, padding) && !detail::separated(b, a, padding))
      result.emplace_back(s, m);
  }
  return result;
}

} // namespace contact_search
