// SPDX-License-Identifier: MIT
#pragma once

#include "tri6_surface.hpp"

#include <algorithm>
#include <limits>
#include <vector>

namespace contact_search {

struct Tri6Sample {
  std::array<double, 2> uv;
  std::array<double, 6> shape;
  tri6::Vector point, normal;
};

struct Tri6QuadraturePoint {
  Tri6Sample surface;
  double area_weight_mm2;
};

struct Tri6Projection {
  Tri6Sample surface;
  double gap_mm, distance_mm;
  int shared_edge = -1; // opposite corner for a constrained edge minimum
};

namespace detail {

using UV = std::array<double, 2>;
using tri6::Vector;

inline Vector subtract(const Vector &a, const Vector &b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline double dot3(const Vector &a, const Vector &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Tri6Sample sample(const tri6::Nodes &nodes, const UV &uv, const tri6::SurfacePoint &surface) {
  Tri6Sample result{uv, surface.shape, nodes[0], {}};
  for (int d = 0; d < 3; ++d) {
    double offset = 0.0;
    for (int i = 1; i < 6; ++i)
      offset += surface.shape[i] * (nodes[i][d] - nodes[0][d]);
    result.point[d] += offset;
    result.normal[d] = surface.area_vector[d] / surface.area_scale;
  }
  return result;
}

// The squared distance along an edge is quartic. Split its cubic derivative
// into monotone intervals to find all stationary points in [0,1].
template <typename Offer>
void edge_extrema(const Vector &start, const Vector &mid, const Vector &end,
                  const Vector &query, const Offer &offer) {
  const auto offset = subtract(start, query);
  Vector a, b;
  for (int d = 0; d < 3; ++d) {
    a[d] = 2 * (start[d] + end[d] - 2 * mid[d]);
    b[d] = end[d] - start[d] - a[d];
  }
  const double c0 = dot3(offset, b), c1 = dot3(b, b) + 2 * dot3(offset, a);
  const double c2 = 3 * dot3(a, b), c3 = 2 * dot3(a, a);
  const auto derivative = [&](double t) { return ((c3 * t + c2) * t + c1) * t + c0; };
  std::vector<double> cuts{0.0, 1.0};
  if (c3 > 0) {
    const double discriminant = c2 * c2 - 3 * c3 * c1;
    if (discriminant >= 0) {
      const double q = -(c2 + std::copysign(std::sqrt(discriminant), c2));
      for (const double root : {q / (3 * c3), q != 0 ? c1 / q : 0.0})
        if (root > 0 && root < 1)
          cuts.push_back(root);
      std::sort(cuts.begin(), cuts.end());
    }
  }
  for (const double t : cuts)
    offer(t);
  for (std::size_t i = 1; i < cuts.size(); ++i) {
    double lo = cuts[i - 1], hi = cuts[i];
    const double left = derivative(lo), right = derivative(hi);
    if (left == 0 || right == 0 || (left < 0) == (right < 0))
      continue;
    for (int iteration = 0; iteration < 54; ++iteration) {
      const double t = (lo + hi) / 2;
      const double value = derivative(t);
      if (value == 0) {
        lo = hi = t;
        break;
      }
      if ((value < 0) == (left < 0))
        lo = t;
      else
        hi = t;
    }
    offer((lo + hi) / 2);
  }
}

} // namespace detail

// Current-configuration integration data. The normal follows the outward Tri6 winding.
inline std::vector<Tri6QuadraturePoint> curved_surface_quadrature(const tri6::Nodes &nodes) {
  const auto &rule = tri6::surface_rule();
  std::vector<Tri6QuadraturePoint> result;
  result.reserve(rule.GetNPoints());
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto &p = rule.IntPoint(q);
    const auto value = tri6::evaluate_surface(nodes, p.x, p.y);
    result.push_back({detail::sample(nodes, {p.x, p.y}, value), p.weight * value.area_scale});
  }
  return result;
}

// Euclidean projection on a regular Tri6 patch. Compare edge minima with interior
// stationary points found by safeguarded Newton solves from a reference lattice.
inline Tri6Projection closest_point_curved(const tri6::Nodes &nodes, const tri6::Vector &query) {
  using namespace detail;
  tri6::Nodes relative;
  double scale = 0.0;
  for (int a = 0; a < 6; ++a) {
    relative[a] = subtract(nodes[a], nodes[0]);
    for (const double component : relative[a]) {
      if (!std::isfinite(component))
        throw std::runtime_error("non-finite curved contact coordinate");
      scale = std::max(scale, std::abs(component));
    }
  }
  if (!(scale > 0))
    throw std::runtime_error("degenerate curved contact facet");
  auto target = subtract(query, nodes[0]);
  for (auto &component : target) {
    component /= scale;
    if (!std::isfinite(component))
      throw std::runtime_error("curved contact query exceeds the numeric range");
  }
  for (auto &node : relative)
    for (auto &component : node)
      component /= scale;

  const auto evaluate = [&](const UV &uv) {
    const auto surface = tri6::evaluate_surface(relative, uv[0], uv[1]);
    const auto delta = subtract(sample(relative, uv, surface).point, target);
    return std::make_pair(surface, delta);
  };
  UV best{};
  double best2 = std::numeric_limits<double>::infinity();
  const auto offer = [&](const UV &uv) {
    const auto delta = evaluate(uv).second;
    const double distance2 = dot3(delta, delta);
    if (distance2 < best2) {
      best = uv;
      best2 = distance2;
    }
  };
  constexpr UV corners[3] = {{0, 0}, {1, 0}, {0, 1}};
  for (int a = 0; a < 3; ++a) {
    const int b = (a + 1) % 3;
    edge_extrema(relative[a], relative[3 + a], relative[b], target, [&](double t) {
      offer({(1 - t) * corners[a][0] + t * corners[b][0],
             (1 - t) * corners[a][1] + t * corners[b][1]});
    });
  }
  const auto origin = tri6::evaluate_surface(relative, 0, 0);
  const auto u_corner = tri6::evaluate_surface(relative, 1, 0);
  const auto v_corner = tri6::evaluate_surface(relative, 0, 1);
  const auto uu = subtract(u_corner.tangent_u, origin.tangent_u);
  const auto uv = subtract(v_corner.tangent_u, origin.tangent_u);
  const auto vv = subtract(v_corner.tangent_v, origin.tangent_v);
  const auto try_interior = [&](UV point) {
    double distance2 = std::numeric_limits<double>::infinity();
    for (int iteration = 0; iteration < 40; ++iteration) {
      const auto [value, delta] = evaluate(point);
      distance2 = dot3(delta, delta);
      const auto &u = value.tangent_u, &v = value.tangent_v;
      const double gu = dot3(delta, u), gv = dot3(delta, v);
      const double gradient = std::hypot(gu, gv);
      if (gradient <= 5e-14) {
        offer(point);
        return distance2;
      }
      double a = dot3(u, u) + dot3(delta, uu), b = dot3(u, v) + dot3(delta, uv);
      double c = dot3(v, v) + dot3(delta, vv);
      double det = a * c - b * b;
      if (!(a > 0 && det > 0)) {
        a = dot3(u, u);
        b = dot3(u, v);
        c = dot3(v, v);
        det = value.area_scale * value.area_scale;
      }
      const UV step{(b * gv - c * gu) / det, (b * gu - a * gv) / det};
      bool moved = false;
      for (double fraction = 1; fraction >= 1e-10; fraction *= 0.5) {
        const UV next{point[0] + fraction * step[0], point[1] + fraction * step[1]};
        if (!(next[0] > 0 && next[1] > 0 && next[0] + next[1] < 1))
          continue;
        const auto [trial, offset] = evaluate(next);
        const double trial_gradient = std::hypot(dot3(offset, trial.tangent_u),
                                                  dot3(offset, trial.tangent_v));
        const double trial_distance2 = dot3(offset, offset);
        const double rounding = 8 * std::numeric_limits<double>::epsilon() * distance2;
        if (trial_distance2 < distance2 ||
            (trial_distance2 <= distance2 + rounding && trial_gradient < gradient)) {
          point = next;
          moved = true;
          break;
        }
      }
      if (!moved)
        break;
    }
    return distance2;
  };
  double interior2 = try_interior({1.0 / 3, 1.0 / 3});
  for (int i = 1; i < 5; ++i)
    for (int j = 1; i + j < 5; ++j)
      interior2 = std::min(interior2, try_interior({i / 5.0, j / 5.0}));
  if (!std::isfinite(best2) || interior2 + 1e-13 * std::max(1.0, best2) < best2)
    throw std::runtime_error("curved contact closest-point iteration did not converge");

  const auto [surface, delta] = evaluate(best);
  const auto point = sample(nodes, best, surface);
  const double gap = -scale * dot3(delta, point.normal);
  const double distance = scale * std::sqrt(best2);
  if (!std::isfinite(distance))
    throw std::runtime_error("curved contact projection exceeds the numeric range");
  return {point, gap, distance};
}

} // namespace contact_search
