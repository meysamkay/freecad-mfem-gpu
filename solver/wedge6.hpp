// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_elasticity.hpp"

namespace wedge6 {
using tet10::Jacobian;
using tet10::Point;
using Nodes = std::array<Point, 6>;

// MFEM prism order is the reference triangle at t=0 followed by the same triangle at t=1.
struct Basis {
  std::array<double, 6> values;
  Nodes reference_gradients;
};

inline Basis evaluate_basis(const Point &point) {
  const auto &[r, s, t] = point;
  const Point triangle{1.0 - r - s, r, s};
  constexpr double dr[] = {-1, 1, 0}, ds[] = {-1, 0, 1};
  Basis basis;
  for (int i = 0; i < 3; ++i) {
    basis.values[i] = triangle[i] * (1.0 - t);
    basis.values[i + 3] = triangle[i] * t;
    basis.reference_gradients[i] = {dr[i] * (1.0 - t), ds[i] * (1.0 - t), -triangle[i]};
    basis.reference_gradients[i + 3] = {dr[i] * t, ds[i] * t, triangle[i]};
  }
  return basis;
}

inline Jacobian jacobian_from_gradients(const Nodes &nodes, const Nodes &gradients) {
  Jacobian jacobian{};
  for (int i = 1; i < 6; ++i)
    for (int d = 0; d < 3; ++d)
      for (int c = 0; c < 3; ++c)
        jacobian[d][c] += (nodes[i][c] - nodes[0][c]) * gradients[i][d];
  return jacobian;
}

inline void validate_geometry(const Nodes &nodes) {
  Nodes scaled;
  Point scale{};
  for (int i = 0; i < 6; ++i)
    for (int d = 0; d < 3; ++d) {
      scaled[i][d] = nodes[i][d] - nodes[0][d];
      if (!std::isfinite(scaled[i][d]))
        throw std::runtime_error("non-finite Wedge6 geometry");
      scale[d] = std::max(scale[d], std::abs(scaled[i][d]));
    }
  if (std::any_of(scale.begin(), scale.end(), [](double value) { return value == 0.0; }))
    throw std::runtime_error("degenerate Wedge6 Jacobian");
  for (auto &point : scaled)
    for (int d = 0; d < 3; ++d)
      point[d] /= scale[d];

  // det J is affine in (r,s) for fixed t, and quadratic in t. Its minimum
  // over the prism is the smallest of the three vertical edge minima.
  constexpr double margin = 64.0 * std::numeric_limits<double>::epsilon();
  for (const auto &corner : std::array<Point, 3>{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}}) {
    const auto det = [&](double t) {
      const auto basis = evaluate_basis({corner[0], corner[1], t});
      return tet10::determinant(jacobian_from_gradients(scaled, basis.reference_gradients));
    };
    double minimum = std::min(det(0), det(1));
    const double a = 2.0 * (det(0) + det(1) - 2.0 * det(0.5));
    const double b = det(1) - det(0) - a;
    if (a > 0.0 && b < 0.0 && b > -2.0 * a)
      minimum = std::min(minimum, det(-b / (2.0 * a)));
    if (!(minimum > margin))
      throw std::runtime_error("inverted or degenerate Wedge6 Jacobian");
  }
}

inline mfem::DenseMatrix elastic_tangent(const Nodes &nodes,
                                         const linear_elastic::Material &material) {
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::PRISM, 5);
  return tet10::integrate_tangent<6>(rule, material, [&](const auto &point) {
    const auto basis = evaluate_basis({point.x, point.y, point.z});
    const auto jacobian = jacobian_from_gradients(nodes, basis.reference_gradients);
    const double det = tet10::determinant(jacobian);
    if (!std::isfinite(det) || det <= 0.0)
      throw std::runtime_error("invalid Wedge6 Jacobian at an elasticity quadrature point");
    return tet10::detail::ElasticPoint<6>{
        tet10::detail::physical_gradients(basis.reference_gradients, jacobian, det),
        point.weight * det};
  });
}
} // namespace wedge6
