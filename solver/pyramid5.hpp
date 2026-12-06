// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_elasticity.hpp"

namespace pyramid5 {
using tet10::Jacobian;
using tet10::Point;
using Nodes = std::array<Point, 5>;

struct Basis {
  std::array<double, 5> values;
  Nodes reference_gradients;
};

// MFEM order: four square corners, then apex. Collapsed coordinates (r,s,t)
// map to the reference pyramid at ((1-t)r,(1-t)s,t).
inline Basis evaluate_basis(const Point &collapsed) {
  const auto &[r, s, t] = collapsed;
  const std::array<double, 4> q{(1 - r) * (1 - s), r * (1 - s), r * s, (1 - r) * s};
  const std::array<double, 4> dr{s - 1, 1 - s, s, -s}, ds{r - 1, -r, r, 1 - r};
  Basis basis;
  for (int i = 0; i < 4; ++i) {
    basis.values[i] = (1 - t) * q[i];
    // Gradients are with respect to the pyramid coordinates, after the chain rule.
    basis.reference_gradients[i] = {dr[i], ds[i], r * dr[i] + s * ds[i] - q[i]};
  }
  basis.values[4] = t;
  basis.reference_gradients[4] = {0, 0, 1};
  return basis;
}

inline Jacobian jacobian_from_gradients(const Nodes &nodes, const Nodes &gradients) {
  Jacobian jacobian{};
  for (int i = 1; i < 5; ++i)
    for (int d = 0; d < 3; ++d)
      for (int c = 0; c < 3; ++c)
        jacobian[d][c] += (nodes[i][c] - nodes[0][c]) * gradients[i][d];
  return jacobian;
}

inline void validate_geometry(const Nodes &nodes) {
  Nodes scaled;
  Point scale{};
  for (int i = 0; i < 5; ++i)
    for (int d = 0; d < 3; ++d) {
      scaled[i][d] = nodes[i][d] - nodes[0][d];
      if (!std::isfinite(scaled[i][d]))
        throw std::runtime_error("non-finite Pyramid5 geometry");
      scale[d] = std::max(scale[d], std::abs(scaled[i][d]));
    }
  if (std::any_of(scale.begin(), scale.end(), [](double value) { return value == 0.0; }))
    throw std::runtime_error("degenerate Pyramid5 Jacobian");
  for (auto &point : scaled)
    for (int d = 0; d < 3; ++d)
      point[d] /= scale[d];

  // If B(r,s) is the bilinear base and A the apex, det J equals
  // det(B_r,B_s,A-B). It is bilinear in r,s and independent of t.
  constexpr double margin = 64.0 * std::numeric_limits<double>::epsilon();
  for (double r : {0.0, 1.0})
    for (double s : {0.0, 1.0}) {
      const auto basis = evaluate_basis({r, s, 0});
      if (!(tet10::determinant(jacobian_from_gradients(scaled, basis.reference_gradients)) >
            margin))
        throw std::runtime_error("inverted or degenerate Pyramid5 Jacobian");
    }
}

inline mfem::DenseMatrix elastic_tangent(const Nodes &nodes,
                                         const linear_elastic::Material &material) {
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::CUBE, 5);
  return tet10::integrate_tangent<5>(rule, material, [&](const auto &point) {
    const auto basis = evaluate_basis({point.x, point.y, point.z});
    const auto jacobian = jacobian_from_gradients(nodes, basis.reference_gradients);
    const double det = tet10::determinant(jacobian);
    if (!std::isfinite(det) || det <= 0.0)
      throw std::runtime_error("invalid Pyramid5 Jacobian at an elasticity quadrature point");
    const double height = 1.0 - point.z;
    return tet10::detail::ElasticPoint<5>{
        tet10::detail::physical_gradients(basis.reference_gradients, jacobian, det),
        point.weight * height * height * det};
  });
}
} // namespace pyramid5
