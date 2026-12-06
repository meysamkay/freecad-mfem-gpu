// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_basis.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mfem.hpp>
#include <stdexcept>

namespace tet10 {

using Point = std::array<double, 3>;
using Nodes = std::array<Point, 10>;
using Jacobian = std::array<Point, 3>; // Columns are dX/dr, dX/ds, dX/dt.

inline const mfem::IntegrationRule &volume_rule() {
  return mfem::IntRules.Get(mfem::Geometry::TETRAHEDRON, 5);
}

inline Jacobian jacobian_from_basis(const Nodes &nodes, const Basis &basis) {
  Jacobian jacobian{};
  for (int i = 1; i < 10; ++i)
    for (int d = 0; d < 3; ++d)
      for (int c = 0; c < 3; ++c)
        jacobian[d][c] += (nodes[i][c] - nodes[0][c]) * basis.reference_gradients[i][d];
  return jacobian;
}

inline Jacobian evaluate_jacobian(const Nodes &nodes, const Point &reference) {
  return jacobian_from_basis(nodes, evaluate_basis(reference[0], reference[1], reference[2]));
}

inline double determinant(const Jacobian &jacobian) {
  const auto &[a, b, c] = jacobian;
  return a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) +
         a[2] * (b[0] * c[1] - b[1] * c[0]);
}

namespace detail {

inline constexpr std::array<Point, 4> reference_corners = {Point{0, 0, 0}, Point{1, 0, 0},
                                                           Point{0, 1, 0}, Point{0, 0, 1}};

inline void certify_positive(std::array<Point, 4> corners, std::array<Jacobian, 4> jacobians,
                             int refinements_left) {
  constexpr double margin = 64.0 * std::numeric_limits<double>::epsilon();
  for (const auto &jacobian : jacobians)
    if (determinant(jacobian) <= margin)
      throw std::runtime_error("inverted or degenerate curved Tet10 Jacobian");

  // J is affine in the parent coordinates. By determinant multilinearity each cubic Bernstein
  // coefficient is the average over column assignments from its three corner matrices.
  bool positive = true;
  for (int i = 0; i < 4; ++i)
    for (int j = i; j < 4; ++j)
      for (int k = j; k < 4; ++k) {
        const auto &a = jacobians[i];
        const auto &b = jacobians[j];
        const auto &c = jacobians[k];
        const double sum = determinant({a[0], b[1], c[2]}) + determinant({a[0], c[1], b[2]}) +
                           determinant({b[0], a[1], c[2]}) + determinant({b[0], c[1], a[2]}) +
                           determinant({c[0], a[1], b[2]}) + determinant({c[0], b[1], a[2]});
        positive &= sum > 6.0 * margin;
      }
  if (positive)
    return;
  if (refinements_left == 0)
    throw std::runtime_error("cannot certify a positive curved Tet10 Jacobian");

  // The two child tetrahedra cover the parent. Affine J interpolates at their shared midpoint.
  int first = 0, second = 1;
  double longest = 0.0;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j) {
      double length_squared = 0.0;
      for (int d = 0; d < 3; ++d) {
        const double delta = corners[i][d] - corners[j][d];
        length_squared += delta * delta;
      }
      if (length_squared > longest) {
        first = i;
        second = j;
        longest = length_squared;
      }
    }
  auto other_corners = corners;
  auto other_jacobians = jacobians;
  for (int d = 0; d < 3; ++d) {
    corners[first][d] = other_corners[second][d] = 0.5 * (corners[first][d] + corners[second][d]);
    for (int c = 0; c < 3; ++c)
      jacobians[first][d][c] = other_jacobians[second][d][c] =
          0.5 * (jacobians[first][d][c] + jacobians[second][d][c]);
  }
  certify_positive(corners, jacobians, refinements_left - 1);
  certify_positive(other_corners, other_jacobians, refinements_left - 1);
}

} // namespace detail

inline void validate_geometry(const Nodes &nodes) {
  std::array<Jacobian, 4> jacobians;
  Point scale{};
  for (int i = 0; i < 4; ++i) {
    jacobians[i] = evaluate_jacobian(nodes, detail::reference_corners[i]);
    for (const auto &column : jacobians[i])
      for (int c = 0; c < 3; ++c) {
        if (!std::isfinite(column[c]))
          throw std::runtime_error("non-finite curved Tet10 Jacobian");
        scale[c] = std::max(scale[c], std::abs(column[c]));
      }
  }
  // Positive row scaling makes the determinant margin independent of coordinate units.
  for (int c = 0; c < 3; ++c) {
    if (scale[c] == 0.0)
      throw std::runtime_error("degenerate curved Tet10 Jacobian");
    for (auto &jacobian : jacobians)
      for (auto &column : jacobian)
        column[c] /= scale[c];
  }
  detail::certify_positive(detail::reference_corners, jacobians, 18);
}

} // namespace tet10
