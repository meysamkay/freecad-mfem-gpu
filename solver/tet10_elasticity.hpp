// SPDX-License-Identifier: MIT
#pragma once

#include "linear_elastic.hpp"
#include "tet10_geometry.hpp"

namespace tet10 {

using ElementVector = std::array<Point, 10>;

namespace detail {

inline Point cross(const Point &a, const Point &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

template <std::size_t N> struct ElasticPoint {
  std::array<Point, N> gradients;
  double weight;
};

template <std::size_t N>
std::array<Point, N> physical_gradients(const std::array<Point, N> &reference,
                                        const Jacobian &jacobian, double det) {
  // J^-T maps reference shape gradients into physical coordinates.
  const auto &[a, b, c] = jacobian;
  const Jacobian cofactors{cross(b, c), cross(c, a), cross(a, b)};
  std::array<Point, N> gradients{};
  for (std::size_t i = 0; i < N; ++i)
    for (int d = 0; d < 3; ++d) {
      for (int r = 0; r < 3; ++r)
        gradients[i][d] += cofactors[r][d] * reference[i][r];
      gradients[i][d] /= det;
    }
  return gradients;
}

inline ElasticPoint<10> elastic_point(const Nodes &nodes, const mfem::IntegrationPoint &point) {
  const auto basis = evaluate_basis(point.x, point.y, point.z);
  const auto jacobian = jacobian_from_basis(nodes, basis);
  const double det = determinant(jacobian);
  if (!std::isfinite(det) || det <= 0.0)
    throw std::runtime_error("invalid Tet10 Jacobian at an elasticity quadrature point");
  return {physical_gradients(basis.reference_gradients, jacobian, det), point.weight * det};
}

inline linear_isotropic::SymmetricTensor small_strain(const std::array<Point, 3> &du) {
  return {du[0][0],
          du[1][1],
          du[2][2],
          0.5 * (du[0][1] + du[1][0]),
          0.5 * (du[0][2] + du[2][0]),
          0.5 * (du[1][2] + du[2][1])};
}

inline linear_isotropic::SymmetricTensor
stress_from_gradients(const ElementVector &displacements, const ElementVector &gradients,
                      const linear_elastic::Material &material, double thermal_strain = 0.) {
  std::array<Point, 3> du{}; // Rows are displacement components; columns are derivatives.
  for (int i = 1; i < 10; ++i)
    for (int d = 0; d < 3; ++d) {
      const double displacement = displacements[i][d] - displacements[0][d];
      for (int j = 0; j < 3; ++j)
        du[d][j] += displacement * gradients[i][j];
    }
  auto strain = small_strain(du);
  for (int d = 0; d < 3; ++d)
    strain[d] -= thermal_strain;
  return material.stress(strain);
}

inline Point stress_times_gradient(const linear_isotropic::SymmetricTensor &stress,
                                   const Point &gradient) {
  const auto &[xx, yy, zz, xy, xz, yz] = stress;
  const auto &[x, y, z] = gradient;
  return {xx * x + xy * y + xz * z, xy * x + yy * y + yz * z, xz * x + yz * y + zz * z};
}

} // namespace detail

// Internal nodal forces for a geometry already checked by validate_geometry.
inline ElementVector elastic_residual(const Nodes &nodes, const ElementVector &displacements,
                                      const linear_elastic::Material &material) {
  ElementVector residual{};
  const auto &rule = volume_rule();
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto [gradients, weight] = detail::elastic_point(nodes, rule.IntPoint(q));
    const auto stress = detail::stress_from_gradients(displacements, gradients, material);
    for (int i = 0; i < 10; ++i) {
      const auto force = detail::stress_times_gradient(stress, gradients[i]);
      for (int d = 0; d < 3; ++d)
        residual[i][d] += weight * force[d];
    }
  }
  return residual;
}

// Node-major local ordering: x, y, z at each of the ten nodes.
template <std::size_t N, typename Evaluate>
mfem::DenseMatrix integrate_tangent(const mfem::IntegrationRule &rule,
                                    const linear_elastic::Material &material, Evaluate evaluate) {
  constexpr int dofs = 3 * N;
  mfem::DenseMatrix tangent(dofs);
  tangent = 0.0;
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto [gradients, weight] = evaluate(rule.IntPoint(q));
    for (int col = 0; col < dofs; ++col) {
      std::array<Point, 3> du{};
      du[col % 3] = gradients[col / 3];
      const auto stress = material.stress(detail::small_strain(du));
      for (int row = 0; row <= col; ++row)
        tangent(row, col) +=
            weight * detail::stress_times_gradient(stress, gradients[row / 3])[row % 3];
    }
  }
  for (int col = 0; col < dofs; ++col)
    for (int row = 0; row < col; ++row)
      tangent(col, row) = tangent(row, col);
  return tangent;
}

inline mfem::DenseMatrix elastic_tangent(const Nodes &nodes,
                                         const linear_elastic::Material &material) {
  return integrate_tangent<10>(volume_rule(), material, [&](const auto &point) {
    return detail::elastic_point(nodes, point);
  });
}

} // namespace tet10
