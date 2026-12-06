// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_elasticity.hpp"

namespace thermal {

struct ElementOperators {
  mfem::DenseMatrix conduction_W_per_K, capacity_J_per_K;
};

namespace detail {
template <typename Visit>
void integrate(const tet10::Nodes &nodes, const Visit &visit) {
  tet10::validate_geometry(nodes);
  // N_i N_j det(J) has degree seven on a quadratic tetrahedron.
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::TETRAHEDRON, 7);
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto &point = rule.IntPoint(q);
    const auto basis = tet10::evaluate_basis(point.x, point.y, point.z);
    const auto jacobian = tet10::jacobian_from_basis(nodes, basis);
    const double det = tet10::determinant(jacobian);
    if (!(det > 0.) || !std::isfinite(det))
      throw std::runtime_error("Invalid Tet10 Jacobian in thermal integration");
    visit(basis, jacobian, det, point.weight * det);
  }
}
} // namespace detail

// Isotropic constant conductivity and volumetric heat capacity on one
// Tet10, with coordinates in mm and scalar temperatures in K.
inline ElementOperators conduction_capacity(const tet10::Nodes &nodes, double conductivity_W_per_mm_K,
                                             double heat_capacity_J_per_mm3_K) {
  const auto positive = [](double value) { return value > 0. && std::isfinite(value); };
  if (!positive(conductivity_W_per_mm_K) || !positive(heat_capacity_J_per_mm3_K))
    throw std::invalid_argument("Tet10 thermal properties must be positive and finite");
  ElementOperators result{mfem::DenseMatrix(10), mfem::DenseMatrix(10)};
  auto &K = result.conduction_W_per_K, &C = result.capacity_J_per_K;
  K = 0.;
  C = 0.;
  detail::integrate(nodes, [&](const auto &basis, const auto &jacobian, double det, double weight) {
    const auto gradients = tet10::detail::physical_gradients(basis.reference_gradients, jacobian, det);
    for (int i = 0; i < 10; ++i)
      for (int j = 0; j <= i; ++j) {
        double gradient_dot = 0.;
        for (int d = 0; d < 3; ++d)
          gradient_dot += gradients[i][d] * gradients[j][d];
        K(i, j) += conductivity_W_per_mm_K * weight * gradient_dot;
        C(i, j) += heat_capacity_J_per_mm3_K * weight * basis.values[i] * basis.values[j];
      }
  });
  for (int i = 0; i < 10; ++i)
    for (int j = 0; j < i; ++j) {
      K(j, i) = K(i, j);
      C(j, i) = C(i, j);
    }
  if (K.CheckFinite() != 0 || C.CheckFinite() != 0)
    throw std::runtime_error("Tet10 thermal operators are out of range");
  return result;
}

// Consistent nodal source in W from an evaluator in physical coordinates
// returning power per volume (W/mm³).
template <typename Source>
mfem::Vector volume_source(const tet10::Nodes &nodes, const Source &source) {
  mfem::Vector result(10);
  result = 0.;
  detail::integrate(nodes, [&](const auto &basis, const auto &, double, double weight) {
    tet10::Point x{};
    for (int i = 0; i < 10; ++i)
      for (int d = 0; d < 3; ++d)
        x[d] += basis.values[i] * nodes[i][d];
    const double scale = weight * source(x);
    for (int i = 0; i < 10; ++i)
      result[i] += scale * basis.values[i];
  });
  if (result.CheckFinite() != 0)
    throw std::runtime_error("Tet10 thermal source is out of range");
  return result;
}

} // namespace thermal
