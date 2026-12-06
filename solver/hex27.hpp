// SPDX-License-Identifier: MIT
#pragma once

#include "hex8.hpp"

namespace hex27 {

using tet10::Jacobian;
using tet10::Point;
using Nodes = std::array<Point, 27>;

// MFEM H1 order. Each triplet is twice its reference coordinate.
inline constexpr std::array<std::array<int, 3>, 27> slots{{
    {0, 0, 0}, {2, 0, 0}, {2, 2, 0}, {0, 2, 0}, {0, 0, 2}, {2, 0, 2}, {2, 2, 2},
    {0, 2, 2}, {1, 0, 0}, {2, 1, 0}, {1, 2, 0}, {0, 1, 0}, {1, 0, 2}, {2, 1, 2},
    {1, 2, 2}, {0, 1, 2}, {0, 0, 1}, {2, 0, 1}, {2, 2, 1}, {0, 2, 1}, {1, 1, 0},
    {1, 0, 1}, {2, 1, 1}, {1, 2, 1}, {0, 1, 1}, {1, 1, 2}, {1, 1, 1},
}};

struct Basis {
  std::array<double, 27> values;
  Nodes reference_gradients;
};

inline Basis evaluate_basis(const Point &reference) {
  std::array<Point, 3> values, derivatives;
  for (int d = 0; d < 3; ++d) {
    const double x = reference[d];
    values[d] = {(1.0 - x) * (1.0 - 2.0 * x), 4.0 * x * (1.0 - x), x * (2.0 * x - 1.0)};
    derivatives[d] = {4.0 * x - 3.0, 4.0 - 8.0 * x, 4.0 * x - 1.0};
  }
  Basis basis;
  for (std::size_t i = 0; i < slots.size(); ++i) {
    const auto &[r, s, t] = slots[i];
    const double a = values[0][r], b = values[1][s], c = values[2][t];
    basis.values[i] = a * b * c;
    basis.reference_gradients[i] = {derivatives[0][r] * b * c, a * derivatives[1][s] * c,
                                    a * b * derivatives[2][t]};
  }
  return basis;
}

inline Jacobian jacobian_from_gradients(const Nodes &nodes, const Nodes &gradients) {
  Jacobian jacobian{};
  for (std::size_t i = 1; i < nodes.size(); ++i)
    for (int d = 0; d < 3; ++d)
      for (int c = 0; c < 3; ++c)
        jacobian[d][c] += (nodes[i][c] - nodes[0][c]) * gradients[i][d];
  return jacobian;
}

inline void validate_geometry(const Nodes &nodes) {
  Nodes scaled;
  Point scale{};
  for (std::size_t i = 0; i < nodes.size(); ++i)
    for (int d = 0; d < 3; ++d) {
      scaled[i][d] = nodes[i][d] - nodes[0][d];
      if (!std::isfinite(scaled[i][d]))
        throw std::runtime_error("non-finite Hex27 geometry");
      scale[d] = std::max(scale[d], std::abs(scaled[i][d]));
    }
  if (std::any_of(scale.begin(), scale.end(), [](double value) { return value == 0.0; }))
    throw std::runtime_error("degenerate Hex27 Jacobian");
  for (auto &point : scaled)
    for (int d = 0; d < 3; ++d)
      point[d] /= scale[d];

  // The determinant has degree at most five in each coordinate. Convert samples
  // at i/5 to Bernstein coefficients using the inverse of the evaluation matrix.
  constexpr int inverse[6][6] = {{240, 0, 0, 0, 0, 0},
                                 {-308, 1200, -1200, 800, -300, 48},
                                 {269, -1450, 2950, -2300, 925, -154},
                                 {-154, 925, -2300, 2950, -1450, 269},
                                 {48, -300, 800, -1200, 1200, -308},
                                 {0, 0, 0, 0, 0, 240}};
  constexpr double margin = 1e-11; // Allow for rounding through all three basis conversions.
  std::array<double, 216> controls;
  for (int i = 0; i < 216; ++i) {
    const Point reference{(i / 36) / 5.0, (i / 6 % 6) / 5.0, (i % 6) / 5.0};
    controls[i] = tet10::determinant(
        jacobian_from_gradients(scaled, evaluate_basis(reference).reference_gradients));
    if (!(controls[i] > margin))
      throw std::runtime_error("inverted or degenerate Hex27 Jacobian");
  }
  for (int stride : {36, 6, 1}) {
    const auto samples = controls;
    for (int i = 0; i < 216; ++i) {
      const int row = i / stride % 6;
      const int start = i - row * stride;
      double sum = 0.0;
      for (int j = 0; j < 6; ++j)
        sum += inverse[row][j] * samples[start + j * stride];
      controls[i] = sum / 240.0;
    }
  }
  hex8::detail::certify_positive<5>(controls, margin, "Hex27");
}

inline const mfem::IntegrationRule &volume_rule() {
  return mfem::IntRules.Get(mfem::Geometry::CUBE, 7); // 4x4x4 Gauss rule.
}

inline mfem::DenseMatrix elastic_tangent(const Nodes &nodes,
                                         const linear_elastic::Material &material) {
  return tet10::integrate_tangent<27>(volume_rule(), material, [&](const auto &point) {
    const auto basis = evaluate_basis({point.x, point.y, point.z});
    const auto jacobian = jacobian_from_gradients(nodes, basis.reference_gradients);
    const double det = tet10::determinant(jacobian);
    if (!std::isfinite(det) || det <= 0.0)
      throw std::runtime_error("invalid Hex27 Jacobian at an elasticity quadrature point");
    return tet10::detail::ElasticPoint<27>{
        tet10::detail::physical_gradients(basis.reference_gradients, jacobian, det),
        point.weight * det};
  });
}

} // namespace hex27
