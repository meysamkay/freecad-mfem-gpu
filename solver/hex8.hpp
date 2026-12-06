// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_elasticity.hpp"

namespace hex8 {

using tet10::Jacobian;
using tet10::Point;
using Nodes = std::array<Point, 8>;

// MFEM cube vertex order on [0,1]^3.
inline constexpr Nodes reference_nodes{
    {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}};

struct Basis {
  std::array<double, 8> values;
  Nodes reference_gradients;
};

inline Basis evaluate_basis(const Point &reference) {
  Basis basis;
  for (int i = 0; i < 8; ++i) {
    Point factors, signs;
    for (int d = 0; d < 3; ++d) {
      const bool upper = reference_nodes[i][d] == 1.0;
      factors[d] = upper ? reference[d] : 1.0 - reference[d];
      signs[d] = upper ? 1.0 : -1.0;
    }
    basis.values[i] = factors[0] * factors[1] * factors[2];
    for (int d = 0; d < 3; ++d)
      basis.reference_gradients[i][d] = signs[d] * factors[(d + 1) % 3] * factors[(d + 2) % 3];
  }
  return basis;
}

inline Jacobian jacobian_from_gradients(const Nodes &nodes, const Nodes &gradients) {
  Jacobian jacobian{};
  for (int i = 1; i < 8; ++i)
    for (int d = 0; d < 3; ++d)
      for (int c = 0; c < 3; ++c)
        jacobian[d][c] += (nodes[i][c] - nodes[0][c]) * gradients[i][d];
  return jacobian;
}

inline Jacobian evaluate_jacobian(const Nodes &nodes, const Point &reference) {
  return jacobian_from_gradients(nodes, evaluate_basis(reference).reference_gradients);
}

namespace detail {

using Coefficients = std::array<double, 27>;

template <int Degree>
void certify_positive(const std::array<double, (Degree + 1) * (Degree + 1) * (Degree + 1)> &control,
                      double margin, const char *family, int depth = 0) {
  constexpr int side = Degree + 1, plane = side * side, count = plane * side;
  // Endpoint coefficients equal determinant values at the corners of this subcube.
  for (int i : {0, Degree})
    for (int j : {0, Degree})
      for (int k : {0, Degree})
        if (!(control[plane * i + side * j + k] > margin))
          throw std::runtime_error(std::string("inverted or degenerate ") + family + " Jacobian");
  if (*std::min_element(control.begin(), control.end()) > margin)
    return;
  if (depth == 18)
    throw std::runtime_error(std::string("cannot certify a positive ") + family + " Jacobian");

  // Split the tensor-product Bernstein polynomial at the midpoint of one axis.
  const int stride = std::array<int, 3>{plane, side, 1}[depth % 3];
  std::array<double, count> left, right;
  for (int i = 0; i < count; ++i) {
    if (i / stride % side != 0)
      continue;
    std::array<double, side> line;
    for (int j = 0; j < side; ++j)
      line[j] = control[i + j * stride];
    for (int level = 0; level < side; ++level) {
      left[i + level * stride] = line[0];
      right[i + (Degree - level) * stride] = line[Degree - level];
      for (int j = 0; j < Degree - level; ++j)
        line[j] = 0.5 * (line[j] + line[j + 1]);
    }
  }
  certify_positive<Degree>(left, margin, family, depth + 1);
  certify_positive<Degree>(right, margin, family, depth + 1);
}

} // namespace detail

inline void validate_geometry(const Nodes &nodes) {
  std::array<Jacobian, 27> samples;
  Point scale{};
  for (int i = 0; i < 27; ++i) {
    samples[i] = evaluate_jacobian(nodes, {0.5 * (i / 9), 0.5 * (i / 3 % 3), 0.5 * (i % 3)});
    for (const auto &column : samples[i])
      for (int c = 0; c < 3; ++c) {
        if (!std::isfinite(column[c]))
          throw std::runtime_error("non-finite Hex8 Jacobian");
        scale[c] = std::max(scale[c], std::abs(column[c]));
      }
  }
  if (std::any_of(scale.begin(), scale.end(), [](double value) { return value == 0.0; }))
    throw std::runtime_error("degenerate Hex8 Jacobian");

  // For a trilinear map, det J has degree at most two in each coordinate. Convert its
  // samples at 0, 1/2 and 1 into tensor-product Bernstein coefficients.
  detail::Coefficients control;
  for (int i = 0; i < 27; ++i) {
    for (auto &column : samples[i])
      for (int c = 0; c < 3; ++c)
        column[c] /= scale[c];
    control[i] = tet10::determinant(samples[i]);
    if (!(control[i] > 64.0 * std::numeric_limits<double>::epsilon()))
      throw std::runtime_error("inverted or degenerate Hex8 Jacobian");
  }
  for (int stride : {9, 3, 1})
    for (int i = 0; i < 27; ++i)
      if (i / stride % 3 == 1)
        control[i] = 2.0 * control[i] - 0.5 * (control[i - stride] + control[i + stride]);
  detail::certify_positive<2>(control, 64.0 * std::numeric_limits<double>::epsilon(), "Hex8");
}

inline const mfem::IntegrationRule &volume_rule() {
  return mfem::IntRules.Get(mfem::Geometry::CUBE, 3); // 2x2x2 Gauss rule.
}

inline mfem::DenseMatrix elastic_tangent(const Nodes &nodes,
                                         const linear_elastic::Material &material) {
  return tet10::integrate_tangent<8>(volume_rule(), material, [&](const auto &point) {
    const auto basis = evaluate_basis({point.x, point.y, point.z});
    const auto jacobian = jacobian_from_gradients(nodes, basis.reference_gradients);
    const double det = tet10::determinant(jacobian);
    if (!std::isfinite(det) || det <= 0.0)
      throw std::runtime_error("invalid Hex8 Jacobian at an elasticity quadrature point");
    return tet10::detail::ElasticPoint<8>{
        tet10::detail::physical_gradients(basis.reference_gradients, jacobian, det),
        point.weight * det};
  });
}

} // namespace hex8
