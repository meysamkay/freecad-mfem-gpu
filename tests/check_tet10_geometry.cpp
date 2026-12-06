// SPDX-License-Identifier: MIT
#include "tet10_geometry.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

using tet10::Nodes;
using tet10::Point;

static constexpr Nodes reference_nodes = {
    Point{0, 0, 0},   Point{1, 0, 0},   Point{0, 1, 0},     Point{0, 0, 1},     Point{0.5, 0, 0},
    Point{0, 0.5, 0}, Point{0, 0, 0.5}, Point{0.5, 0.5, 0}, Point{0.5, 0, 0.5}, Point{0, 0.5, 0.5}};

static int factorial(int n) {
  int result = 1;
  for (int i = 2; i <= n; ++i)
    result *= i;
  return result;
}

static void check(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

int main() {
  constexpr double tolerance = 1e-14;
  const auto &rule = tet10::volume_rule();
  double monomial_error = 0.0;
  for (int a = 0; a <= 5; ++a)
    for (int b = 0; a + b <= 5; ++b)
      for (int c = 0; a + b + c <= 5; ++c) {
        double integrated = 0.0;
        for (int i = 0; i < rule.GetNPoints(); ++i) {
          const auto &p = rule.IntPoint(i);
          check(p.weight > 0.0, "expected positive quadrature weights");
          integrated += p.weight * std::pow(p.x, a) * std::pow(p.y, b) * std::pow(p.z, c);
        }
        const double exact =
            double(factorial(a) * factorial(b) * factorial(c)) / factorial(a + b + c + 3);
        monomial_error = std::max(monomial_error, std::abs(integrated - exact));
      }
  check(monomial_error <= tolerance, "reference monomial integral differs from analytic value");

  auto w01d2 = reference_nodes;
  w01d2[7][2] = -0.125;
  auto stretched = reference_nodes;
  auto folded = reference_nodes;
  auto positive = reference_nodes;
  for (std::size_t i = 0; i < reference_nodes.size(); ++i) {
    const auto [r, s, t] = reference_nodes[i];
    stretched[i][2] = (1.0 + r) * t;
    // det J = (r - 0.24)(r - 0.26). All quadrature points and vertices miss the fold.
    folded[i] = {r, (r - 0.24) * s, (r - 0.26) * t};
    // det J = (r - 0.25)^2 + 0.02^2. The first Bernstein bounds are inconclusive.
    positive[i] = {r, (r - 0.25) * s - 0.02 * t, 0.02 * s + (r - 0.25) * t};
  }
  tet10::validate_geometry(w01d2);
  tet10::validate_geometry(stretched);
  tet10::validate_geometry(positive);
  double jacobian_error = 0.0;
  double volume = 0.0;
  for (int i = 0; i < rule.GetNPoints(); ++i) {
    const auto &p = rule.IntPoint(i);
    const Point x{p.x, p.y, p.z};
    const tet10::Jacobian exact = {Point{1, 0, -p.y / 2}, Point{0, 1, -p.x / 2}, Point{0, 0, 1}};
    const auto jacobian = tet10::evaluate_jacobian(w01d2, x);
    for (int d = 0; d < 3; ++d)
      for (int c = 0; c < 3; ++c)
        jacobian_error = std::max(jacobian_error, std::abs(jacobian[d][c] - exact[d][c]));
    volume += p.weight * tet10::determinant(tet10::evaluate_jacobian(stretched, x));
    check(tet10::determinant(tet10::evaluate_jacobian(folded, x)) > 0.0,
          "folded fixture must appear valid at the quadrature points");
  }
  check(tet10::determinant(tet10::evaluate_jacobian(folded, {0.25, 0.25, 0.25})) < 0.0,
        "folded fixture must have an interior inversion");
  const double volume_error = std::abs(volume - 5.0 / 24.0);
  check(jacobian_error <= tolerance && volume_error <= tolerance,
        "curved Jacobian or integrated volume differs from analytic value");
  bool rejected = false;
  try {
    tet10::validate_geometry(folded);
  } catch (const std::runtime_error &error) {
    rejected = std::string(error.what()).find("curved Tet10 Jacobian") != std::string::npos;
  }
  check(rejected, "geometry validation accepted an inverted curved Tet10");
  std::cout << "PASS: degree-five monomial max error " << monomial_error << ", Jacobian max error "
            << jacobian_error << ", volume error " << volume_error << " (tolerance " << tolerance
            << "); interior fold rejected\n";
}
