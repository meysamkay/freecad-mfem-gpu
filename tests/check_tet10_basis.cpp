// SPDX-License-Identifier: MIT
#include "tet10_basis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>

using Point = std::array<double, 3>;

static tet10::Basis evaluate(const Point &x) { return tet10::evaluate_basis(x[0], x[1], x[2]); }

static double max_error(double previous, double difference) {
  return std::isfinite(difference) ? std::max(previous, std::abs(difference))
                                   : std::numeric_limits<double>::infinity();
}

int main() {
  constexpr Point nodes[] = {{0, 0, 0},   {1, 0, 0},   {0, 1, 0},     {0, 0, 1},     {0.5, 0, 0},
                             {0, 0.5, 0}, {0, 0, 0.5}, {0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};
  double nodal_error = 0.0;
  for (int i = 0; i < 10; ++i) {
    const auto basis = evaluate(nodes[i]);
    for (int j = 0; j < 10; ++j)
      nodal_error = max_error(nodal_error, basis.values[j] - (i == j ? 1.0 : 0.0));
  }

  double unity_error = 0.0;
  double gradient_sum_error = 0.0;
  double derivative_error = 0.0;
  constexpr double step = 1.0 / 1024.0;
  for (const Point x : {Point{0.25, 0.25, 0.25}, Point{0.13, 0.27, 0.19}, Point{0.38, 0.12, 0.41},
                        Point{0.5, 0.25, 0.0}}) {
    const auto basis = evaluate(x);
    unity_error = max_error(unity_error,
                            std::accumulate(basis.values.begin(), basis.values.end(), 0.0) - 1.0);
    for (int d = 0; d < 3; ++d) {
      auto left = x;
      auto right = x;
      left[d] -= step;
      right[d] += step;
      const auto lower = evaluate(left);
      const auto upper = evaluate(right);
      double gradient_sum = 0.0;
      for (int i = 0; i < 10; ++i) {
        // The centered difference differentiates a quadratic exactly in exact arithmetic.
        const double difference = (upper.values[i] - lower.values[i]) / (2.0 * step);
        derivative_error =
            max_error(derivative_error, basis.reference_gradients[i][d] - difference);
        gradient_sum += basis.reference_gradients[i][d];
      }
      gradient_sum_error = max_error(gradient_sum_error, gradient_sum);
    }
  }

  const bool pass = nodal_error <= 1e-14 && unity_error <= 1e-14 && gradient_sum_error <= 1e-14 &&
                    derivative_error <= 1e-12;
  std::cout << (pass ? "PASS" : "FAIL") << " Tet10 maximum absolute errors\n"
            << "  nodal Kronecker delta: " << nodal_error << " (tol 1e-14)\n"
            << "  partition of unity:    " << unity_error << " (tol 1e-14)\n"
            << "  gradient sum:          " << gradient_sum_error << " (tol 1e-14)\n"
            << "  centered derivative:   " << derivative_error << " (tol 1e-12)\n";
  return pass ? 0 : 1;
}
