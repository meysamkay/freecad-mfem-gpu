// SPDX-License-Identifier: MIT
#include "hex8.hpp"

#include <iostream>

int main() {
  double nodal_error = 0.0;
  for (int i = 0; i < 8; ++i) {
    const auto basis = hex8::evaluate_basis(hex8::reference_nodes[i]);
    for (int j = 0; j < 8; ++j)
      nodal_error = std::max(nodal_error, std::abs(basis.values[j] - (i == j ? 1.0 : 0.0)));
  }
  const hex8::Point x{0.13, 0.57, 0.89};
  const auto basis = hex8::evaluate_basis(x);
  double sum = 0.0;
  hex8::Point derivative_sum{}, interpolation{};
  for (int i = 0; i < 8; ++i) {
    sum += basis.values[i];
    for (int d = 0; d < 3; ++d) {
      derivative_sum[d] += basis.reference_gradients[i][d];
      interpolation[d] += basis.values[i] * hex8::reference_nodes[i][d];
    }
  }
  double interpolation_error = 0.0, derivative_error = 0.0;
  for (int d = 0; d < 3; ++d) {
    interpolation_error = std::max(interpolation_error, std::abs(interpolation[d] - x[d]));
    derivative_error = std::max(derivative_error, std::abs(derivative_sum[d]));
  }
  const double jacobian_error =
      std::abs(tet10::determinant(hex8::evaluate_jacobian(hex8::reference_nodes, x)) - 1.0);
  const double error = std::max(
      {nodal_error, std::abs(sum - 1.0), interpolation_error, derivative_error, jacobian_error});
  constexpr double tolerance = 1e-14;
  std::cout << (error <= tolerance ? "PASS" : "FAIL")
            << " Hex8 nodal interpolation, partition of unity, derivative sums and unit Jacobian\n"
            << "  maximum error: " << error << " (tol " << tolerance << ")\n";
  return error <= tolerance ? 0 : 1;
}
