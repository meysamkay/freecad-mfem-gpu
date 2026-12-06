// SPDX-License-Identifier: MIT
#include "hex27.hpp"

#include <iostream>

int main() {
  mfem::H1_HexahedronElement reference(2);
  mfem::Vector values(27);
  mfem::DenseMatrix gradients(27, 3);
  double error = 0.0;
  for (int i = 0; i <= 27; ++i) {
    mfem::IntegrationPoint point{};
    if (i == 27)
      point.Set3(0.13, 0.57, 0.89);
    else
      point = reference.GetNodes().IntPoint(i);
    const auto basis = hex27::evaluate_basis({point.x, point.y, point.z});
    if (i < 27)
      for (int j = 0; j < 27; ++j)
        error = std::max(error, std::abs(basis.values[j] - (i == j ? 1.0 : 0.0)));
    reference.CalcShape(point, values);
    reference.CalcDShape(point, gradients);
    for (int j = 0; j < 27; ++j) {
      error = std::max(error, std::abs(basis.values[j] - values(j)));
      for (int d = 0; d < 3; ++d)
        error = std::max(error, std::abs(basis.reference_gradients[j][d] - gradients(j, d)));
    }
  }
  constexpr double tolerance = 1e-14;
  std::cout << (error <= tolerance ? "PASS" : "FAIL")
            << " Hex27 nodal interpolation, MFEM slot order and gradients, max error " << error
            << " (tol " << tolerance << ")\n";
  return error <= tolerance ? 0 : 1;
}
