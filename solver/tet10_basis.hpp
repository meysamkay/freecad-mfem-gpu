// SPDX-License-Identifier: MIT
#pragma once

#include <array>

namespace tet10 {

struct Basis {
  std::array<double, 10> values;
  std::array<std::array<double, 3>, 10> reference_gradients;
};

// Reference coordinates satisfy r, s, t >= 0 and r + s + t <= 1.
// Slots follow MFEM H1 order: vertices 0, 1, 2, 3, then edges 01, 02, 03, 12, 13, 23.
inline Basis evaluate_basis(double r, double s, double t) {
  const double lambda[4] = {1.0 - r - s - t, r, s, t};
  constexpr double dlambda[4][3] = {
      {-1.0, -1.0, -1.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
  Basis basis;
  for (int i = 0; i < 4; ++i) {
    basis.values[i] = lambda[i] * (2.0 * lambda[i] - 1.0);
    for (int d = 0; d < 3; ++d)
      basis.reference_gradients[i][d] = (4.0 * lambda[i] - 1.0) * dlambda[i][d];
  }

  int edge = 4;
  for (int i = 0; i < 4; ++i) {
    for (int j = i + 1; j < 4; ++j, ++edge) {
      basis.values[edge] = 4.0 * lambda[i] * lambda[j];
      for (int d = 0; d < 3; ++d)
        basis.reference_gradients[edge][d] =
            4.0 * (dlambda[i][d] * lambda[j] + lambda[i] * dlambda[j][d]);
    }
  }
  return basis;
}

} // namespace tet10
