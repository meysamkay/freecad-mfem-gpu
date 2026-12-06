// SPDX-License-Identifier: MIT
#pragma once

#include "line_elements.hpp"

namespace line_elements {

enum class MassForm { consistent, lumped };

// One Euler–Bernoulli bending plane, ordered (w0, slope0, w1, slope1).
// In an N-mm-s model line mass is in tonne/mm (N s²/mm²).
// Only the distributed transverse inertia enters the Hermite kinetic energy.
inline mfem::DenseMatrix beam_bending_mass(double length_mm, double line_mass_tonne_per_mm, MassForm form) {
  if (!detail::positive(length_mm) || !detail::positive(line_mass_tonne_per_mm))
    throw std::invalid_argument("Beam mass requires positive finite length and line mass");
  const double mass = length_mm * line_mass_tonne_per_mm;
  const double length2 = length_mm * length_mm;
  mfem::DenseMatrix M(4);
  if (form == MassForm::lumped) {
    // HRZ diagonal scaling. The two translational diagonals sum to the
    // physical mass, and the slope diagonals retain their inertia weighting.
    M = 0.;
    M(0, 0) = M(2, 2) = mass / 2;
    M(1, 1) = M(3, 3) = mass * length2 / 78;
  } else {
    const double table[4][4] = {{156, 22 * length_mm, 54, -13 * length_mm},
                                {22 * length_mm, 4 * length2, 13 * length_mm, -3 * length2},
                                {54, 13 * length_mm, 156, -22 * length_mm},
                                {-13 * length_mm, -3 * length2, -22 * length_mm, 4 * length2}};
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        M(i, j) = (mass / 420) * table[i][j];
  }
  if (M.CheckFinite() != 0 || M(0, 0) <= 0 || M(1, 1) <= 0)
    throw std::invalid_argument("Beam mass is out of range");
  return M;
}

} // namespace line_elements
