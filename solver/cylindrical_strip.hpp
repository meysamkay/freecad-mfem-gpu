// SPDX-License-Identifier: MIT
#pragma once

#include "shell_kinematics.hpp"

namespace shell_kinematics {

// Axially uniform cylindrical shell strip with axial strain suppressed.
// Each node stores tangent displacement u (mm), outward displacement w (mm)
// and tangential director change beta (rad). Arc orientation is increasing angle.
class CylindricalStrip2 {
public:
  CylindricalStrip2(double radius_mm, double arc_mm, double width_mm)
      : length_(arc_mm), width_(width_mm) {
    if (!positive(radius_mm) || !positive(arc_mm) || !positive(width_mm))
      throw std::invalid_argument("Cylindrical strip requires positive finite radius, arc length and width");
    const double half_angle = .5 * (arc_mm / radius_mm);
    if (!(half_angle > 0 && half_angle < .5 * std::acos(-1.)))
      throw std::invalid_argument("Cylindrical strip arc must be shorter than a semicircle");
    inverse_radius_ = 1 / radius_mm;
    // At the midpoint the tangential projection of a nodal tangent is cos(a).
    // The projected chord gradient therefore uses cot(a)/(2R), where a is
    // the half-angle. Its flat limit is 1/L, and it preserves rigid translation.
    gradient_ = (half_angle / std::tan(half_angle)) / arc_mm;
    if (!positive(inverse_radius_) || !positive(gradient_))
      throw std::invalid_argument("Cylindrical strip geometry is out of range");
  }

  // Unprojected linear fields, in the order (membrane, curvature, shear).
  // The derivative uses the geometry-consistent midpoint chord coefficient.
  mfem::DenseMatrix strain_operator(double fraction) const {
    mfem::DenseMatrix B(3, 6);
    B = 0.;
    for (int i = 0; i < 2; ++i) {
      const int d = 3 * i;
      const double N = i == 0 ? 1 - fraction : fraction, sign = i == 0 ? -1 : 1;
      B(0, d) = sign * gradient_;
      B(0, d + 1) = N * inverse_radius_;
      B(1, d + 2) = sign / length_;
      B(2, d) = -N * inverse_radius_;
      B(2, d + 1) = sign * gradient_;
      B(2, d + 2) = N;
    }
    return B;
  }

  mfem::DenseMatrix stiffness(const Section &section) const {
    // Element-average membrane and shear are represented exactly by the
    // midpoint of these linear fields. Curvature is already constant.
    const auto B = strain_operator(.5);
    const auto shell = section_stiffness(section);
    constexpr int slots[] = {0, 3, 6};
    mfem::DenseMatrix D(3), DB(3, 6), K(6);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        D(i, j) = shell(slots[i], slots[j]);
    mfem::Mult(D, B, DB);
    mfem::MultAtB(B, DB, K);
    K *= length_ * width_;
    if (K.CheckFinite() != 0)
      throw std::invalid_argument("Cylindrical strip stiffness is out of range");
    return K;
  }

private:
  static bool positive(double x) { return std::isfinite(x) && x > 0; }

  double length_, width_, inverse_radius_, gradient_;
};

} // namespace shell_kinematics
