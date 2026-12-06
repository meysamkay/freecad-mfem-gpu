// SPDX-License-Identifier: MIT
#pragma once

#include "linear_isotropic.hpp"
#include "tri6_surface.hpp"

namespace shell_kinematics {

struct Section {
  double young_MPa, poisson, thickness_mm, offset_mm;
  double shear_factor = 5. / 6;
};

// Generalized order: (exx, eyy, gamma_xy), (kxx, kyy, kxy), (gamma_xz, gamma_yz).
// The curvatures multiply z measured from the nodal plane. Positive offset moves
// the physical midsurface along the positive normal.
inline mfem::DenseMatrix section_stiffness(const Section &s) {
  if (!std::isfinite(s.thickness_mm) || s.thickness_mm <= 0 || !std::isfinite(s.offset_mm) ||
      !std::isfinite(s.shear_factor) || s.shear_factor <= 0)
    throw std::invalid_argument("Shell requires positive finite thickness and shear factor and a finite offset");
  const linear_isotropic::Material material(s.young_MPa, s.poisson);
  const double G = material.shear_modulus(), E = s.young_MPa / (1 - s.poisson * s.poisson);
  const double t = s.thickness_mm, z = s.offset_mm;
  const double moments[] = {t, t * z, t * (z * z + t * t / 12)};
  const double plane[3][3] = {{E, E * s.poisson, 0}, {E * s.poisson, E, 0}, {0, 0, G}};
  mfem::DenseMatrix D(8);
  D = 0.;
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b)
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          D(3 * a + i, 3 * b + j) = moments[a + b] * plane[i][j];
  D(6, 6) = D(7, 7) = t * s.shear_factor * G;
  if (D.CheckFinite() != 0)
    throw std::invalid_argument("Shell section stiffness is out of range");
  return D;
}

// Affine flat Tri6 with midsides 01, 12 and 20. Per node the local DOFs are
// (u, v, w, rotation_x, rotation_y), with no drilling DOF. The same strain
// operator supplies the membrane-only element using (u, v) at each node.
class FlatTri6 {
public:
  using Vector = tri6::Vector;
  static constexpr int nodes = 6, dofs = 5 * nodes, membrane_dofs = 2 * nodes;

  explicit FlatTri6(const std::array<Vector, 3> &corners) {
    Vector ab{}, ac{};
    for (int i = 0; i < 3; ++i) {
      ab[i] = corners[1][i] - corners[0][i];
      ac[i] = corners[2][i] - corners[0][i];
    }
    x1_ = norm(ab);
    if (!std::isfinite(x1_) || x1_ <= 0)
      throw std::invalid_argument("Shell triangle has an invalid first edge");
    for (int i = 0; i < 3; ++i)
      axes_[0][i] = ab[i] / x1_;
    auto normal = tri6::cross(axes_[0], ac);
    y2_ = norm(normal);
    if (!std::isfinite(y2_) || y2_ <= 0)
      throw std::invalid_argument("Shell triangle corners must define a nonzero finite area");
    for (int i = 0; i < 3; ++i) {
      axes_[2][i] = normal[i] / y2_;
      x2_ += ac[i] * axes_[0][i];
    }
    axes_[1] = tri6::cross(axes_[2], axes_[0]);
    if (!std::isfinite(x2_) || !std::isfinite(x1_ * y2_) || x1_ * y2_ <= 0)
      throw std::invalid_argument("Shell triangle geometry is out of range");
  }

  const std::array<Vector, 3> &axes() const { return axes_; }

  mfem::DenseMatrix strain_operator(double u, double v) const {
    static constexpr tri6::Nodes reference{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0},
                                           {.5, 0, 0}, {.5, .5, 0}, {0, .5, 0}}};
    const auto shape = tri6::evaluate_surface(reference, u, v);
    mfem::DenseMatrix B(8, dofs);
    B = 0.;
    for (int i = 0; i < nodes; ++i) {
      const int d = 5 * i;
      const double dx = shape.shape_du[i] / x1_;
      const double dy = (shape.shape_dv[i] - x2_ * dx) / y2_;
      B(0, d) = B(2, d + 1) = dx;
      B(1, d + 1) = B(2, d) = dy;
      // The tangential director change is (rotation_y, -rotation_x).
      B(3, d + 4) = dx;
      B(4, d + 3) = -dy;
      B(5, d + 3) = -dx;
      B(5, d + 4) = dy;
      B(6, d + 2) = dx;
      B(7, d + 2) = dy;
      B(6, d + 4) = shape.shape[i];
      B(7, d + 3) = -shape.shape[i];
    }
    return B;
  }

  mfem::DenseMatrix stiffness(const Section &section) const {
    return stiffness_from_section(section_stiffness(section));
  }

  mfem::DenseMatrix stiffness_from_section(const mfem::DenseMatrix &D) const {
    if (D.Height() != 8 || D.Width() != 8 || D.CheckFinite() != 0)
      throw std::invalid_argument("Shell requires a finite 8 by 8 section stiffness");
    mfem::DenseMatrix K(dofs), DB(8, dofs), contribution(dofs);
    K = 0.;
    // Products of the quadratic shear shape functions have degree four.
    const auto &rule = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, 4);
    for (int i = 0; i < rule.GetNPoints(); ++i) {
      const auto &point = rule.IntPoint(i);
      const auto B = strain_operator(point.x, point.y);
      mfem::Mult(D, B, DB);
      mfem::MultAtB(B, DB, contribution);
      K.Add(point.weight * (x1_ * y2_), contribution);
    }
    if (K.CheckFinite() != 0)
      throw std::invalid_argument("Shell element stiffness is out of range");
    return K;
  }

  mfem::DenseMatrix membrane_stiffness(const Section &section) const {
    const auto full = stiffness(section);
    mfem::DenseMatrix K(membrane_dofs);
    for (int i = 0; i < membrane_dofs; ++i)
      for (int j = 0; j < membrane_dofs; ++j)
        K(i, j) = full(5 * (i / 2) + i % 2, 5 * (j / 2) + j % 2);
    return K;
  }

private:
  static double norm(const Vector &v) { return std::hypot(v[0], v[1], v[2]); }

  std::array<Vector, 3> axes_{};
  double x1_, x2_ = 0, y2_;
};

} // namespace shell_kinematics
