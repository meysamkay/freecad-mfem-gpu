// SPDX-License-Identifier: MIT
#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <mfem.hpp>

namespace line_elements {

using Vector = std::array<double, 3>;

struct Section {
  double area_mm2, Iy_mm4, Iz_mm4, torsion_constant_mm4;
};

struct ShearAreas {
  double y_mm2, z_mm2; // Effective shear areas, including shear correction factors.
};

struct Frame {
  double length_mm;
  std::array<Vector, 3> axes; // Local x, y and z in global coordinates.
};

namespace detail {

inline bool positive(double value) { return std::isfinite(value) && value > 0; }

inline double norm(const Vector &v) { return std::hypot(v[0], v[1], v[2]); }

inline Vector cross(const Vector &a, const Vector &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

inline Vector divide(Vector v, double magnitude) {
  for (auto &value : v)
    value /= magnitude;
  return v;
}

inline double direction(const Vector &first, const Vector &second, Vector &axis) {
  for (int d = 0; d < 3; ++d)
    axis[d] = second[d] - first[d];
  const double length = norm(axis);
  if (!positive(length))
    throw std::invalid_argument("Line element requires finite, distinct end points");
  axis = divide(axis, length);
  return length;
}

inline void spring(mfem::DenseMatrix &matrix, int a, int b, double stiffness) {
  matrix(a, a) = matrix(b, b) = stiffness;
  matrix(a, b) = matrix(b, a) = -stiffness;
}

inline void directional_spring(mfem::DenseMatrix &matrix, int first, int second,
                               const Vector &axis, double stiffness) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      const double entry = stiffness * axis[i] * axis[j];
      matrix(first + i, first + j) = matrix(second + i, second + j) = entry;
      matrix(first + i, second + j) = matrix(second + i, first + j) = -entry;
    }
}

inline void bending(mfem::DenseMatrix &matrix, int displacement, int rotation,
                    double sign, double EI_over_L, double length, double shear_rigidity) {
  // The exact prismatic Timoshenko block uses psi = 1/(1 + 12 EI/(GA_eff L^2)).
  // Zero shear_rigidity is the internal sentinel for the Euler-Bernoulli limit.
  const double psi = shear_rigidity == 0 ? 1 : 1 / (1 + 12 * (EI_over_L / length / shear_rigidity));
  const double a = 12 * (EI_over_L / length / length) * psi;
  const double b = sign * 6 * (EI_over_L / length) * psi;
  const double c = (1 + 3 * psi) * EI_over_L, d = (3 * psi - 1) * EI_over_L;
  const double block[4][4] = {
      {a, b, -a, b}, {b, c, -b, d}, {-a, -b, a, -b}, {b, d, -b, c},
  };
  const int indices[] = {displacement, rotation, displacement + 6, rotation + 6};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      matrix(indices[i], indices[j]) = block[i][j];
}

} // namespace detail

// The component of section_y perpendicular to the chord defines the local y axis.
inline Frame frame(const Vector &first, const Vector &second, const Vector &section_y) {
  Frame result{};
  auto &[x, y, z] = result.axes;
  result.length_mm = detail::direction(first, second, x);
  const double scale = detail::norm(section_y);
  if (!detail::positive(scale))
    throw std::invalid_argument("Beam section y direction must be finite and nonzero");
  z = detail::cross(x, detail::divide(section_y, scale));
  const double sine = detail::norm(z);
  if (sine <= 64 * std::numeric_limits<double>::epsilon())
    throw std::invalid_argument("Beam section y direction must not be parallel to the chord");
  z = detail::divide(z, sine);
  y = detail::cross(z, x);
  return result;
}

// Global translations, ordered x/y/z at each of the two nodes.
inline mfem::DenseMatrix truss_stiffness(const Vector &first, const Vector &second,
                                        double young_MPa, double area_mm2) {
  if (!detail::positive(young_MPa) || !detail::positive(area_mm2))
    throw std::invalid_argument("Truss requires positive finite Young's modulus and area");
  Vector x;
  const double length = detail::direction(first, second, x);
  const double k = young_MPa * (area_mm2 / length);
  if (!detail::positive(k))
    throw std::invalid_argument("Truss axial stiffness is out of range");
  mfem::DenseMatrix stiffness(6);
  detail::directional_spring(stiffness, 0, 3, x, k);
  return stiffness;
}

// Collinear translational and rotational springs between two beam-order nodes.
// The direction is independent of the node positions. A zero stiffness releases that mode.
inline mfem::DenseMatrix connector_stiffness(const Vector &direction, double linear_N_per_mm,
                                             double rotational_N_mm_per_rad) {
  const double magnitude = detail::norm(direction);
  if (!detail::positive(magnitude) || !std::isfinite(linear_N_per_mm) || linear_N_per_mm < 0 ||
      !std::isfinite(rotational_N_mm_per_rad) || rotational_N_mm_per_rad < 0)
    throw std::invalid_argument("Connector requires a finite nonzero direction and nonnegative finite stiffnesses");
  const auto axis = detail::divide(direction, magnitude);
  mfem::DenseMatrix stiffness(12);
  stiffness = 0.;
  detail::directional_spring(stiffness, 0, 6, axis, linear_N_per_mm);
  detail::directional_spring(stiffness, 3, 9, axis, rotational_N_mm_per_rad);
  return stiffness;
}

namespace detail {

inline mfem::DenseMatrix beam_matrix(const Vector &first, const Vector &second, const Vector &section_y,
                                    double young_MPa, double shear_MPa, const Section &section,
                                    double shear_y, double shear_z) {
  if (!positive(young_MPa) || !positive(shear_MPa) || !positive(section.area_mm2) ||
      !positive(section.Iy_mm4) || !positive(section.Iz_mm4) || !positive(section.torsion_constant_mm4))
    throw std::invalid_argument("Beam requires positive finite moduli, area, bending moments and torsion constant");
  const auto geometry = frame(first, second, section_y);
  const double L = geometry.length_mm;
  mfem::DenseMatrix local(12), transform(12), work(12), global(12);
  local = 0.;
  transform = 0.;
  spring(local, 0, 6, young_MPa * (section.area_mm2 / L));
  spring(local, 3, 9, shear_MPa * (section.torsion_constant_mm4 / L));
  // The rotation about z is the y slope, and rotation about y is its negative z counterpart.
  bending(local, 1, 5, 1, young_MPa * (section.Iz_mm4 / L), L, shear_y);
  bending(local, 2, 4, -1, young_MPa * (section.Iy_mm4 / L), L, shear_z);
  for (int block = 0; block < 12; block += 3)
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        transform(block + i, block + j) = geometry.axes[i][j];
  mfem::Mult(local, transform, work);
  mfem::MultAtB(transform, work, global);
  if (global.CheckFinite() != 0)
    throw std::invalid_argument("Beam stiffness is out of range");
  return global;
}

} // namespace detail

// Two-node prismatic Euler-Bernoulli beam with Saint-Venant torsion.
// Per node, DOFs are three global translations in mm and three rotations in radians.
inline mfem::DenseMatrix beam_stiffness(const Vector &first, const Vector &second, const Vector &section_y,
                                       double young_MPa, double shear_MPa, const Section &section) {
  return detail::beam_matrix(first, second, section_y, young_MPa, shear_MPa, section, 0, 0);
}

// Exact static stiffness for a prismatic two-node Timoshenko beam.
inline mfem::DenseMatrix timoshenko_beam_stiffness(const Vector &first, const Vector &second,
                                                   const Vector &section_y, double young_MPa, double shear_MPa,
                                                   const Section &section, const ShearAreas &areas) {
  const double shear_y = shear_MPa * areas.y_mm2, shear_z = shear_MPa * areas.z_mm2;
  if (!detail::positive(areas.y_mm2) || !detail::positive(areas.z_mm2) ||
      !detail::positive(shear_y) || !detail::positive(shear_z))
    throw std::invalid_argument("Timoshenko beam requires positive finite effective shear areas and rigidities");
  return detail::beam_matrix(first, second, section_y, young_MPa, shear_MPa, section, shear_y, shear_z);
}

} // namespace line_elements
