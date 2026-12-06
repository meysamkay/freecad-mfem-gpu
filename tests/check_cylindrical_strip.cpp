// SPDX-License-Identifier: MIT
#include "cylindrical_strip.hpp"

#include <iomanip>
#include <iostream>

namespace {
using namespace shell_kinematics;
constexpr double radius = 50, width = 4, E = 70000, nu = .3;
constexpr int mode = 2;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

struct Reference {
  double load_per_mm, amplitude_mm;
};

Reference continuum(double thickness) {
  const double C = E / (1 - nu * nu), G = E / (2 * (1 + nu));
  const double A = width * thickness * C, D = A * thickness * thickness / 12;
  const double S = (5. / 6) * width * thickness * G;
  // With harmonic amplitudes e, k and g, eliminate the continuous tangent
  // displacement and rotation to get W = R^2/(m^2-1) * (k - e/R - m*g/R).
  const double scale = radius * radius / (mode * mode - 1);
  const double bending_compliance = scale * scale / D;
  const double extensional_compliance = (scale / radius) * (scale / radius) / A;
  const double shear_compliance = (mode * scale / radius) * (mode * scale / radius) / S;
  const double load = .05 / bending_compliance;
  return {load, load * (bending_compliance + extensional_compliance + shear_compliance)};
}

enum class Projection { both, membrane_only, shear_only, neither };

mfem::DenseMatrix comparison_matrix(const CylindricalStrip2 &element, const Section &section,
                                    double length, Projection mode) {
  if (mode == Projection::both)
    return element.stiffness(section);
  const auto midpoint = element.strain_operator(.5);
  const auto full = section_stiffness(section);
  mfem::DenseMatrix D(3), DB(3, 6), contribution(6), K(6);
  constexpr int slots[] = {0, 3, 6};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      D(i, j) = full(slots[i], slots[j]);
  K = 0.;
  // Two-point integration is exact for the linear unprojected strains.
  for (double sign : {-1., 1.}) {
    auto B = element.strain_operator(.5 * (1 + sign / std::sqrt(3.)));
    for (int i = 0; i < 6; ++i) {
      if (mode == Projection::membrane_only)
        B(0, i) = midpoint(0, i);
      if (mode == Projection::shear_only)
        B(2, i) = midpoint(2, i);
    }
    mfem::Mult(D, B, DB);
    mfem::MultAtB(B, DB, contribution);
    K.Add(.5 * length * width, contribution);
  }
  return K;
}

struct Solution {
  double amplitude_mm, residual;
};

Solution ring(int elements, double thickness, double load_per_mm, Projection projection) {
  const double angle = 2 * std::acos(-1.) / elements, arc = radius * angle;
  const CylindricalStrip2 element(radius, arc, width);
  const auto K = comparison_matrix(element, {E, nu, thickness, 0}, arc, projection);
  const int dofs = 3 * elements;
  mfem::DenseMatrix global(dofs), basis(dofs, 3), work(dofs, 3), reduced(3);
  global = 0.;
  basis = 0.;
  mfem::Vector force(dofs), rhs(3), amplitudes(3), state(dofs), residual(dofs);
  force = 0.;
  const double half_wave = .5 * mode * angle;
  const double sinc = std::sin(half_wave) / half_wave;
  for (int i = 0; i < elements; ++i) {
    const int nodes[] = {i, (i + 1) % elements};
    for (int a = 0; a < 6; ++a)
      for (int b = 0; b < 6; ++b)
        global(3 * nodes[a / 3] + a % 3, 3 * nodes[b / 3] + b % 3) += K(a, b);
    const double phase = mode * angle * i;
    // The ring is uniform, so the harmonics decouple and the loaded
    // harmonic excludes rigid modes. Check the residual in all ring DOFs.
    basis(3 * i, 0) = std::sin(phase);
    basis(3 * i + 1, 1) = std::cos(phase);
    basis(3 * i + 2, 2) = std::sin(phase) / radius;
    force[3 * i + 1] = load_per_mm * arc * sinc * sinc * std::cos(phase);
  }
  mfem::Mult(global, basis, work);
  mfem::MultAtB(basis, work, reduced);
  basis.MultTranspose(force, rhs);
  mfem::DenseMatrixInverse(reduced, true).Mult(rhs, amplitudes);
  basis.Mult(amplitudes, state);
  global.Mult(state, residual);
  residual -= force;
  double balance = 0;
  for (int i = 0; i < dofs; ++i)
    balance = std::max(balance, std::abs(residual[i]) / (i % 3 == 2 ? radius : 1));
  return {amplitudes[1], balance / force.Normlinf()};
}

void check_refinement(double thickness) {
  const auto reference = continuum(thickness);
  double previous = 0;
  for (int elements : {16, 32, 64, 128, 256}) {
    const auto actual = ring(elements, thickness, reference.load_per_mm, Projection::both);
    const double error = std::abs(actual.amplitude_mm / reference.amplitude_mm - 1);
    std::cout << "R/t " << radius / thickness << ", elements " << elements << ", radial amplitude "
              << actual.amplitude_mm << " mm, relative error " << error << ", equilibrium "
              << actual.residual << '\n';
    require(actual.residual <= 2e-5, "projected solve does not equilibrate the full ring");
    if (previous != 0)
      require(previous / error >= 3.5 && previous / error <= 4.5, "thin ring did not converge at second order");
    previous = error;
  }
  require(previous <= 1e-3, "finest projected ring missed the continuum tolerance");
}

void check_locking(double thickness) {
  const auto reference = continuum(thickness);
  const auto projected = ring(64, thickness, reference.load_per_mm, Projection::both);
  const auto membrane_only = ring(64, thickness, reference.load_per_mm, Projection::membrane_only);
  const auto shear_only = ring(64, thickness, reference.load_per_mm, Projection::shear_only);
  const auto full = ring(64, thickness, reference.load_per_mm, Projection::neither);
  std::cout << "Thin relative compliance, both projections " << projected.amplitude_mm / reference.amplitude_mm
            << ", membrane only " << membrane_only.amplitude_mm / reference.amplitude_mm
            << ", shear only " << shear_only.amplitude_mm / reference.amplitude_mm
            << ", neither " << full.amplitude_mm / reference.amplitude_mm << '\n';
  require(projected.amplitude_mm / reference.amplitude_mm > .99 &&
          membrane_only.amplitude_mm / reference.amplitude_mm < .1 &&
          shear_only.amplitude_mm / reference.amplitude_mm < .1 &&
          full.amplitude_mm / reference.amplitude_mm < .1, "locking controls did not recover thin compliance");
}

void check_rigid() {
  constexpr double angle = .23;
  const CylindricalStrip2 element(radius, radius * angle, width);
  const auto B = element.strain_operator(.5);
  mfem::Vector u(6), strain(3);
  for (int mode = 0; mode < 3; ++mode) {
    for (int i = 0; i < 2; ++i) {
      const double theta = angle * i;
      u[3 * i] = mode == 0 ? -std::sin(theta) : mode == 1 ? std::cos(theta) : radius;
      u[3 * i + 1] = mode == 0 ? std::cos(theta) : mode == 1 ? std::sin(theta) : 0;
      u[3 * i + 2] = mode == 2 ? 1 : 0;
    }
    B.Mult(u, strain);
    require(strain.Normlinf() <= 1e-14, "projected curved element resists rigid motion");
  }
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  check_rigid();
  check_refinement(radius / 20);
  check_refinement(radius / 2000);
  check_locking(radius / 2000);
  std::cout << "PASS projected cylindrical strip thin-ring benchmark and locking controls\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
