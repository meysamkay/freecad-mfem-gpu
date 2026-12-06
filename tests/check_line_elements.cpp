// SPDX-License-Identifier: MIT
#include "line_elements.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>

namespace {
using namespace line_elements;
constexpr double L = 120, E = 210000, G = 80000;
constexpr Section section{40, 140, 380, 100};
constexpr Vector first{2, -3, 4}, second{74, 93, 4};
constexpr Vector x{.6, .8, 0}, y{-.64, .48, .6}, z{.48, -.36, .8};
constexpr Vector hint{y[0] + 2 * x[0], y[1] + 2 * x[1], y[2]};

void require(bool passed, const char *message) {
  if (!passed)
    throw std::runtime_error(message);
}

double dot(const Vector &a, const Vector &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Vector scale(double factor, const Vector &v) { return {factor * v[0], factor * v[1], factor * v[2]}; }

double error(const Vector &a, const Vector &b) {
  return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

Vector read(const mfem::Vector &v, int base) { return {v[base], v[base + 1], v[base + 2]}; }

void check_truss() {
  const auto stiffness = truss_stiffness(first, second, E, section.area_mm2);
  mfem::Vector trial(6), force(6);
  trial = 0.;
  for (int i = 0; i < 3; ++i)
    trial[3 + i] = x[i];
  stiffness.Mult(trial, force);
  const double axial = dot(read(force, 3), x);
  const double applied = 100;
  trial *= applied / axial;
  stiffness.Mult(trial, force);
  const auto expected = scale(applied * L / (E * section.area_mm2), x);
  const double displacement_error = error(read(trial, 3), expected);
  const double reaction_error = error(read(force, 0), scale(-applied, x));
  require(displacement_error <= 1e-12 && reaction_error <= 1e-9, "truss tension reference disagrees");

  for (int i = 0; i < 3; ++i)
    trial[3 + i] = y[i];
  stiffness.Mult(trial, force);
  require(force.Norml2() <= 1e-9, "truss acquired transverse stiffness");
  std::cout << "Truss axial displacement error " << displacement_error << " mm, reaction error "
            << reaction_error << " N\n";
}

struct Case {
  const char *name;
  Vector end_force, end_moment, displacement, rotation, clamp_moment;
};

void check_beam() {
  const auto basis = frame(first, second, hint);
  require(std::abs(basis.length_mm - L) <= 1e-12 && error(basis.axes[0], x) <= 1e-14 &&
          error(basis.axes[1], y) <= 1e-14 && error(basis.axes[2], z) <= 1e-14,
          "beam basis does not match the prescribed section orientation");
  const auto stiffness = beam_stiffness(first, second, hint, E, G, section);
  mfem::DenseMatrix free_matrix(6);
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      free_matrix(i, j) = stiffness(i + 6, j + 6);
  const mfem::DenseMatrixInverse solve(free_matrix, true);
  constexpr double F = 100, T = 3000, EIy = E * section.Iy_mm4, EIz = E * section.Iz_mm4;
  const Case cases[] = {
      {"Beam tension", scale(F, x), {}, scale(F * L / (E * section.area_mm2), x), {}, {}},
      {"Beam local-y bending", scale(F, y), {}, scale(F * L * L * L / (3 * EIz), y),
       scale(F * L * L / (2 * EIz), z), scale(-L * F, z)},
      {"Beam local-z bending", scale(F, z), {}, scale(F * L * L * L / (3 * EIy), z),
       scale(-F * L * L / (2 * EIy), y), scale(L * F, y)},
      {"Beam torsion", {}, scale(T, x), {}, scale(T * L / (G * section.torsion_constant_mm4), x), scale(-T, x)},
  };
  for (const auto &load : cases) {
    mfem::Vector rhs(6), u(6), displacement(12), residual(12);
    displacement = 0.;
    for (int i = 0; i < 3; ++i) {
      rhs[i] = load.end_force[i];
      rhs[3 + i] = load.end_moment[i];
    }
    solve.Mult(rhs, u);
    for (int i = 0; i < 6; ++i)
      displacement[6 + i] = u[i];
    stiffness.Mult(displacement, residual);
    const double du = error(read(displacement, 6), load.displacement);
    const double dr = error(read(displacement, 9), load.rotation);
    const double df = std::max(error(read(residual, 0), scale(-1, load.end_force)),
                               error(read(residual, 6), load.end_force));
    const double dm = std::max(error(read(residual, 3), load.clamp_moment),
                               error(read(residual, 9), load.end_moment));
    require(du <= 1e-12 && dr <= 1e-12 && df <= 1e-9 && dm <= 1e-8, "cantilever reference disagrees");
    std::cout << load.name << " displacement error " << du << " mm, rotation " << dr
              << " rad, force " << df << " N, moment " << dm << " N mm\n";
  }

  // Infinitesimal rigid rotation gives omega cross (second - first) at node 2.
  mfem::Vector rigid(12), residual(12);
  const Vector translation{.02, .03, -.07};
  for (int i = 0; i < 3; ++i) {
    rigid[i] = translation[i];
    rigid[3 + i] = rigid[9 + i] = .001 * z[i];
    rigid[6 + i] = translation[i] + .001 * L * y[i]; // z cross x = y.
  }
  stiffness.Mult(rigid, residual);
  for (int end : {0, 6})
    require(error(read(residual, end), {}) <= 1e-9 && error(read(residual, end + 3), {}) <= 1e-8,
            "beam resists rigid motion");
}

template <typename Evaluate>
void rejects(Evaluate evaluate) {
  try {
    evaluate();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("invalid line element was accepted");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  check_truss();
  check_beam();
  rejects([] { truss_stiffness(first, first, E, section.area_mm2); });
  rejects([] { beam_stiffness(first, second, x, E, G, section); });
  rejects([] { beam_stiffness(first, second, hint, E, G, {40, 140, 380, 0}); });
  std::cout << "PASS truss and beam tension, oriented bending, torsion and rigid motion\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
