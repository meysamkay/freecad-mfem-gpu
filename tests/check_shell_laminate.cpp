// SPDX-License-Identifier: MIT
#include "shell_laminate.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>

namespace {
using namespace shell_kinematics;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

// Closed form for the 0/+45 layup using explicit angle-specific stiffnesses
// and antiderivatives at the interfaces, independently of the ply transform.
mfem::DenseMatrix reference(double q11, double q22, double q12) {
  const double same = (q11 + q22 + 2 * q12) / 4;
  const double coupling = (q11 - q22) / 4;
  const double Q[2][3][3] = {{{q11, q12, 0}, {q12, q22, 0}, {0, 0, 6500}},
                             {{same + 6500, same - 6500, coupling},
                              {same - 6500, same + 6500, coupling},
                              {coupling, coupling, same - q12}}};
  constexpr double z[] = {-.25, .15, .75};
  mfem::DenseMatrix D(8);
  D = 0.;
  for (int a = 0; a < 6; ++a)
    for (int b = 0; b < 6; ++b) {
      const int power = 1 + a / 3 + b / 3;
      for (int ply = 0; ply < 2; ++ply)
        D(a, b) += Q[ply][a % 3][b % 3] * (std::pow(z[ply + 1], power) - std::pow(z[ply], power)) / power;
    }
  D(6, 6) = (5. / 6) * (.4 * 5000 + .6 * 4000);
  D(7, 7) = (5. / 6) * (.4 * 3000 + .6 * 4000);
  D(6, 7) = D(7, 6) = (5. / 6) * .6 * 1000;
  return D;
}

double matrix_error(const mfem::DenseMatrix &actual, const mfem::DenseMatrix &expected) {
  double error = 0;
  for (int i = 0; i < actual.Height(); ++i)
    for (int j = 0; j < actual.Width(); ++j)
      error = std::max(error, std::abs(actual(i, j) - expected(i, j)) / std::max(1., std::abs(expected(i, j))));
  return error;
}

void check_patch(const Laminate &laminate, const mfem::DenseMatrix &D, double q11, double q22, double q12) {
  constexpr double patch[] = {.002, -.001, .003, .0014, -.0008, .0012, -.004, .002};
  const FlatTri6 element({{{0, 0, 0}, {4, 0, 0}, {0, 3, 0}}});
  constexpr double points[][2] = {{0, 0}, {4, 0}, {0, 3}, {2, 0}, {2, 1.5}, {0, 1.5}};
  mfem::Vector u(FlatTri6::dofs), force(FlatTri6::dofs);
  for (int i = 0; i < 6; ++i) {
    const auto [x, y] = points[i];
    u[5 * i] = patch[0] * x + .5 * patch[2] * y;
    u[5 * i + 1] = patch[1] * y + .5 * patch[2] * x;
    u[5 * i + 2] = patch[6] * x + patch[7] * y -
                    .5 * (patch[3] * x * x + patch[4] * y * y + patch[5] * x * y);
    u[5 * i + 3] = -patch[4] * y - .5 * patch[5] * x;
    u[5 * i + 4] = patch[3] * x + .5 * patch[5] * y;
  }
  element.stiffness_from_section(laminate.stiffness()).Mult(u, force);
  double energy = 0;
  for (int i = 0; i < 8; ++i)
    for (int j = 0; j < 8; ++j)
      energy += 3 * patch[i] * D(i, j) * patch[j];  // half the triangle area
  const double energy_error = std::abs(.5 * (u * force) - energy);
  require(energy_error <= 1e-12, "Tri6 laminate energy differs from the analytical reference");
  double stress_error = 0;
  for (const auto &point : {std::array<double, 2>{.2, .3}, {.5, .5}, {0., 0.}}) {
    mfem::Vector strain(8);
    element.strain_operator(point[0], point[1]).Mult(u, strain);
    for (double fraction : {0., .5, 1.}) {
      const double z = .15 + .6 * fraction;
      const double ex = patch[0] + z * patch[3], ey = patch[1] + z * patch[4], g = patch[2] + z * patch[5];
      const double e1 = (ex + ey + g) / 2, e2 = (ex + ey - g) / 2;
      const double ref[] = {q11 * e1 + q12 * e2, q12 * e1 + q22 * e2, 6500 * (ey - ex)};
      const auto actual = laminate.ply_stress(1, fraction, strain);
      for (int i = 0; i < 3; ++i)
        stress_error = std::max(stress_error, std::abs(actual[i] - ref[i]));
    }
    require(std::abs(laminate.ply_stress(0, 1., strain)[0] - laminate.ply_stress(1, 0., strain)[0]) > 1.,
            "ply recovery should resolve each side of the interface");
  }
  std::cout << "Tri6 energy error " << energy_error << " N mm, +45 ply maximum stress error "
            << stress_error << " MPa\n";
  require(stress_error <= 1e-10, "ply stress field differs from the analytical reference");
}

template <typename Operation>
void rejects(Operation operation) {
  try {
    operation();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("invalid laminate or ply stress request was accepted");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  constexpr double E1 = 120000, E2 = 12000, nu = .25;
  const double denom = 1 - nu * nu * E2 / E1;
  const double q11 = E1 / denom, q22 = E2 / denom, q12 = nu * E2 / denom;
  const Ply lower{.4, 0, E1, E2, nu, 6500, 5000, 3000};
  const Ply upper{.6, std::acos(-1.) / 4, E1, E2, nu, 6500, 5000, 3000};
  const Laminate laminate({lower, upper}, .25);
  const auto D = reference(q11, q22, q12);
  const double error = matrix_error(laminate.stiffness(), D);
  const double G = 2100 / (2 * (1 + .27));
  const Laminate single({{.8, .3, 2100, 2100, .27, G, G, G}}, -.35);
  const double isotropic_error = matrix_error(single.stiffness(), section_stiffness({2100, .27, .8, -.35}));
  std::cout << "Laminate stiffness max scaled error " << error << ", single isotropic ply " << isotropic_error << '\n';
  require(error <= 1e-11 && isotropic_error <= 1e-11, "laminate section stiffness differs from the reference");
  check_patch(laminate, D, q11, q22, q12);
  rejects([] { Laminate({}, 0); });
  rejects([&] {
    Ply invalid = lower;
    invalid.nu12 = 4;
    Laminate({invalid}, 0);
  });
  rejects([&] { laminate.ply_stress(2, .5, mfem::Vector(8)); });
  rejects([&] { laminate.ply_stress(0, -1, mfem::Vector(8)); });
  std::cout << "PASS laminate section stiffness and ply stress field\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
