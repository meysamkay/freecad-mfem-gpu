// SPDX-License-Identifier: MIT
#include "shell_kinematics.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>

namespace {
using namespace shell_kinematics;
using UV = std::array<double, 2>;
using Triple = std::array<double, 3>;

constexpr UV points[] = {{0, 0}, {4, 0}, {1, 3}, {2, 0}, {2.5, 1.5}, {.5, 1.5}};
constexpr double area = 6;
constexpr FlatTri6::Vector x{.6, .8, 0}, y{-.64, .48, .6}, z{.48, -.36, .8};

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

FlatTri6 make_shell() {
  std::array<FlatTri6::Vector, 3> corners;
  const FlatTri6::Vector origin{2, -3, 4};
  for (int i = 0; i < 3; ++i)
    for (int d = 0; d < 3; ++d)
      corners[i][d] = origin[d] + points[i][0] * x[d] + points[i][1] * y[d];
  FlatTri6 element(corners);
  const std::array<FlatTri6::Vector, 3> expected{x, y, z};
  for (int i = 0; i < 3; ++i)
    for (int d = 0; d < 3; ++d)
      require(std::abs(element.axes()[i][d] - expected[i][d]) <= 1e-14, "shell local frame is incorrect");
  return element;
}

mfem::Vector displacement(const Triple &strain, const Triple &curvature) {
  mfem::Vector dofs(FlatTri6::dofs);
  for (int i = 0; i < FlatTri6::nodes; ++i) {
    const auto [x, y] = points[i];
    dofs[5 * i] = strain[0] * x + .5 * strain[2] * y;
    dofs[5 * i + 1] = strain[1] * y + .5 * strain[2] * x;
    dofs[5 * i + 2] = -.5 * (curvature[0] * x * x + curvature[1] * y * y + curvature[2] * x * y);
    dofs[5 * i + 3] = -curvature[1] * y - .5 * curvature[2] * x;
    dofs[5 * i + 4] = curvature[0] * x + .5 * curvature[2] * y;
  }
  return dofs;
}

std::array<Triple, 2> reference_resultants(const Section &s, const Triple &strain, const Triple &curvature) {
  // Independently integrate the plane stresses at two points in thickness.
  std::array<Triple, 2> result{};
  const double D = s.young_MPa / (1 - s.poisson * s.poisson);
  for (double sign : {-1., 1.}) {
    const double z = s.offset_mm + sign * s.thickness_mm / (2 * std::sqrt(3.));
    const double ex = strain[0] + z * curvature[0], ey = strain[1] + z * curvature[1];
    const double shear = strain[2] + z * curvature[2];
    const Triple point{D * (ex + s.poisson * ey), D * (ey + s.poisson * ex), .5 * D * (1 - s.poisson) * shear};
    for (int j = 0; j < 3; ++j) {
      const double increment = .5 * s.thickness_mm * point[j];
      result[0][j] += increment;
      result[1][j] += z * increment;
    }
  }
  return result;
}

mfem::Vector edge_load(const Triple &N, const Triple &M) {
  mfem::Vector edge(FlatTri6::dofs);
  edge = 0.;
  for (int i = 0; i < 3; ++i) {
    const int j = (i + 1) % 3;
    const double nx = points[j][1] - points[i][1], ny = points[i][0] - points[j][0];
    // n already includes edge length. Integrals of the quadratic edge
    // functions are 1/6, 1/6 and 2/3 times that length.
    const double force[] = {N[0] * nx + N[2] * ny, N[2] * nx + N[1] * ny, 0,
                            -M[2] * nx - M[1] * ny, M[0] * nx + M[2] * ny};
    for (int d = 0; d < 5; ++d) {
      edge[5 * i + d] += force[d] / 6;
      edge[5 * j + d] += force[d] / 6;
      edge[5 * (3 + i) + d] += (2. / 3) * force[d];
    }
  }
  return edge;
}

void patch(const char *name, const FlatTri6 &element, const Section &section,
           const Triple &strain, const Triple &curvature) {
  const auto u = displacement(strain, curvature);
  const auto [N, M] = reference_resultants(section, strain, curvature);
  const double expected[] = {strain[0], strain[1], strain[2], curvature[0], curvature[1], curvature[2], 0, 0};
  const double resultants[] = {N[0], N[1], N[2], M[0], M[1], M[2], 0, 0};
  const auto D = section_stiffness(section);
  double kinematic_error = 0, resultant_error = 0;
  for (const auto &uv : {UV{.2, .3}, UV{.05, .9}, UV{.75, .1}, UV{1, 0}}) {
    mfem::Vector generalized(8), resultant(8);
    element.strain_operator(uv[0], uv[1]).Mult(u, generalized);
    D.Mult(generalized, resultant);
    for (int i = 0; i < 8; ++i) {
      kinematic_error = std::max(kinematic_error, std::abs(generalized[i] - expected[i]));
      resultant_error = std::max(resultant_error, std::abs(resultant[i] - resultants[i]));
    }
  }
  mfem::Vector inner(FlatTri6::dofs);
  element.stiffness(section).Mult(u, inner);
  const auto boundary = edge_load(N, M);
  double force_error = 0, moment_error = 0, reference_energy = 0;
  for (int i = 0; i < FlatTri6::dofs; ++i) {
    auto &error = i % 5 < 3 ? force_error : moment_error;
    error = std::max(error, std::abs(inner[i] - boundary[i]));
  }
  for (int i = 0; i < 3; ++i)
    reference_energy += N[i] * strain[i] + M[i] * curvature[i];
  const double energy_error = std::abs(.5 * (u * inner) - .5 * area * reference_energy);
  std::cout << name << " kinematics " << kinematic_error << ", resultants " << resultant_error
            << ", edge force " << force_error << " N, edge moment " << moment_error
            << " N mm, energy " << energy_error << " N mm\n";
  require(kinematic_error <= 1e-13 && resultant_error <= 1e-11 && force_error <= 1e-11 &&
          moment_error <= 1e-11 && energy_error <= 1e-12, "shell polynomial or equilibrium patch failed");

  if (curvature == Triple{}) {
    mfem::Vector membrane(FlatTri6::membrane_dofs), force(FlatTri6::membrane_dofs);
    for (int i = 0; i < membrane.Size(); ++i)
      membrane[i] = u[5 * (i / 2) + i % 2];
    element.membrane_stiffness(section).Mult(membrane, force);
    for (int i = 0; i < membrane.Size(); ++i)
      require(std::abs(force[i] - boundary[5 * (i / 2) + i % 2]) <= 1e-11,
              "translation-only membrane patch failed");
  }
}

void check_rigid(const FlatTri6 &element) {
  mfem::Vector u(FlatTri6::dofs), force(FlatTri6::dofs);
  for (int i = 0; i < FlatTri6::nodes; ++i) {
    const auto [x, y] = points[i];
    u[5 * i] = .002 - .003 * y;
    u[5 * i + 1] = -.007 + .003 * x;
    u[5 * i + 2] = .01 + .005 * y + .004 * x;
    u[5 * i + 3] = .005;
    u[5 * i + 4] = -.004;
  }
  element.stiffness({2100, .27, .8, .35}).Mult(u, force);
  require(force.Normlinf() <= 1e-11, "shell resists infinitesimal rigid motion");
}

template <typename Operation>
void rejects(Operation operation) {
  try {
    operation();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("invalid shell geometry or section was accepted");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  const auto element = make_shell();
  constexpr Triple membrane{.002, -.001, .003}, bending{.0014, -.0008, .0012};
  patch("Membrane with offset", element, {2100, .27, .8, .35}, membrane, {});
  patch("Centered bending", element, {2100, .27, .8, 0}, {}, bending);
  patch("Eccentric bending", element, {2100, .27, .8, .35}, {}, bending);
  patch("Combined negative offset", element, {2100, .27, 1.3, -.22}, membrane, bending);
  check_rigid(element);
  rejects([] { section_stiffness({2100, .27, 0, 0}); });
  rejects([] { FlatTri6 bad({{{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}}); });
  std::cout << "PASS membrane and bending patches with shell thickness and offsets\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
