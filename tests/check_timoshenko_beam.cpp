// SPDX-License-Identifier: MIT
#include "line_elements.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>

namespace {
using namespace line_elements;
constexpr double E = 210000, G = 80000;
constexpr Section section{60, 180, 500, 120};
constexpr ShearAreas shear{40, 30};
constexpr Vector section_y{0, 1, 0};

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

double relative(double value, double reference) { return std::abs(value - reference) / std::abs(reference); }

struct Result {
  double displacement_mm, rotation_rad, force_error, moment_error;
};

Result cantilever(double length, int elements, int plane, double load_N, bool shear_flexible) {
  const int size = 6 * (elements + 1);
  mfem::DenseMatrix stiffness(size);
  stiffness = 0.;
  for (int i = 0; i < elements; ++i) {
    const Vector start{length * i / elements, 0, 0}, end{length * (i + 1) / elements, 0, 0};
    const auto element = shear_flexible ? timoshenko_beam_stiffness(start, end, section_y, E, G, section, shear)
                                        : beam_stiffness(start, end, section_y, E, G, section);
    for (int a = 0; a < 12; ++a)
      for (int b = 0; b < 12; ++b)
        stiffness(6 * i + a, 6 * i + b) += element(a, b);
  }

  mfem::DenseMatrix free_matrix(size - 6);
  for (int i = 6; i < size; ++i)
    for (int j = 6; j < size; ++j)
      free_matrix(i - 6, j - 6) = stiffness(i, j);
  mfem::Vector load(size - 6), free(size - 6), displacement(size), internal(size);
  load = 0.;
  displacement = 0.;
  const int tip = size - 6;
  load[tip + plane - 6] = load_N;
  mfem::DenseMatrixInverse(free_matrix, true).Mult(load, free);
  for (int i = 6; i < size; ++i)
    displacement[i] = free[i - 6];
  stiffness.Mult(displacement, internal);

  const int rotation = 6 - plane; // y deflection uses rz, z deflection uses ry.
  const double direction = plane == 1 ? 1 : -1;
  double force_error = 0, moment_error = 0;
  for (int i = 0; i < size; ++i) {
    const int component = i % 6;
    if (component < 3) {
      const double expected = i == plane ? -load_N : (i == tip + plane ? load_N : 0);
      force_error = std::max(force_error, std::abs(internal[i] - expected) / load_N);
    } else {
      const double expected = i == rotation ? -direction * load_N * length : 0;
      moment_error = std::max(moment_error, std::abs(internal[i] - expected) / (load_N * length));
    }
  }
  return {displacement[tip + plane], displacement[tip + rotation], force_error, moment_error};
}

void check_plane(int plane) {
  const double EI = E * (plane == 1 ? section.Iz_mm4 : section.Iy_mm4);
  const double GA = G * (plane == 1 ? shear.y_mm2 : shear.z_mm2);
  const double direction = plane == 1 ? 1 : -1;
  const double lengths[] = {20, 200, 2000};
  for (const double L : lengths) {
    const double load = .03 * EI / (L * L * L); // Keep bending displacement at 0.01 mm.
    const double bending = load * L * L * L / (3 * EI), shear_deflection = load * L / GA;
    const double expected = bending + shear_deflection;
    const double rotation = direction * load * L * L / (2 * EI);
    const auto baseline = cantilever(L, 1, plane, load, true);
    double displacement_error = 0, rotation_error = 0, mesh_error = 0, balance_error = 0;
    for (int elements : {1, 4, 8}) {
      const auto result = elements == 1 ? baseline : cantilever(L, elements, plane, load, true);
      displacement_error = std::max(displacement_error, relative(result.displacement_mm, expected));
      rotation_error = std::max(rotation_error, relative(result.rotation_rad, rotation));
      mesh_error = std::max(mesh_error, relative(result.displacement_mm, baseline.displacement_mm));
      balance_error = std::max({balance_error, result.force_error, result.moment_error});
    }
    require(displacement_error <= 1e-9 && rotation_error <= 1e-9 && mesh_error <= 1e-9 &&
            balance_error <= 1e-9, "cantilever response or mesh sensitivity disagrees with Timoshenko theory");
    std::cout << (plane == 1 ? "Local-y" : "Local-z") << " L=" << L << " mm, shear/bending "
              << shear_deflection / bending << ", max displacement rel. error " << displacement_error
              << ", rotation rel. error " << rotation_error << ", mesh difference " << mesh_error
              << ", normalized equilibrium error " << balance_error << '\n';

    require(relative(cantilever(L, 1, plane, load, false).displacement_mm, bending) <= 1e-10,
            "Euler-Bernoulli reference changed");
    if (L == lengths[0])
      require(baseline.displacement_mm / bending >= 1.1, "thick beam did not exhibit shear deformation");
    if (L == lengths[2])
      require(relative(baseline.displacement_mm, bending) <= 3e-5, "slender beam did not approach Euler-Bernoulli");
  }
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  check_plane(1);
  check_plane(2);
  bool rejected = false;
  try {
    timoshenko_beam_stiffness({0, 0, 0}, {20, 0, 0}, section_y, E, G, section, {40, 0});
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  require(rejected, "nonpositive shear area was accepted");
  std::cout << "PASS Timoshenko thick and slender cantilevers and shear-locking checks\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
