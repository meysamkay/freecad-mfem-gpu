// SPDX-License-Identifier: MIT
#include "mooney_rivlin.hpp"

#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <limits>

namespace {
using mooney_rivlin::Material;
using Stretches = std::array<double, 3>;
constexpr double c10 = 0.72, c01 = 0.31, bulk = 45; // MPa.

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

mfem::DenseMatrix matrix(const std::array<double, 9> &rows) {
  mfem::DenseMatrix result(3);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      result(i, j) = rows[3 * i + j];
  return result;
}

mfem::DenseMatrix diagonal(const Stretches &lambda) {
  return matrix({lambda[0], 0, 0, 0, lambda[1], 0, 0, 0, lambda[2]});
}

struct PrincipalResponse {
  Stretches nominal;
  double energy;
};

// Differentiate the isochoric principal-stretch polynomial. The second
// invariant here is a sum of pairwise products of squared stretches.
PrincipalResponse principal(const Stretches &lambda) {
  const double J = lambda[0] * lambda[1] * lambda[2];
  const double normalization = std::pow(J, -2.0 / 3);
  Stretches x{};
  for (int i = 0; i < 3; ++i)
    x[i] = normalization * lambda[i] * lambda[i];
  const double I1 = x[0] + x[1] + x[2], I2 = x[0] * x[1] + x[1] * x[2] + x[2] * x[0];
  Stretches P{};
  for (int i = 0; i < 3; ++i) {
    const double distortion = c10 * (x[i] - I1 / 3) + c01 * (x[i] * (I1 - x[i]) - 2 * I2 / 3);
    P[i] = (2 * distortion + bulk * J * (J - 1)) / lambda[i];
  }
  return {P, c10 * (I1 - 3) + c01 * (I2 - 3) + bulk * (J - 1) * (J - 1) / 2};
}

Stretches traction_free(double axial, bool biaxial) {
  const auto stretches = [=](double free) { return Stretches{axial, biaxial ? axial : free, free}; };
  double low = .45, high = 1.9;
  require(principal(stretches(low)).nominal[2] < 0 && principal(stretches(high)).nominal[2] > 0,
          "reference transverse stress is not bracketed");
  for (int iteration = 0; iteration < 60; ++iteration) {
    const double mid = (low + high) / 2;
    if (principal(stretches(mid)).nominal[2] > 0)
      high = mid;
    else
      low = mid;
  }
  return stretches((low + high) / 2);
}

struct Errors {
  double component = 0, energy = 0, tangent = 0, energy_slope = 0;
};

void check_tangent(const Material &material, const mfem::DenseMatrix &F, Errors &error) {
  // Normal and off-diagonal directions probe both load curves and their
  // response to shear perturbations at the repeated principal stretches.
  const auto direction = matrix({.23, -.17, .31, .37, -.22, .15, -.14, .27, .11});
  constexpr double step = 1e-6;
  mfem::DenseMatrix a(F), b(F);
  a.Add(step, direction);
  b.Add(-step, direction);
  const auto plus = material.evaluate(a), minus = material.evaluate(b);
  const auto action = material.first_piola_tangent_action(F, direction);
  auto difference = plus.first_piola_MPa;
  difference -= minus.first_piola_MPa;
  difference *= .5 / step;
  difference -= action;
  error.tangent = std::max(error.tangent, difference.FNorm() / std::max(1., action.FNorm()));

  const auto nominal = material.evaluate(F).first_piola_MPa;
  double conjugate = 0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      conjugate += nominal(i, j) * direction(i, j);
  const auto dW = (plus.energy_density_MPa - minus.energy_density_MPa) / (2 * step);
  error.energy_slope = std::max(error.energy_slope, std::abs(dW - conjugate));
}

void check_homogeneous(const Material &material, bool biaxial) {
  Errors error;
  for (double stretch : {.8, 1., 1.15, 1.4}) {
    const auto lambda = traction_free(stretch, biaxial);
    const auto reference = principal(lambda);
    const auto F = diagonal(lambda);
    const auto result = material.evaluate(F);
    auto difference = result.first_piola_MPa;
    difference -= diagonal(reference.nominal);
    error.component = std::max({error.component, difference.FNorm(),
                                std::abs(result.first_piola_MPa(2, 2)),
                                biaxial ? 0. : std::abs(result.first_piola_MPa(1, 1))});
    error.energy = std::max(error.energy, std::abs(result.energy_density_MPa - reference.energy));
    check_tangent(material, F, error);
  }
  std::cout << (biaxial ? "Equibiaxial" : "Uniaxial") << " maximum stress error " << error.component
            << " MPa, energy error " << error.energy << " MPa, tangent relative error " << error.tangent
            << ", stress/energy directional error " << error.energy_slope << " MPa\n";
  require(error.component <= 1e-11 && error.energy <= 1e-11 && error.tangent <= 2e-8 &&
          error.energy_slope <= 1e-8, "homogeneous Mooney-Rivlin reference or derivative disagrees");
}

void check_rotation(const Material &material) {
  const auto F = matrix({1.12, .08, .03, -.04, .93, .07, .04, -.02, 1.06});
  const auto R = matrix({.6, -.8, 0, .8, .6, 0, 0, 0, 1});
  mfem::DenseMatrix rotated(3), expected(3);
  mfem::Mult(R, F, rotated);
  const auto before = material.evaluate(F), after = material.evaluate(rotated);
  mfem::Mult(R, before.first_piola_MPa, expected);
  expected -= after.first_piola_MPa;
  Errors errors;
  check_tangent(material, rotated, errors);
  require(expected.FNorm() <= 1e-11 && std::abs(before.energy_density_MPa - after.energy_density_MPa) <= 1e-11 &&
          errors.tangent <= 2e-8 && errors.energy_slope <= 1e-8, "general deformation or objectivity check failed");
}

template <typename Evaluate>
void rejects(Evaluate evaluate) {
  try {
    evaluate();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("invalid Mooney-Rivlin input was accepted");
}
} // namespace

int main() try {
  std::cout << std::setprecision(10);
  const Material material(c10, c01, bulk);
  check_homogeneous(material, false);
  check_homogeneous(material, true);
  check_rotation(material);
  rejects([] { Material invalid(0, 0, bulk); });
  rejects([] { Material invalid(c10, c01, 0); });
  rejects([&] { material.evaluate(diagonal({-1, 1, 1})); });
  rejects([&] { material.evaluate(diagonal({1, 1, std::numeric_limits<double>::quiet_NaN()})); });
  rejects([&] { material.first_piola_tangent_action(diagonal({1, 1, 1}), mfem::DenseMatrix(2)); });
  std::cout << "PASS Mooney-Rivlin uniaxial and equibiaxial stress, energy and consistent tangent\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
