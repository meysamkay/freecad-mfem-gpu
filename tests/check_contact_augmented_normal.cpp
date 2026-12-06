// SPDX-License-Identifier: MIT
#include "contact_augmented_normal.hpp"

#include <mfem.hpp>

#include <iomanip>
#include <iostream>

namespace {
using namespace contact_search;
using Positions = std::vector<Position>;
constexpr int nodes = 6;
constexpr double stiffness[nodes] = {125, 125, 125, 100, 100, 100};

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

AugmentedNormalTrial equilibrate(const AugmentedNormalContact &contact, const std::vector<double> &multipliers,
                                 const mfem::Vector &load, Positions &displacement) {
  for (int it = 0; it < 8; ++it) {
    const auto state = contact.evaluate(displacement, multipliers);
    mfem::Vector rhs(nodes);
    for (int i = 0; i < nodes; ++i)
      rhs[i] = load[i] - stiffness[i] * displacement[i][2] - state.residual_N[i][2];
    if (rhs.Norml2() < 1e-11)
      return state;
    mfem::DenseMatrix tangent(nodes);
    for (int j = 0; j < nodes; ++j) {
      Positions unit(nodes);
      unit[j][2] = 1;
      const auto action = contact.tangent(state, unit);
      for (int i = 0; i < nodes; ++i)
        tangent(i, j) = action[i][2] + (i == j ? stiffness[i] : 0);
    }
    mfem::DenseMatrixInverse inverse(tangent, true);
    mfem::Vector correction(nodes);
    inverse.Mult(rhs, correction);
    for (int i = 0; i < nodes; ++i)
      displacement[i][2] += correction[i];
  }
  throw std::runtime_error("fixed multiplier equilibrium did not converge");
}

double check_tangent(const AugmentedNormalContact &contact, const std::vector<double> &lambda,
                     const Positions &displacement) {
  const auto state = contact.evaluate(displacement, lambda);
  Positions direction(nodes), plus = displacement, minus = displacement;
  constexpr double h = 1e-6;
  for (int i = 0; i < nodes; ++i)
    for (int d = 0; d < 3; ++d) {
      direction[i][d] = std::sin(3 * i + d + 1.0);
      plus[i][d] += h * direction[i][d];
      minus[i][d] -= h * direction[i][d];
    }
  const auto action = contact.tangent(state, direction);
  const auto rp = contact.evaluate(plus, lambda), rm = contact.evaluate(minus, lambda);
  double error = 0;
  for (int i = 0; i < nodes; ++i)
    for (int d = 0; d < 3; ++d)
      error = std::max(error, std::abs(action[i][d] - (rp.residual_N[i][d] - rm.residual_N[i][d]) / (2 * h)));
  require(error <= 1e-7, "fixed multiplier tangent mismatch");
  return error;
}
} // namespace

int main() try {
  const Positions positions{{0, 0, 0}, {2, 0, 0}, {0, 2, 0},
                            {0.25, 0.25, 0.02}, {0.25, 0.75, 0.02}, {0.75, 0.25, 0.02}};
  const job_reader::ContactSurface slave{"slave", {{1, 0, {3, 4, 5}}}},
                                   master{"master", {{0, 0, {0, 1, 2}}}};
  const auto links = bind_interface(slave, master, positions, 0.05);
  require(links.size() == 3, "expected three normal contact rows");
  const AugmentedNormalContact contact(links, 400);
  constexpr double exact_force[] = {10, 12, 14};
  constexpr double barycentric[3][3] = {{0.75, 0.125, 0.125},
                                        {0.5, 0.125, 0.375},
                                        {0.5, 0.375, 0.125}};
  mfem::Vector load(nodes);
  for (int i = 0; i < 3; ++i) {
    load[i] = -0.05 * stiffness[i];
    load[i + 3] = -0.07 * stiffness[i + 3] - exact_force[i];
    for (int j = 0; j < 3; ++j)
      load[i] += barycentric[j][i] * exact_force[j];
  }
  std::vector<double> multiplier(links.size(), 0);
  Positions displacement(nodes);
  double penetration = HUGE_VAL, error = HUGE_VAL, tangent_error = 0;
  int outer = 0;
  std::cout << std::setprecision(9);
  for (; outer < 30; ++outer) {
    const auto state = equilibrate(contact, multiplier, load, displacement);
    if (outer == 0)
      tangent_error = check_tangent(contact, multiplier, displacement);
    double force_error2 = 0, balance = 0, slave_force = 0;
    for (int i = 0; i < 3; ++i) {
      const auto diff = state.projected_force_N[i] - exact_force[i];
      force_error2 += diff * diff;
      balance += state.residual_N[i][2] + state.residual_N[i + 3][2];
      slave_force -= state.residual_N[i + 3][2];
    }
    const double next_error = std::sqrt(force_error2);
    require(state.max_penetration_mm < penetration && next_error < error, "augmentation did not converge monotonically");
    require(std::abs(balance) < 1e-12, "unbalanced augmented contact force");
    penetration = state.max_penetration_mm;
    error = next_error;
    multiplier = state.projected_force_N;
    std::cout << "solve " << outer + 1 << " penetration " << penetration << " mm, force " << slave_force
              << " N, multiplier L2 error " << error << " N\n";
    if (penetration < 1e-9 && error < 1e-6)
      break;
  }
  require(outer > 0 && outer < 30 && penetration < 1e-9 && error < 1e-6, "augmentation did not reach tolerance");
  for (int i = 0; i < nodes; ++i)
    require(std::abs(displacement[i][2] - (i < 3 ? -0.05 : -0.07)) < 1e-8, "constrained equilibrium mismatch");
  for (int i = 3; i < nodes; ++i)
    displacement[i][2] += 0.15;
  const auto opened = contact.evaluate(displacement, multiplier);
  for (double force : opened.projected_force_N)
    require(force == 0, "opening retained a compressive multiplier");
  for (const auto &r : opened.residual_N)
    require(r == Position{}, "opening retained contact force");
  tangent_error = std::max(tangent_error, check_tangent(contact, multiplier, displacement));
  std::cout << "opening released all multipliers, max tangent error " << tangent_error << " N/mm\n"
            << "PASS augmented normal penetration and force convergence\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
