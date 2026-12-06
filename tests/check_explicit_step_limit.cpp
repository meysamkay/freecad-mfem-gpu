// SPDX-License-Identifier: MIT
#include "central_difference.hpp"
#include "explicit_step_limit.hpp"

#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using transient::LumpedCentralDifference;
using transient::LumpedStepEstimate;
constexpr double k = 20., safety = .9, target = .45;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

double true_limit(const mfem::Vector &mass) {
  return 2 / std::sqrt(k * (1 / mass[0] + 1 / mass[1]));
}

double peak(const mfem::SparseMatrix &K, const mfem::Vector &mass, double dt) {
  const LumpedCentralDifference step(mass, dt);
  mfem::Vector u({1., -mass[0] / mass[1]}), initial_velocity(2), force(2);
  initial_velocity = 0.;
  K.Mult(u, force);
  force.Neg();
  auto half = step.previous_half_velocity(force, initial_velocity);
  double max_displacement = 1.;
  for (int n = 0; n < 120; ++n) {
    K.Mult(u, force);
    force.Neg();
    step.advance(force, u, half);
    require(std::isfinite(u.HostRead()[0]), "Nonfinite displacement in the stability probe");
    max_displacement = std::max(max_displacement, std::abs(u.HostRead()[0]));
  }
  return max_displacement;
}

void check_limit_bracket(const mfem::SparseMatrix &K, const mfem::Vector &mass, const char *name) {
  const double exact = true_limit(mass);
  const double below = peak(K, mass, .99 * exact), above = peak(K, mass, 1.01 * exact);
  require(below <= 1.00000001 && above >= 1e6, "Central difference did not bracket the analytical stability limit");
  std::cout << name << " analytical limit " << exact << " s, peak below " << below
            << " mm, peak above " << above << " mm\n";
}

template <typename Operation>
void rejects(Operation operation, std::string_view diagnostic) {
  try {
    operation();
  } catch (const std::runtime_error &error) {
    require(std::string_view(error.what()).find(diagnostic) != std::string_view::npos, error.what());
    return;
  }
  throw std::runtime_error("Mass scaling accepted an insufficient budget");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  mfem::SparseMatrix K(2);
  K.Add(0, 0, k);
  K.Add(1, 1, k);
  K.Add(0, 1, -k);
  K.Add(1, 0, -k);
  K.Finalize();
  const LumpedStepEstimate plan(K);
  const mfem::Vector uniform({1., 1.}), original({1., 4.});
  require(std::abs(plan.estimate(uniform, safety).bound_s - true_limit(uniform)) <= 1e-14,
          "Uniform mass row estimate must be tight for the spring");
  const auto before = plan.estimate(original, safety);
  require(before.controlling_dof == 0 && before.bound_s <= true_limit(original) &&
          std::abs(before.bound_s - 2 / std::sqrt(2 * k)) <= 1e-14 && before.safe_step_s < target,
          "Original explicit bound is not conservative");

  const auto no_change = plan.scale_to(original, .25, safety, 0, 1);
  require(no_change.scaled_dofs == 0 && no_change.added_diagonal_mass == 0 &&
          no_change.mass[0] == 1. && no_change.mass[1] == 4., "Already-safe target changed the mass");
  rejects([&] { plan.scale_to(original, target, safety, .4, 2); }, "local mass factor");
  rejects([&] { plan.scale_to(original, target, safety, .2, 3); }, "total added mass");
  const auto scaled = plan.scale_to(original, target, safety, .31, 3);
  require(original[0] == 1. && original[1] == 4. && scaled.scaled_dofs == 1 &&
          std::abs(scaled.mass[0] - 2.5) <= 1e-14 && scaled.mass[1] == 4. &&
          std::abs(scaled.largest_factor - 2.5) <= 1e-14 &&
          std::abs(scaled.added_diagonal_mass - 1.5) <= 1e-14 && std::abs(scaled.added_fraction - .3) <= 1e-14 &&
          scaled.limit.safe_step_s >= target && scaled.limit.bound_s <= true_limit(scaled.mass),
          "Selective mass scaling did not meet the target and budget");
  check_limit_bracket(K, original, "Original");
  check_limit_bracket(K, scaled.mass, "Scaled");
  const double unstable = peak(K, original, target), stable = peak(K, scaled.mass, target);
  require(unstable >= 1e6 && stable <= 1.00000001, "Requested time step did not stabilize after scaling");
  std::cout << "Estimated limit before " << before.bound_s << " s, after " << scaled.limit.bound_s
            << " s, safety-adjusted step " << scaled.limit.safe_step_s << " s\n"
            << "Added mass " << scaled.added_diagonal_mass << " tonnes (" << scaled.added_fraction * 100
            << "%), scaled DOFs " << scaled.scaled_dofs << ", largest local factor " << scaled.largest_factor << '\n'
            << "Target-step peaks before " << unstable << " mm, after " << stable << " mm\n"
            << "PASS explicit limits and controlled lumped mass scaling\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
