// SPDX-License-Identifier: MIT
#include "cohesive_traction.hpp"

#include <iomanip>
#include <iostream>
#include <limits>

namespace {
using cohesive::ModeI;
using cohesive::State;

constexpr double stiffness = 1000., strength = 12., fracture_energy = 2.4;
constexpr double onset = 0.012, failure = 0.4, damaged_opening = 0.18;
constexpr double area = 3.7; // mm²
constexpr double tolerance = 1e-12;

void require(bool success, const char *message) {
  if (!success)
    throw std::runtime_error(message);
}

template <typename Check> void must_reject(Check check) {
  try {
    check();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("Invalid cohesive data were accepted");
}
} // namespace

int main() try {
  const ModeI law(stiffness, strength, fracture_energy);
  const State virgin{};
  State committed;
  double work = 0., last_opening = 0., last_traction = 0., last_energy = 0., last_damage = 0.,
         max_balance = 0.;
  const auto accept = [&](double opening) {
    const auto next = law.evaluate(opening, committed);
    work += 0.5 * (last_traction + next.traction_MPa) * (opening - last_opening);
    require(next.trial.max_opening_mm >= committed.max_opening_mm &&
                next.dissipated_energy_N_per_mm >= last_energy && next.damage >= last_damage &&
                next.damage <= 1.,
            "Accepted cohesive history or damage lost irreversibility");
    max_balance = std::max(max_balance, std::abs(work - next.stored_energy_N_per_mm -
                                                 next.dissipated_energy_N_per_mm));
    committed = next.trial;
    last_traction = next.traction_MPa;
    last_opening = opening;
    last_energy = next.dissipated_energy_N_per_mm;
    last_damage = next.damage;
    return next;
  };

  const auto peak = accept(onset);
  require(std::abs(peak.traction_MPa - strength) < tolerance &&
              peak.dissipated_energy_N_per_mm == 0.,
          "Cohesive peak or virgin energy is incorrect");
  const auto damaged = accept(damaged_opening);
  // Independent closed-form trapezoidal work less the recoverable triangle.
  const double traction = strength * (0.4 - 0.18) / (0.4 - 0.012);
  const double envelope_work =
      0.5 * (strength * onset + (strength + traction) * (damaged_opening - onset));
  const double recovery = 0.5 * traction * damaged_opening;
  const double secant = traction / damaged_opening;
  require(std::abs(damaged.traction_MPa - traction) < tolerance &&
              std::abs(damaged.stored_energy_N_per_mm - recovery) < tolerance &&
              std::abs(damaged.dissipated_energy_N_per_mm - (envelope_work - recovery)) < tolerance,
          "Partially separated traction or energy is incorrect");

  const auto rejected = law.evaluate(0.5, committed);
  require(rejected.damage == 1. && committed.max_opening_mm == damaged_opening,
          "A rejected opening changed accepted history");
  const auto unloaded = accept(0.07);
  require(std::abs(unloaded.traction_MPa - 0.07 * secant) < tolerance &&
              std::abs(unloaded.tangent_MPa_per_mm - secant) < tolerance &&
              unloaded.damage == damaged.damage &&
              unloaded.dissipated_energy_N_per_mm == damaged.dissipated_energy_N_per_mm,
          "Unloading failed to preserve the degraded secant and dissipation");
  accept(0.);
  const double unloaded_work = work;
  const auto closed = accept(-0.03);
  require(closed.traction_MPa == 0. && closed.tangent_MPa_per_mm == 0. &&
              closed.trial.max_opening_mm == damaged_opening &&
              std::abs(unloaded_work - (envelope_work - recovery)) < tolerance,
          "Closure generated tensile traction or erased damage");
  accept(0.);
  const auto reloaded = accept(damaged_opening);
  const double loop_error = std::abs(work - envelope_work);
  require(reloaded.traction_MPa == damaged.traction_MPa &&
              reloaded.dissipated_energy_N_per_mm == damaged.dissipated_energy_N_per_mm &&
              loop_error < tolerance,
          "Reloading did not retrace the unloading branch");

  accept(0.31);
  const auto failed = accept(failure);
  const double separation_error = std::abs(work - fracture_energy);
  require(failed.damage == 1. && failed.traction_MPa == 0. &&
              failed.dissipated_energy_N_per_mm == fracture_energy &&
              separation_error < tolerance && max_balance < tolerance,
          "Complete separation does not match the prescribed fracture energy");
  accept(0.);
  const auto opened_again = accept(0.07);
  require(opened_again.traction_MPa == 0. && opened_again.damage == 1. &&
              opened_again.dissipated_energy_N_per_mm == fracture_energy,
          "Fully separated faces regained cohesion");

  constexpr double perturbation = 1e-7;
  double tangent_error = 0.;
  const auto check_tangent = [&](double opening, State state) {
    const auto center = law.evaluate(opening, state);
    const double fd = (law.evaluate(opening + perturbation, state).traction_MPa -
                       law.evaluate(opening - perturbation, state).traction_MPa) /
                      (2. * perturbation);
    tangent_error = std::max(tangent_error, std::abs(center.tangent_MPa_per_mm - fd));
  };
  check_tangent(0.006, virgin);
  check_tangent(0.21, damaged.trial);
  check_tangent(0.07, damaged.trial);
  check_tangent(-0.03, damaged.trial);
  check_tangent(0.07, failed.trial);
  require(tangent_error < 1e-7, "Cohesive tangent did not match directional differences");

  must_reject([] { ModeI(stiffness, strength, 0.05); });
  must_reject([&] { law.evaluate(0.1, {-0.01}); });
  must_reject([&] { law.evaluate(std::numeric_limits<double>::infinity(), virgin); });
  std::cout << std::setprecision(9) << "Separation work " << work << " N/mm (" << area * work
            << " N mm over " << area << " mm²), error " << separation_error << " N/mm\n"
            << "Unload/reload loop error " << loop_error << " N/mm, max work balance error "
            << max_balance << " N/mm, max tangent error " << tangent_error << " MPa/mm\n"
            << "PASS cohesive separation energy, unloading and irreversible trial history\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
