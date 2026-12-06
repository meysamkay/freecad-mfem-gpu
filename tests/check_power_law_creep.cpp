// SPDX-License-Identifier: MIT
#include "power_law_creep.hpp"

#include <iomanip>
#include <iostream>

namespace {
using namespace power_law_creep;
constexpr double E = 300, nu = .3, G = E / (2 * (1 + nu));
constexpr double rate = .02, reference = 10, exponent = 2; // s^-1, MPa, dimensionless.

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

template <typename Residual>
double solve_load(double lower, double upper, Residual residual) {
  require(residual(lower) <= 0 && residual(upper) >= 0, "load equilibrium is not bracketed");
  for (int i = 0; i < 60; ++i) {
    const double mid = (lower + upper) / 2;
    if (residual(mid) > 0)
      upper = mid;
    else
      lower = mid;
  }
  return (lower + upper) / 2;
}

void check_uniaxial(const Material &material) {
  constexpr double load = 6; // MPa.
  const double elastic = load / E;
  const double axial_rate = rate * std::pow(load / reference, exponent);
  State state;
  double time = 0, error = 0, stress_error = 0;
  for (double dt : {0., .03, .22, .5, .16, .9}) {
    const auto evaluate = [&](double axial) {
      // Elastic Poisson strain plus the lateral contraction of isochoric creep.
      const double lateral = -nu * elastic - (axial - elastic) / 2;
      return material.evaluate({axial, lateral, lateral, 0, 0, 0}, state, dt);
    };
    const auto strain = solve_load(0, .2, [&](double axial) { return evaluate(axial).stress_MPa[0] - load; });
    const auto trial = evaluate(strain);
    time += dt;
    error = std::max({error, std::abs(strain - (elastic + axial_rate * time)),
                      std::abs(trial.state.creep_strain[0] - axial_rate * time),
                      std::abs(trial.state.creep_strain[1] + axial_rate * time / 2),
                      std::abs(trial.state.creep_strain[2] + axial_rate * time / 2)});
    stress_error = std::max({stress_error, std::abs(trial.stress_MPa[0] - load),
                             std::abs(trial.stress_MPa[1]), std::abs(trial.stress_MPa[2])});
    state = trial.state;
  }
  std::cout << "Constant uniaxial load maximum strain history error " << error
            << ", equilibrium stress error " << stress_error << " MPa\n";
  require(error <= 1e-12 && stress_error <= 1e-10, "uniaxial history disagrees with the Norton reference");
}

double check_refinement(const Material &material, int steps) {
  constexpr double T = 8, parallel_G = 60, duration = 2; // MPa, MPa, s.
  const double dt = duration / steps;
  const double tau0 = G * T / (G + parallel_G);
  // Constant total load T = tau + parallel_G*gamma. For n=2 the
  // creep-rod stress solves d(tau)/dt = -d*tau^2 as the spring picks up load.
  const double d = parallel_G * G / (G + parallel_G) * std::sqrt(3.) * rate * 3 / (reference * reference);
  State state;
  double error = 0, stress_error = 0;
  for (int i = 1; i <= steps; ++i) {
    const auto evaluate = [&](double gamma) {
      return material.evaluate({0, 0, 0, gamma / 2, 0, 0}, state, dt);
    };
    const auto gamma = solve_load(0, T / parallel_G, [&](double trial) {
      return evaluate(trial).stress_MPa[3] + parallel_G * trial - T;
    });
    const auto trial = evaluate(gamma);
    const double exact_tau = tau0 / (1 + d * tau0 * (dt * i));
    error = std::max(error, std::abs(gamma - (T - exact_tau) / parallel_G));
    stress_error = std::max(stress_error, std::abs(trial.stress_MPa[3] + parallel_G * gamma - T));
    state = trial.state;
  }
  std::cout << steps << " steps, dt " << dt << " s, maximum shear strain history error " << error
            << ", load residual " << stress_error << " MPa\n";
  require(stress_error <= 1e-10, "parallel-spring equilibrium failed");
  return error;
}

void check_state(const Material &material) {
  const State virgin;
  const auto hydrostatic = material.evaluate({.03, .03, .03, 0, 0, 0}, virgin, 20);
  require(hydrostatic.state.creep_strain == virgin.creep_strain, "hydrostatic stress produced creep");
  const SymmetricTensor load{.035, -.01, -.01, .015, 0, 0};
  const auto accepted = material.evaluate(load, virgin, .4).state;
  const auto snapshot = accepted;
  const auto rejected = material.evaluate({}, accepted, .7);
  const auto retry = material.evaluate(load, accepted, .2);
  const auto expected = material.evaluate(load, snapshot, .2);
  require(rejected.state.creep_strain != retry.state.creep_strain &&
              accepted.creep_strain == snapshot.creep_strain &&
              retry.state.creep_strain == expected.state.creep_strain && retry.stress_MPa == expected.stress_MPa,
          "discarded Norton trial changed accepted state");
  require(std::abs(accepted.creep_strain[0] + accepted.creep_strain[1] + accepted.creep_strain[2]) <= 1e-14,
          "Norton flow changed volume");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  const Material material(E, nu, rate, reference, exponent);
  check_uniaxial(material);
  double previous = check_refinement(material, 10);
  for (int steps : {20, 40, 80}) {
    const double error = check_refinement(material, steps);
    require(previous / error >= 1.85 && previous / error <= 2.15, "time refinement is not first order");
    previous = error;
  }
  require(previous <= 1e-4, "finest time step missed the strain tolerance");
  check_state(material);
  std::cout << "PASS Norton creep constant-load history, time refinement and trial state\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
