// SPDX-License-Identifier: MIT
#include "generalized_maxwell.hpp"

#include <iomanip>
#include <iostream>
#include <limits>

namespace {
using namespace generalized_maxwell;
constexpr double bulk = 150, equilibrium = 12;
constexpr Branch fast{25, .2}, slow{8, 3.0};
constexpr double tolerance = 1e-12; // MPa.

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

double max_error(const SymmetricTensor &actual, const SymmetricTensor &expected) {
  double error = 0;
  for (std::size_t i = 0; i < actual.size(); ++i)
    error = std::max(error, std::abs(actual[i] - expected[i]));
  return error;
}

double relaxation(double time) {
  return equilibrium + fast.shear_modulus_MPa * std::exp(-time / fast.relaxation_time_s) +
         slow.shear_modulus_MPa * std::exp(-time / slow.relaxation_time_s);
}

void check_hold(const Material &material) {
  constexpr double axial = .012, engineering_shear = .018;
  const SymmetricTensor strain{axial, 0, 0, 0, engineering_shear / 2, 0};
  auto response = material.evaluate(strain, material.initial_state(), 0);
  double error = 0, time = 0;
  for (double dt : {0., .003, .071, .53, 1.2, 3.6, 20., 100.}) {
    response = material.evaluate(strain, response.state, dt);
    time += dt;
    const double G = relaxation(time);
    const double p = bulk * axial;
    const SymmetricTensor expected{p + (4. / 3) * G * axial, p - (2. / 3) * G * axial,
                                   p - (2. / 3) * G * axial, 0, G * engineering_shear, 0};
    error = std::max(error, max_error(response.stress_MPa, expected));
  }
  std::cout << "Step-and-hold maximum stress error " << error << " MPa, final shear "
            << response.stress_MPa[4] << " MPa\n";
  require(error <= tolerance, "Maxwell step response disagrees with analytical relaxation");
}

void check_ramp_and_retry(const Material &material) {
  const auto initial = material.initial_state();
  constexpr double duration = 1.25, shear = .024;
  const SymmetricTensor strain{0, 0, 0, shear / 2, 0, 0};
  const auto single = material.evaluate(strain, initial, duration);
  auto state = initial;
  Response subdivided;
  for (int i = 1; i <= 8; ++i) {
    SymmetricTensor part{};
    part[3] = strain[3] * i / 8;
    subdivided = material.evaluate(part, state, duration / 8);
    state = subdivided.state;
  }
  double branch_stress = 0;
  for (const auto branch : {fast, slow})
    branch_stress += (shear / duration) * branch.shear_modulus_MPa * branch.relaxation_time_s *
                     (1 - std::exp(-duration / branch.relaxation_time_s));
  const double expected = equilibrium * shear + branch_stress;
  const double ramp_error = std::abs(single.stress_MPa[3] - expected);
  const double subdivision_error = max_error(single.stress_MPa, subdivided.stress_MPa);
  const auto saved = state;
  const auto discarded = material.evaluate({}, state, .17);
  const auto retry = material.evaluate(strain, state, .4);
  const auto reference = material.evaluate(strain, saved, .4);
  require(discarded.stress_MPa != retry.stress_MPa && state.strain == saved.strain &&
          state.overstress_MPa == saved.overstress_MPa && retry.stress_MPa == reference.stress_MPa &&
          retry.state.overstress_MPa == reference.state.overstress_MPa,
          "discarded Maxwell trial changed the accepted history");
  std::cout << "Linear ramp analytical error " << ramp_error << " MPa, subdivision error "
            << subdivision_error << " MPa, discarded trial preserved accepted state\n";
  require(ramp_error <= tolerance && subdivision_error <= tolerance, "Maxwell ramp integration disagrees");
}

template <typename Evaluate>
void rejects(Evaluate evaluate) {
  try {
    evaluate();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("invalid Maxwell input was accepted");
}

void check_limits(const Material &material) {
  const auto initial = material.initial_state();
  const SymmetricTensor strain{0, 0, 0, .01, 0, 0};
  const auto tiny = material.evaluate(strain, initial, 1e-310);
  require(max_error(tiny.stress_MPa, material.evaluate(strain, initial, 0).stress_MPa) <= tolerance,
          "tiny Maxwell step lost the instantaneous limit");
  const auto long_step = material.evaluate(strain, initial, std::numeric_limits<double>::max());
  require(std::abs(long_step.stress_MPa[3] - .02 * equilibrium) <= tolerance,
          "long Maxwell step lost the equilibrium limit");
  rejects([&] { material.evaluate(strain, initial, -.1); });
  rejects([&] { material.evaluate(strain, {}, .1); });
  rejects([] { Material invalid(bulk, equilibrium, {{5, 0}}); });
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  const Material material(bulk, equilibrium, {fast, slow});
  check_hold(material);
  check_ramp_and_retry(material);
  check_limits(material);
  std::cout << "PASS generalized Maxwell analytical relaxation and ramp\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
