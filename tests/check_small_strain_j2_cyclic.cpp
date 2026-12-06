// SPDX-License-Identifier: MIT
#include "small_strain_j2.hpp"

#include <iomanip>
#include <iostream>

namespace {
using namespace small_strain_j2;
constexpr double E = 210000, nu = 0.3, yield = 250, H = 1800, C = 14000;
constexpr double stress_tolerance = 1e-9, strain_tolerance = 1e-13;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

double reverse_tangent_error(const Material &material, const SymmetricTensor &strain, const State &committed) {
  constexpr SymmetricTensor direction{0.3, -0.13, 0.21, -0.29, 0.19, 0.11};
  constexpr double step = 1e-7;
  auto plus = strain, minus = strain;
  for (int i = 0; i < 6; ++i) {
    plus[i] += step * direction[i];
    minus[i] -= step * direction[i];
  }
  const auto a = material.evaluate(plus, committed);
  const auto b = material.evaluate(minus, committed);
  require(a.state.plastic_strain[0] < committed.plastic_strain[0] &&
              b.state.plastic_strain[0] < committed.plastic_strain[0],
          "tangent difference crossed reverse yield");
  const auto tangent = material.tangent_action(strain, committed, direction);
  double error = 0, norm = 0;
  for (int i = 0; i < 6; ++i) {
    const double weight = i < 3 ? 1 : 2;
    const double difference = (a.stress_MPa[i] - b.stress_MPa[i]) / (2 * step) - tangent[i];
    error += weight * difference * difference;
    norm += weight * tangent[i] * tangent[i];
  }
  return std::sqrt(error / norm);
}

struct Result {
  double peak_stress = 0, reverse_yield = 0;
};

Result check_cycle(double isotropic, double kinematic) {
  const Material material(E, nu, yield, isotropic, kinematic);
  constexpr double peak = 0.008, bracket = 0.00005;
  constexpr std::size_t peak_step = 4, before_reverse = 6, at_reverse = 7, after_reverse = 8, compression = 10;
  const double peak_plastic = (E * peak - yield) / (E + isotropic + kinematic);
  const double reverse_stress = kinematic * peak_plastic - (yield + isotropic * peak_plastic);
  const double reverse_strain = peak_plastic + reverse_stress / E;
  const std::array<double, 15> path{0, 0.0006, 0.002, 0.005, peak, peak_plastic,
      reverse_strain + bracket, reverse_strain, reverse_strain - bracket, 0.004, -0.006,
      -0.003, 0, 0.004, peak};
  State accepted;
  Result result;
  double plastic = 0, alpha = 0, stress_error = 0, state_error = 0, tangent_error = 0;
  std::cout << "Cyclic reference H " << isotropic << " MPa, C " << kinematic << " MPa\n"
            << "axial_strain stress_MPa reference_MPa signed_plastic_strain accumulated_plastic_strain\n";
  for (std::size_t step = 0; step < path.size(); ++step) {
    const double axial = path[step];
    // Scalar uniaxial stress law. The axial yield interval is centered at
    // C * signed plastic strain and has half-width yield + H * accumulated strain.
    const double effective_trial = E * (axial - plastic) - kinematic * plastic;
    const double increment = std::max(0.0, std::abs(effective_trial) - (yield + isotropic * alpha)) /
                             (E + isotropic + kinematic);
    plastic += std::copysign(increment, effective_trial);
    alpha += increment;
    const double stress = E * (axial - plastic);
    const double lateral = -nu * stress / E - plastic / 2;
    const SymmetricTensor strain{axial, lateral, lateral, 0, 0, 0};
    const auto trial = material.evaluate(strain, accepted);
    const auto &p = trial.state.plastic_strain;
    stress_error = std::max({stress_error, std::abs(trial.stress_MPa[0] - stress),
                             std::abs(trial.stress_MPa[1]), std::abs(trial.stress_MPa[2])});
    state_error = std::max({state_error, std::abs(p[0] - plastic), std::abs(p[1] + plastic / 2),
                            std::abs(p[2] + plastic / 2), std::abs(trial.state.equivalent_plastic_strain - alpha)});
    require(trial.state.equivalent_plastic_strain >= accepted.equivalent_plastic_strain,
            "cyclic accumulated strain decreased");
    if (step == peak_step)
      result.peak_stress = trial.stress_MPa[0];
    if (step == before_reverse)
      require(p == accepted.plastic_strain, "plastic state changed before reverse yield");
    if (step == at_reverse)
      result.reverse_yield = trial.stress_MPa[0];
    if (step == after_reverse) {
      require(p[0] < accepted.plastic_strain[0] - strain_tolerance, "reverse plastic flow did not start");
      tangent_error = reverse_tangent_error(material, strain, accepted);
    }
    if (step == compression)
      require(p[0] < 0, "compressive plastic strain did not change sign");
    accepted = trial.state;
    std::cout << axial << ' ' << trial.stress_MPa[0] << ' ' << stress << ' ' << p[0] << ' '
              << accepted.equivalent_plastic_strain << '\n';
  }
  require(accepted.plastic_strain[0] > 0, "tensile reloading did not recover positive plastic strain");
  require(stress_error <= stress_tolerance && state_error <= strain_tolerance && tangent_error <= 1e-8 &&
              std::abs(result.reverse_yield - reverse_stress) <= stress_tolerance,
          "cyclic response disagrees with the scalar reference");
  std::cout << "Reverse yield " << result.reverse_yield << " MPa, maximum stress error " << stress_error
            << " MPa, state error " << state_error << ", reverse tangent relative error " << tangent_error << '\n';
  return result;
}
} // namespace

int main() try {
  std::cout << std::setprecision(14);
  const auto combined = check_cycle(H, C);
  const auto isotropic = check_cycle(H + C, 0);
  const double shift = combined.reverse_yield - isotropic.reverse_yield;
  require(std::abs(combined.peak_stress - isotropic.peak_stress) <= stress_tolerance &&
              std::abs(shift - 2 * C * (E * 0.008 - yield) / (E + H + C)) <= stress_tolerance,
          "Bauschinger shift disagrees with the matched monotone reference");
  std::cout << "Bauschinger shift " << shift << " MPa\n"
            << "PASS small-strain J2 kinematic hardening and cyclic reversal\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
