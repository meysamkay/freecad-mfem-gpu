// SPDX-License-Identifier: MIT
#include "contact_friction_linearization.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>

namespace {
using namespace contact_search;
constexpr double pressure = 8, coefficient = 0.5, tangential_stiffness = 512;
constexpr double limit = coefficient * pressure, yield_slip = limit / tangential_stiffness;
constexpr double max_motion = 0.0244140625;

// Integral on [0, 1] of max(max_motion * x^2 - threshold, 0).
double positive_slip_integral(double threshold) {
  const auto boundary = std::sqrt(threshold / max_motion);
  return max_motion * (1 - boundary * boundary * boundary) / 3 - threshold * (1 - boundary);
}

struct Measurement {
  double pressure_error = 0, normal_force = 0, forward_force = 0, reverse_force = 0;
  double penetration = 0, dissipation = 0;
};

Measurement measure(int strips) {
  Measurement measured;
  // Each midpoint represents a strip of a unit-square interface. The normal
  // gap holds 8 MPa as the penalty grows. The surface motion varies by strip.
  const FrictionPointParameters parameters{1.0 / strips, 250.0 * strips,
                                           tangential_stiffness, coefficient};
  const double gap = -pressure / parameters.normal_stiffness_MPa_per_mm;
  for (int strip = 0; strip < strips; ++strip) {
    const double x = (strip + 0.5) / strips, motion = max_motion * x * x;
    TangentialHistory committed;
    for (int direction : {1, -1}) {
      for (int step = 0; step < 4; ++step) {
        const auto trial = evaluate_friction_point(parameters, committed, gap,
                                                  {direction * motion / 4, 0});
        if (!(trial.dissipation_N_mm >= 0) || trial.residual_N[2] != 0)
          throw std::runtime_error("invalid Coulomb dissipation or transverse force");
        committed = trial.friction.history;
        measured.dissipation += trial.dissipation_N_mm;
        measured.pressure_error = std::max(measured.pressure_error,
                                           std::abs(trial.pressure_MPa - pressure));
        if (step == 3 && direction == 1) {
          measured.normal_force -= trial.residual_N[0];
          measured.forward_force -= trial.residual_N[1];
          measured.penetration = std::max(measured.penetration, -gap);
        }
        if (step == 3 && direction == -1)
          measured.reverse_force -= trial.residual_N[1];
      }
    }
  }
  return measured;
}
} // namespace

int main() try {
  const double forward_slip = positive_slip_integral(yield_slip);
  const double reverse_slip = positive_slip_integral(2 * yield_slip);
  const double forward_ref = -tangential_stiffness * (max_motion / 3 - forward_slip);
  const double reverse_ref = tangential_stiffness * (forward_slip - reverse_slip);
  const double dissipation_ref = limit * (forward_slip + reverse_slip);
  std::cout << std::setprecision(10)
            << "Sliding reference pressure=" << pressure << " MPa normal=" << pressure
            << " N forward=" << forward_ref << " N reverse=" << reverse_ref
            << " N dissipated=" << dissipation_ref << " N mm\n"
            << "strips pressure_abs_error_MPa normal_N forward_N reverse_N penetration_mm "
               "dissipation_N_mm tangential_max_abs_error_N dissipation_abs_error_N_mm\n";
  std::array<double, 2> coarse_errors{}, fine_errors{};
  for (int strips : {12, 24, 48, 96}) {
    const auto result = measure(strips);
    const double force_error = std::max(std::abs(result.forward_force - forward_ref),
                                        std::abs(result.reverse_force - reverse_ref));
    const double dissipation_error = std::abs(result.dissipation - dissipation_ref);
    std::cout << strips << ' ' << result.pressure_error << ' ' << result.normal_force << ' '
              << result.forward_force << ' ' << result.reverse_force << ' ' << result.penetration
              << ' ' << result.dissipation << ' ' << force_error << ' ' << dissipation_error << '\n';
    if (!(result.pressure_error <= 1e-12 && std::abs(result.normal_force - pressure) <= 1e-12 &&
          std::abs(result.penetration * strips - pressure / 250) <= 1e-12 &&
          result.forward_force < 0 && result.reverse_force > 0))
      throw std::runtime_error("wrong sliding pressure, normal force, penetration or reversal");
    if (strips == 12)
      coarse_errors = {force_error, dissipation_error};
    fine_errors = {force_error, dissipation_error};
  }
  if (!(fine_errors[0] < coarse_errors[0] && fine_errors[1] < coarse_errors[1] &&
        fine_errors[0] < 5e-4 && fine_errors[1] < 5e-6))
    throw std::runtime_error("sliding force or dissipation refinement failed");
  std::cout << "PASS CPU Coulomb sliding force, penetration and dissipation refinement\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
