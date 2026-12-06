// SPDX-License-Identifier: MIT
#include "contact_friction_patch.hpp"

#include <algorithm>
#include <iostream>

namespace {
using namespace contact_search;
constexpr FrictionPatch patch{{2, 1000, 512, 0.5}, 0.02, {300, 80, 90}};
constexpr double tolerance = 1e-10;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

void near(double actual, double expected, const char *message) {
  require(std::abs(actual - expected) <= tolerance, message);
}

double check_tangent(FrictionDofs q, FrictionStatus expected) {
  const TangentialHistory committed{{0.001, -0.001}, 0.02};
  const auto response = [&](const FrictionDofs &x) {
    return evaluate_friction_point(patch.contact, committed, x[0], {x[1], x[2]});
  };
  const auto base = response(q);
  require(base.friction.status == expected, "wrong Coulomb branch for tangent check");
  double difference2 = 0, reference2 = 0;
  constexpr double h = 2e-6;
  for (int j = 0; j < 3; ++j) {
    auto plus = q, minus = q;
    plus[j] += h;
    minus[j] -= h;
    const auto rp = response(plus), rm = response(minus);
    require(rp.friction.status == expected && rm.friction.status == expected,
            "centered difference crossed a contact branch");
    for (int i = 0; i < 3; ++i) {
      const auto fd = (rp.residual_N[i] - rm.residual_N[i]) / (2 * h);
      const auto error = base.tangent_N_per_mm[i][j] - fd;
      difference2 += error * error;
      reference2 += fd * fd;
    }
  }
  if (expected == FrictionStatus::slide) {
    near(base.tangent_N_per_mm[1][0], -600, "wrong sliding normal-to-tangential coupling");
    near(base.tangent_N_per_mm[2][0], -800, "wrong second sliding coupling");
    near(base.tangent_N_per_mm[0][1], 0, "spurious tangential-to-normal coupling");
    near(base.tangent_N_per_mm[0][2], 0, "spurious second tangential-to-normal coupling");
  }
  const auto relative = std::sqrt(difference2 / std::max(1.0, reference2));
  require(relative <= 1e-7, "friction tangent disagrees with centered differences");
  return relative;
}

FrictionPatchSolution solve_step(const char *label, const FrictionPatchState &committed,
                                const FrictionDofs &expected_x, double expected_pressure,
                                const TangentialVector &expected_force, double dissipation,
                                FrictionStatus status) {
  // Independently prescribed load balances the analytic contact and support forces.
  const FrictionDofs load{patch.support_N_per_mm[0] * expected_x[0] - 2 * expected_pressure,
                          patch.support_N_per_mm[1] * expected_x[1] + expected_force[0],
                          patch.support_N_per_mm[2] * expected_x[2] + expected_force[1]};
  const auto original = committed;
  const auto step = solve_friction_patch(patch, committed, load);
  require(step.contact.friction.status == status, "wrong converged friction branch");
  for (int d = 0; d < 3; ++d) {
    near(step.state.displacement_mm[d], expected_x[d], "coupled solve displacement mismatch");
    near(patch.support_N_per_mm[d] * step.state.displacement_mm[d] + step.contact.residual_N[d],
         load[d], "coupled equilibrium residual");
  }
  near(step.contact.pressure_MPa, expected_pressure, "coupled solve pressure mismatch");
  require(step.contact.dissipation_N_mm >= 0, "negative friction dissipation");
  near(step.contact.dissipation_N_mm, dissipation, "incorrect dissipated work");
  require(committed.displacement_mm == original.displacement_mm &&
              committed.history.elastic_slip_mm == original.history.elastic_slip_mm &&
              committed.history.accumulated_slip_mm == original.history.accumulated_slip_mm,
          "solve mutated committed state");
  std::cout << label << ": " << step.iterations << " Newton updates, pressure " << step.contact.pressure_MPa
            << " MPa, dissipated work " << step.contact.dissipation_N_mm << " N mm\n";
  return step;
}
} // namespace

int main() try {
  const double open = check_tangent({0.005, 0.002, 0.003}, FrictionStatus::open);
  const double stick = check_tangent({-0.008, 0.001, 0.002}, FrictionStatus::stick);
  const double slide = check_tangent({-0.01, 0.011, 0.017}, FrictionStatus::slide);
  std::cout << "centered-difference errors open/stick/slide " << open << ' ' << stick << ' ' << slide << '\n';

  const auto closed = solve_step("close and stick", {}, {-0.028, 0.002, 0.001}, 8,
                                {2.048, 1.024}, 0, FrictionStatus::stick);
  constexpr double forward_slip = 0.020 - 5.0 / 512;
  const auto forward = solve_step("forward slide", closed.state, {-0.03, 0.012, 0.016}, 10,
                                 {6, 8}, 10 * forward_slip, FrictionStatus::slide);
  const FrictionDofs reversed{-0.027, 0.012 - 0.016 - 0.6 * 5 / 512,
                              0.016 - 0.012 - 0.8 * 5 / 512};
  constexpr double reverse_slip = 0.020 - 3.5 / 512;
  const auto reverse = solve_step("reverse slide", forward.state, reversed, 7,
                                 {-5.6, -4.2}, 7 * reverse_slip, FrictionStatus::slide);
  near(reverse.state.history.accumulated_slip_mm, forward_slip + reverse_slip, "incorrect sliding history");
  std::cout << "PASS nonsymmetric friction tangent and coupled dissipative solve\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
