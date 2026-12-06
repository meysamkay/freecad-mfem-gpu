// SPDX-License-Identifier: MIT
#include "contact_friction.hpp"

#include <iostream>

namespace {
using contact_search::CoulombUpdate;
using contact_search::FrictionStatus;
using contact_search::TangentialHistory;
using contact_search::TangentialVector;
using contact_search::update_coulomb;
constexpr double k = 512, mu = 0.5, pressure = 8, half_limit = 0.00390625;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

void near(double actual, double expected, const char *message) {
  require(std::abs(actual - expected) <= 1e-13, message);
}

void check(const CoulombUpdate &result, FrictionStatus status, const TangentialVector &traction,
           const TangentialVector &increment, double accumulated) {
  require(result.status == status, "unexpected Coulomb branch");
  for (int d = 0; d < 2; ++d) {
    near(result.slave_traction_MPa[d], traction[d], "incorrect slave traction");
    near(result.plastic_increment_mm[d], increment[d], "incorrect sliding increment");
    near(result.history.elastic_slip_mm[d], -traction[d] / k, "incorrect elastic slip");
  }
  near(result.history.accumulated_slip_mm, accumulated, "incorrect accumulated slip");
}

void reversal() {
  const auto stick = update_coulomb({}, {half_limit, 0}, pressure, mu, k);
  check(stick, FrictionStatus::stick, {-2, 0}, {}, 0);
  const auto threshold = update_coulomb(stick.history, {half_limit, 0}, pressure, mu, k);
  check(threshold, FrictionStatus::stick, {-4, 0}, {}, 0);
  const auto forward = update_coulomb(threshold.history, {half_limit, 0}, pressure, mu, k);
  check(forward, FrictionStatus::slide, {-4, 0}, {half_limit, 0}, half_limit);
  check(threshold, FrictionStatus::stick, {-4, 0}, {}, 0);

  const auto unload = update_coulomb(forward.history, {-half_limit, 0}, pressure, mu, k);
  check(unload, FrictionStatus::stick, {-2, 0}, {}, half_limit);
  const auto reverse = update_coulomb(unload.history, {-2 * half_limit, 0}, pressure, mu, k);
  check(reverse, FrictionStatus::stick, {2, 0}, {}, half_limit);
  const auto backward = update_coulomb(reverse.history, {-2 * half_limit, 0}, pressure, mu, k);
  check(backward, FrictionStatus::slide, {4, 0}, {-half_limit, 0}, 2 * half_limit);
  std::cout << "stick threshold " << 2 * half_limit << " mm, sliding traction -4 and +4 MPa, "
            << "accumulated slip " << backward.history.accumulated_slip_mm << " mm\n";

  const auto open = update_coulomb(backward.history, {0.1, 0.2}, 0, mu, k);
  check(open, FrictionStatus::open, {}, {}, 2 * half_limit);
  check(update_coulomb(open.history, {}, pressure, mu, k), FrictionStatus::stick, {}, {},
        2 * half_limit);
}

void radial_sliding() {
  constexpr double slip = 0.02 - 2 * half_limit;
  const auto radial = update_coulomb({}, {0.012, 0.016}, pressure, mu, k);
  check(radial, FrictionStatus::slide, {-2.4, -3.2}, {0.6 * slip, 0.8 * slip}, slip);
  const auto reduced = update_coulomb(radial.history, {}, pressure / 2, mu, k);
  check(reduced, FrictionStatus::slide, {-1.2, -1.6},
        {0.6 * half_limit, 0.8 * half_limit}, slip + half_limit);
  check(update_coulomb({}, {0.012, 0.016}, pressure, 0, k),
        FrictionStatus::slide, {}, {0.012, 0.016}, 0.02);
  std::cout << "two-component slide caps traction at 4 MPa, pressure reduction caps it at 2 MPa\n";
}
} // namespace

int main() try {
  reversal();
  radial_sliding();
  std::cout << "PASS Coulomb stick threshold, sliding and reversal\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
