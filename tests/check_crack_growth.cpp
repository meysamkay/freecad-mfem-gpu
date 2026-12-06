// SPDX-License-Identifier: MIT
#include "crack_growth.hpp"

#include <iomanip>
#include <iostream>
#include <limits>

namespace {
using fracture::CrackTip;
using fracture::Point2;

constexpr double toughness = 40., modulus = 70000. / (1. - 0.3 * 0.3);
constexpr double tolerance = 1e-12;
const double pi = std::acos(-1.);

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

double distance(const Point2 &a, const Point2 &b) { return std::hypot(a[0] - b[0], a[1] - b[1]); }

void check_straight_growth() {
  constexpr double half_length = 3., extension = 1.;
  const CrackTip initial_right{{half_length, 0.}, {1., 0.}};
  const CrackTip initial_left{{-half_length, 0.}, {-1., 0.}};
  const double critical_stress = toughness / std::sqrt(pi * half_length);
  const double critical_j = toughness * toughness / modulus;

  const auto arrested = fracture::advance_crack(
      initial_right, {fracture::mode_i_from_j(0.999 * critical_j, modulus), 0.}, toughness, 0.25);
  const auto at_threshold =
      fracture::advance_crack(initial_right, {toughness, 0.}, toughness, 0.25);
  require(!arrested.advanced && arrested.tip.position_mm == initial_right.position_mm &&
              arrested.tip.direction == initial_right.direction && at_threshold.advanced &&
              at_threshold.tip.position_mm == Point2{half_length + 0.25, 0.},
          "Mode-I crack did not arrest below toughness or advance at equality");

  double error = 0.;
  for (int increments : {4, 8, 16}) {
    const double increment = extension / increments;
    CrackTip left = initial_left, right = initial_right;
    // Both tips extend equally, keeping the center-crack infinite-plate
    // solution K_I = sigma sqrt(pi a) valid at each accepted geometry.
    const double stress = 1.001 * critical_stress;
    for (int step = 1; step <= increments; ++step) {
      const double current_a = 0.5 * (right.position_mm[0] - left.position_mm[0]);
      const double j = stress * stress * pi * current_a / modulus;
      const double ki = fracture::mode_i_from_j(j, modulus);
      require(std::abs(ki - stress * std::sqrt(pi * current_a)) < tolerance,
              "Mode-I K recovery from J disagrees with the infinite-plate solution");
      const auto next_right = fracture::advance_crack(right, {ki, 0.}, toughness, increment);
      const auto next_left = fracture::advance_crack(left, {ki, 0.}, toughness, increment);
      require(next_right.advanced && next_left.advanced && next_right.kink_rad == 0. &&
                  next_left.kink_rad == 0.,
              "A supercritical mode-I tip did not extend along the original crack");
      right = next_right.tip;
      left = next_left.tip;
      const double exact = half_length + step * increment;
      error = std::max({error, distance(right.position_mm, {exact, 0.}),
                        distance(left.position_mm, {-exact, 0.})});
    }
  }
  require(error < tolerance, "Straight crack path changed under increment refinement");
  std::cout << "Center crack: critical remote traction " << critical_stress << " MPa, J_c "
            << critical_j << " N/mm, max path error " << error << " mm (4, 8, 16 increments)\n";
}

void check_inclined_kink() {
  constexpr double half_length = 3., increment = 0.4;
  const double a = 1. / std::sqrt(2.);
  const double critical_stress = toughness * std::sqrt(5.) / (2. * std::sqrt(pi * half_length));
  const double angle = std::acos(0.6);
  double angle_error = 0., path_error = 0., hoop_error = 0.;

  for (double sign : {-1., 1.}) {
    const CrackTip tip{{half_length * a, sign * half_length * a}, {a, sign * a}};
    const auto predict = [&](double stress) {
      // At +/-45 degrees under remote y traction the resolved normal and
      // shear tractions have identical magnitude on the infinite-plate slit.
      const double intensity = 0.5 * stress * std::sqrt(pi * half_length);
      return fracture::advance_crack(tip, {intensity, sign * intensity}, toughness, increment);
    };
    const auto low = predict(critical_stress * (1. - 1e-6));
    const auto high = predict(critical_stress * (1. + 1e-6));
    require(!low.advanced && low.tip.position_mm == tip.position_mm && high.advanced,
            "Inclined crack did not switch at the analytical critical traction");
    // Exact local tangent (3/5, -sign*4/5) rotated by the initial +/-45 degrees.
    const Point2 expected_direction{1.4 * a, -sign * 0.2 * a};
    const Point2 expected_tip{tip.position_mm[0] + increment * expected_direction[0],
                              tip.position_mm[1] + increment * expected_direction[1]};
    angle_error = std::max(angle_error, std::abs(high.kink_rad + sign * angle));
    path_error = std::max(path_error, distance(high.tip.position_mm, expected_tip));
    hoop_error =
        std::max(hoop_error, std::abs(high.hoop_intensity_MPa_sqrt_mm - toughness * (1. + 1e-6)));
  }
  require(angle_error < tolerance && path_error < tolerance && hoop_error < tolerance,
          "Inclined crack kink, path or critical intensity differs from the analytical solution");

  const CrackTip tip{{0., 0.}, {1., 0.}};
  const auto shear = fracture::advance_crack(tip, {0., toughness}, toughness, increment);
  require(shear.advanced && std::abs(shear.kink_rad + std::acos(1. / 3.)) < tolerance,
          "Pure mode-II kink differs from 70.53 degrees");
  std::cout << "Inclined cracks: critical remote traction " << critical_stress
            << " MPa, signed local kink ±" << angle * 180. / pi << " degrees, max errors "
            << angle_error << " rad, " << path_error << " mm and " << hoop_error
            << " MPa sqrt(mm)\n";
}

template <typename Check> void must_reject(Check check) {
  try {
    check();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("Invalid crack-growth data were accepted");
}
} // namespace

int main() try {
  std::cout << std::setprecision(9);
  check_straight_growth();
  check_inclined_kink();
  const CrackTip tip{{0., 0.}, {1., 0.}};
  require(!fracture::advance_crack(tip, {0., 0.}, toughness, 1.).advanced,
          "The unloaded crack advanced");
  must_reject([&] { fracture::advance_crack(tip, {-1., 1.}, toughness, 1.); });
  must_reject([&] { fracture::advance_crack(tip, {toughness, 0.}, toughness, 0.); });
  must_reject([] { fracture::mode_i_from_j(-0.01, modulus); });
  must_reject([&] {
    fracture::advance_crack(tip, {std::numeric_limits<double>::infinity(), 0.}, toughness, 1.);
  });
  std::cout << "PASS maximum tangential stress crack path and toughness criterion\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
