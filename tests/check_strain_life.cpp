// SPDX-License-Identifier: MIT
#include "fatigue_cycles.hpp"
#include "strain_life.hpp"

#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
void require(bool ok, const char *error) {
  if (!ok)
    throw std::runtime_error(error);
}

template <typename Check> void must_reject(Check check) {
  try {
    check();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("Invalid strain-life input accepted");
}
} // namespace

int main() try {
  // fe-safe Fatigue Theory Reference Manual, volume 2, Example 2.1,
  // SAE 1045 material and published reversal lives for cycles B-C, E-F and A-D.
  const fatigue::StrainLife coupon(202000., 948., 0.26, -0.092, -0.445);
  struct Row {
    std::string_view cycle;
    double strain_range, peak_MPa, reversals_uncorrected, reversals_swt;
  };
  const Row rows[] = {{"B-C", 0.0024, 189.9, 1.437e7, 2.135e7},
                      {"E-F", 0.0024, 239.1, 1.437e7, 8.012e6},
                      {"A-D", 0.0055, 321.1, 1.751e5, 1.614e5}};
  double uncorrected_damage = 0., corrected_damage = 0., max_error = 0.;
  std::cout << std::setprecision(10);
  for (const auto &row : rows) {
    const double amplitude = 0.5 * row.strain_range;
    const double uncorrected = coupon.cycles(amplitude);
    const double swt = coupon.swt_cycles(amplitude, row.peak_MPa);
    max_error = std::max({max_error, std::abs(2. * uncorrected / row.reversals_uncorrected - 1.),
                          std::abs(2. * swt / row.reversals_swt - 1.)});
    const std::vector<fatigue::Cycle> cycle{{row.strain_range, 0., 1.}};
    uncorrected_damage +=
        fatigue::miner_damage(cycle, [&](double a, double) { return coupon.cycles(a); });
    corrected_damage += fatigue::miner_damage(
        cycle, [&](double a, double) { return coupon.swt_cycles(a, row.peak_MPa); });
    std::cout << row.cycle << ": uncorrected " << uncorrected << ", SWT " << swt
              << " cycles (published " << 0.5 * row.reversals_swt << " SWT cycles)\n";
  }
  require(max_error < 0.005, "SAE 1045 reversal-life mismatch above published rounding tolerance");
  require(std::abs(uncorrected_damage / 1.170e-5 - 1.) < 0.005 &&
              std::abs(corrected_damage / 1.273e-5 - 1.) < 0.005,
          "Published fatigue block damage mismatch");
  const double amplitude = rows[0].strain_range / 2.;
  const double stress_amplitude = 207.55;
  require(coupon.swt_cycles(amplitude, stress_amplitude + 31.55) <
                  coupon.swt_cycles(amplitude, stress_amplitude) &&
              coupon.swt_cycles(amplitude, stress_amplitude) <
                  coupon.swt_cycles(amplitude, stress_amplitude - 17.65),
          "Tensile mean stress must shorten SWT life relative to compressive mean stress");

  // The fully reversed forward relation is also an independent inverse check.
  constexpr double cycles = 10000., reversals = 2. * cycles;
  const double stress = 948. * std::pow(reversals, -0.092);
  const double strain = stress / 202000. + 0.26 * std::pow(reversals, -0.445);
  require(std::abs(coupon.cycles(strain) / cycles - 1.) < 1e-12 &&
              std::abs(coupon.swt_cycles(strain, stress) / cycles - 1.) < 1e-12,
          "Fully reversed Coffin–Manson–Basquin and SWT did not recover the same life");
  require(std::isinf(coupon.cycles(0.)) && std::isinf(coupon.swt_cycles(amplitude, -10.)) &&
              std::isinf(coupon.swt_cycles(amplitude, 0.)),
          "Zero amplitude or non-tensile SWT maximum produced finite damage");
  must_reject([] { fatigue::StrainLife(202000., 948., 0.26, 0., -0.445); });
  must_reject([&] { coupon.cycles(-0.001); });
  must_reject([&] { coupon.swt_cycles(amplitude, std::numeric_limits<double>::quiet_NaN()); });
  std::cout << "Maximum published reversal-life relative error " << max_error
            << ", uncorrected/SWT block damage " << uncorrected_damage << '/' << corrected_damage
            << ", SWT repeats " << 1. / corrected_damage << '\n'
            << "PASS SAE 1045 strain-life and mean-stress correction\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
