// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace fatigue {

// Uniaxial Coffin–Manson–Basquin and Smith–Watson–Topper life.
// Strain amplitude is dimensionless, stress is in MPa, and life is in cycles.
class StrainLife {
public:
  StrainLife(double young_MPa, double strength_MPa, double ductility, double b, double c)
      : b_(b), c_(c) {
    if (!positive(young_MPa) || !positive(strength_MPa) || !positive(ductility) || !(b < 0.) ||
        !(c < 0.) || !std::isfinite(2. * b) || !std::isfinite(b + c))
      throw std::invalid_argument(
          "Strain-life requires positive coefficients and finite negative exponents");
    const double strength = std::log(strength_MPa);
    elastic_ = strength - std::log(young_MPa);
    plastic_ = std::log(ductility);
    swt_elastic_ = strength + elastic_;
    swt_plastic_ = strength + plastic_;
  }

  double cycles(double strain_amplitude) const {
    validate_amplitude(strain_amplitude);
    return checked_life(evaluate(strain_amplitude, false, 0.));
  }

  // Peak stress is the measured or calculated cycle maximum. Equivalently
  // it is stress amplitude plus mean stress. Wholly compressive cycles
  // have no tensile SWT damage under this model.
  double swt_cycles(double strain_amplitude, double maximum_stress_MPa) const {
    validate_amplitude(strain_amplitude);
    if (!std::isfinite(maximum_stress_MPa))
      throw std::invalid_argument("SWT maximum stress must be finite");
    return checked_life(evaluate(strain_amplitude, true, maximum_stress_MPa));
  }

  // Input is validated on the host. Zero signals a nonrepresentable life.
#ifdef __CUDACC__
  __host__ __device__
#endif
      double evaluate(double strain_amplitude, bool swt, double maximum_stress_MPa) const {
    if (strain_amplitude == 0. || (swt && maximum_stress_MPa <= 0.))
      return std::numeric_limits<double>::infinity();
    const double target = std::log(strain_amplitude);
    if (swt)
      return invert(swt_elastic_, 2. * b_, swt_plastic_, b_ + c_,
                    target + std::log(maximum_stress_MPa));
    return invert(elastic_, b_, plastic_, c_, target);
  }

private:
  static bool positive(double x) { return std::isfinite(x) && x > 0.; }

  static void validate_amplitude(double amplitude) {
    if (!std::isfinite(amplitude) || amplitude < 0.)
      throw std::invalid_argument("Strain amplitude must be finite and nonnegative");
  }

  static double checked_life(double life) {
    if (life == 0.)
      throw std::range_error("Strain-life solution is outside the representable cycle range");
    return life;
  }

#ifdef __CUDACC__
  __host__ __device__
#endif
      static double invert(double a, double b, double p, double c, double target) {
    // Both terms are strictly decreasing in log(2 N). Evaluate their sum
    // in log space so large or small coefficients need no intermediate products.
    const auto log_curve = [=](double reversals) {
      const double elastic = a + b * reversals, plastic = p + c * reversals;
      const double largest = std::max(elastic, plastic);
      return std::isfinite(largest)
                 ? largest + std::log1p(std::exp(std::min(elastic, plastic) - largest))
                 : largest;
    };
    const double log_two = std::log(2.);
    double lower = std::log(std::numeric_limits<double>::denorm_min()) + log_two;
    double upper = std::log(std::numeric_limits<double>::max()) + log_two;
    if (log_curve(lower) < target || log_curve(upper) > target)
      return 0.;
    for (int iteration = 0; iteration < 80; ++iteration) {
      const double middle = 0.5 * (lower + upper);
      if (middle == lower || middle == upper)
        break;
      if (log_curve(middle) > target)
        lower = middle;
      else
        upper = middle;
    }
    const double life = std::exp(0.5 * (lower + upper) - log_two);
    return std::isfinite(life) && life > 0. ? life : 0.;
  }

  double b_, c_, elastic_, plastic_, swt_elastic_, swt_plastic_;
};

} // namespace fatigue
