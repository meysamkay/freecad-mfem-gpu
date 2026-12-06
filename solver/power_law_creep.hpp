// SPDX-License-Identifier: MIT
#pragma once

#include "linear_isotropic.hpp"

#include <algorithm>

namespace power_law_creep {

using linear_isotropic::SymmetricTensor;

struct State {
  SymmetricTensor creep_strain{};
};

struct Response {
  SymmetricTensor stress_MPa;
  State state;
};

class Material {
public:
  Material(double young_modulus_MPa, double poisson_ratio, double rate_per_s,
           double reference_stress_MPa, double exponent)
      : elastic_(young_modulus_MPa, poisson_ratio), rate_(rate_per_s),
        reference_(reference_stress_MPa), exponent_(exponent),
        radial_modulus_(3 * elastic_.shear_modulus()) {
    if (!std::isfinite(rate_) || rate_ < 0 || !std::isfinite(reference_) || reference_ <= 0 ||
        !std::isfinite(exponent_) || exponent_ <= 0 || !std::isfinite(radial_modulus_) || radial_modulus_ <= 0)
      throw std::invalid_argument("Norton creep requires finite nonnegative rate and positive reference stress and exponent");
  }

  // Small-strain Norton creep. Integrate the associated von Mises flow rule
  // with backward Euler, holding the accepted history fixed during a trial.
  Response evaluate(const SymmetricTensor &strain, const State &committed, double dt_s) const {
    if (!finite(strain) || !finite(committed.creep_strain) || !std::isfinite(dt_s) || dt_s < 0)
      throw std::invalid_argument("Norton creep requires finite strain and state and a finite nonnegative duration");
    SymmetricTensor elastic_strain;
    for (std::size_t i = 0; i < strain.size(); ++i)
      elastic_strain[i] = strain[i] - committed.creep_strain[i];

    Response trial{elastic_.stress(elastic_strain), committed};
    if (!finite(trial.stress_MPa))
      throw std::runtime_error("Norton trial stress is out of range");
    if (dt_s == 0 || rate_ == 0)
      return trial;

    // Difference from one normal component before taking the mean to avoid
    // subtracting a large hydrostatic stress from the elastic trial stress.
    const double d1 = elastic_strain[1] - elastic_strain[0];
    const double d2 = elastic_strain[2] - elastic_strain[0];
    const double mean = d1 / 3 + d2 / 3;
    SymmetricTensor deviator{-mean, d1 - mean, d2 - mean, elastic_strain[3], elastic_strain[4], elastic_strain[5]};
    const double twice_G = 2 * elastic_.shear_modulus();
    for (auto &value : deviator)
      value *= twice_G;
    const double q = std::hypot(std::sqrt(1.5) * std::hypot(deviator[0], deviator[1], deviator[2]),
                                std::sqrt(3.0) * std::hypot(deviator[3], deviator[4], deviator[5]));
    if (!std::isfinite(q))
      throw std::runtime_error("Norton equivalent trial stress is out of range");
    if (q == 0)
      return trial;

    const double fraction = return_fraction(q, dt_s);
    for (std::size_t i = 0; i < strain.size(); ++i) {
      trial.stress_MPa[i] -= fraction * deviator[i];
      trial.state.creep_strain[i] += fraction * (deviator[i] / twice_G);
    }
    if (!finite(trial.stress_MPa) || !finite(trial.state.creep_strain))
      throw std::runtime_error("Norton updated stress or creep strain is out of range");
    return trial;
  }

private:
  double return_fraction(double q, double dt_s) const {
    // If f is the fraction of trial deviatoric stress removed, backward
    // Euler gives f = (3G dt A/q) [(q/reference)(1-f)]^n.
    // Solve in [0, 1] without forming an overflowing power of trial stress.
    const double log_scale = std::log(radial_modulus_) + std::log(dt_s) + std::log(rate_) - std::log(q);
    const double log_ratio = std::log(q) - std::log(reference_);
    double lower = 0, upper = std::exp(std::min(0., log_scale + exponent_ * log_ratio));
    for (int iteration = 0; iteration < 64; ++iteration) {
      const double f = lower + 0.5 * (upper - lower);
      if (f == lower || f == upper)
        break;
      if (std::log(f) - log_scale < exponent_ * (log_ratio + std::log1p(-f)))
        lower = f;
      else
        upper = f;
    }
    return lower + 0.5 * (upper - lower);
  }

  static bool finite(const SymmetricTensor &tensor) {
    return std::all_of(tensor.begin(), tensor.end(), [](double value) { return std::isfinite(value); });
  }

  linear_isotropic::Material elastic_;
  double rate_, reference_, exponent_, radial_modulus_;
};

} // namespace power_law_creep
