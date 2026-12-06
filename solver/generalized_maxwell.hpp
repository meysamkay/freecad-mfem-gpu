// SPDX-License-Identifier: MIT
#pragma once

#include "linear_isotropic.hpp"

#include <algorithm>
#include <utility>
#include <vector>

namespace generalized_maxwell {

using linear_isotropic::SymmetricTensor;

struct Branch {
  double shear_modulus_MPa;
  double relaxation_time_s;
};

struct State {
  SymmetricTensor strain{};
  std::vector<SymmetricTensor> overstress_MPa;
};

struct Response {
  SymmetricTensor stress_MPa;
  State state;
};

class Material {
public:
  Material(double bulk_modulus_MPa, double equilibrium_shear_MPa, std::vector<Branch> branches)
      : bulk_(bulk_modulus_MPa), equilibrium_shear_(equilibrium_shear_MPa), branches_(std::move(branches)) {
    if (!std::isfinite(bulk_) || bulk_ <= 0 || !std::isfinite(equilibrium_shear_) || equilibrium_shear_ < 0)
      throw std::invalid_argument("Maxwell requires positive bulk and nonnegative equilibrium shear moduli");
    for (const auto &branch : branches_)
      if (!std::isfinite(branch.shear_modulus_MPa) || branch.shear_modulus_MPa <= 0 ||
          !std::isfinite(branch.relaxation_time_s) || branch.relaxation_time_s <= 0)
        throw std::invalid_argument("Maxwell branches require positive finite shear moduli and relaxation times");
  }

  State initial_state() const {
    return {{}, std::vector<SymmetricTensor>(branches_.size())};
  }

  // Integrate each deviatoric branch exactly for a linear strain increment.
  // A zero-duration increment is an instantaneous strain jump.
  Response evaluate(const SymmetricTensor &strain, const State &committed, double dt_s) const {
    if (!std::isfinite(dt_s) || dt_s < 0 || !finite(strain) || !finite(committed.strain) ||
        committed.overstress_MPa.size() != branches_.size())
      throw std::invalid_argument("Maxwell requires finite strains, a nonnegative duration and matching branch state");

    const double trace = strain[0] + strain[1] + strain[2];
    const auto elastic = deviator(strain);
    auto increment = strain;
    for (std::size_t i = 0; i < strain.size(); ++i)
      increment[i] -= committed.strain[i];
    increment = deviator(increment);

    Response trial{{}, {strain, std::vector<SymmetricTensor>(branches_.size())}};
    for (std::size_t i = 0; i < strain.size(); ++i)
      trial.stress_MPa[i] = equilibrium_shear_ * (2 * elastic[i]);
    for (int i = 0; i < 3; ++i)
      trial.stress_MPa[i] += bulk_ * trace;

    for (std::size_t n = 0; n < branches_.size(); ++n) {
      const auto &old = committed.overstress_MPa[n];
      if (!finite(old))
        throw std::invalid_argument("Maxwell requires finite committed branch overstress");
      const auto &branch = branches_[n];
      const double ratio = dt_s / branch.relaxation_time_s;
      const double decay = std::exp(-ratio);
      // expm1 retains accuracy for short steps. The reciprocal form also
      // handles time ratios above the representable range.
      double ramp = 1;
      if (ratio > 0) {
        const double relaxed = -std::expm1(-ratio);
        ramp = ratio < 1 ? relaxed / ratio : relaxed * (branch.relaxation_time_s / dt_s);
      }
      auto &next = trial.state.overstress_MPa[n];
      for (std::size_t i = 0; i < strain.size(); ++i) {
        next[i] = decay * old[i] + branch.shear_modulus_MPa * (2 * ramp * increment[i]);
        trial.stress_MPa[i] += next[i];
      }
      if (!finite(next))
        throw std::runtime_error("Maxwell trial branch overstress is out of range");
    }
    if (!finite(trial.stress_MPa))
      throw std::runtime_error("Maxwell stress is out of range");
    return trial;
  }

private:
  static bool finite(const SymmetricTensor &value) {
    return std::all_of(value.begin(), value.end(), [](double x) { return std::isfinite(x); });
  }

  static SymmetricTensor deviator(SymmetricTensor value) {
    const double mean = (value[0] + value[1] + value[2]) / 3;
    for (int i = 0; i < 3; ++i)
      value[i] -= mean;
    return value;
  }

  double bulk_, equilibrium_shear_;
  std::vector<Branch> branches_;
};

} // namespace generalized_maxwell
