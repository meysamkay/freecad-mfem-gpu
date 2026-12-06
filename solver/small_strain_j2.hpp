// SPDX-License-Identifier: MIT
#pragma once

#include "linear_isotropic.hpp"

#include <algorithm>

namespace small_strain_j2 {

using linear_isotropic::SymmetricTensor;

// Packed quadrature state: six plastic tensor strains in [xx, yy, zz, xy, xz,
// yz] order, then accumulated equivalent plastic strain. Strains are unitless.
inline constexpr int state_components = 7;
struct State {
  SymmetricTensor plastic_strain{};
  double equivalent_plastic_strain = 0;
};

struct Response {
  SymmetricTensor stress_MPa;
  State state;
};

class Material {
public:
  Material(double young_modulus_MPa, double poisson_ratio, double initial_yield_MPa,
           double hardening_MPa, double kinematic_hardening_MPa = 0)
      : elastic_(young_modulus_MPa, poisson_ratio), initial_yield_(initial_yield_MPa),
        hardening_(hardening_MPa), kinematic_(kinematic_hardening_MPa),
        total_hardening_(hardening_ + kinematic_), return_modulus_(3 * elastic_.shear_modulus() + total_hardening_) {
    if (!std::isfinite(initial_yield_) || initial_yield_ <= 0 || !std::isfinite(hardening_) ||
        hardening_ < 0 || !std::isfinite(kinematic_) || kinematic_ < 0 || !std::isfinite(return_modulus_))
      throw std::invalid_argument("J2 requires finite positive yield stress and nonnegative hardening moduli");
  }

  // Total strain and the last accepted state define a disposable trial result.
  Response evaluate(const SymmetricTensor &strain, const State &committed) const {
    const auto trial = make_trial(strain, committed);
    Response result{trial.stress, committed};
    if (trial.q <= trial.yield)
      return result;

    const double increment = (trial.q - trial.yield) / return_modulus_;
    // Relative to the old center, the returned stress includes the translation
    // by kinematic_ * increment in addition to the new yield radius.
    const double radius = trial.yield + total_hardening_ * increment;
    for (int i = 0; i < 6; ++i) {
      const double direction = trial.relative_deviator[i] / trial.q;
      result.stress_MPa[i] = radius * direction + (i < 3 ? trial.mean_stress : 0.0);
      result.stress_MPa[i] += trial.backstress[i];
      result.state.plastic_strain[i] += (1.5 * direction) * increment;
    }
    result.state.equivalent_plastic_strain += increment;
    if (!finite(result.stress_MPa) || !finite(result.state.plastic_strain) ||
        !std::isfinite(result.state.equivalent_plastic_strain))
      throw std::runtime_error("J2 returned stress or plastic state is out of range");
    return result;
  }

  // Stress derivative at fixed committed state. The elastic branch is used
  // at exact yield, where the update generally has no two-sided derivative.
  SymmetricTensor tangent_action(const SymmetricTensor &strain, const State &committed,
                                 const SymmetricTensor &direction) const {
    if (!finite(direction))
      throw std::invalid_argument("J2 tangent requires a finite strain direction");
    const auto trial = make_trial(strain, committed);
    auto action = elastic_.stress(direction);
    if (trial.q > trial.yield) {
      const auto ds = deviatoric_stress(direction);
      SymmetricTensor n;
      double dq = 0;
      for (int i = 0; i < 6; ++i) {
        n[i] = trial.relative_deviator[i] / trial.q;
        dq += (i < 3 ? 1.5 : 3.0) * n[i] * ds[i];
      }
      // Differentiate both the radius and direction of the returned stress.
      const double radial_slope = total_hardening_ / return_modulus_;
      const double radius = trial.yield + radial_slope * (trial.q - trial.yield);
      const double direction_scale = radius / trial.q;
      const double dp = mean_stress(direction);
      for (int i = 0; i < 6; ++i)
        action[i] = (i < 3 ? dp : 0.0) + direction_scale * (ds[i] - n[i] * dq) + n[i] * radial_slope * dq;
    }
    if (!finite(action))
      throw std::runtime_error("J2 tangent action is out of range");
    return action;
  }

private:
  struct Trial {
    SymmetricTensor stress, relative_deviator, backstress;
    double q, yield, mean_stress;
  };

  Trial make_trial(const SymmetricTensor &strain, const State &committed) const {
    const double alpha = committed.equivalent_plastic_strain;
    if (!finite(strain) || !finite(committed.plastic_strain) || !std::isfinite(alpha) || alpha < 0)
      throw std::invalid_argument("J2 requires finite strain and plastic state with nonnegative accumulated strain");
    SymmetricTensor elastic_strain;
    for (int i = 0; i < 6; ++i)
      elastic_strain[i] = strain[i] - committed.plastic_strain[i];
    const auto stress = elastic_.stress(elastic_strain);
    auto deviator = deviatoric_stress(elastic_strain);
    SymmetricTensor backstress{};
    if (kinematic_ != 0) {
      // Linear Prager evolution integrates from the virgin state to
      // beta = (2/3) C dev(eps_p), so the committed layout stays at seven values.
      const double mean_plastic = mean_strain(committed.plastic_strain);
      for (int i = 0; i < 6; ++i) {
        backstress[i] = ((2.0 / 3) * kinematic_) *
                        (committed.plastic_strain[i] - (i < 3 ? mean_plastic : 0.0));
        deviator[i] -= backstress[i];
      }
    }
    const double q = std::hypot(std::sqrt(1.5) * std::hypot(deviator[0], deviator[1], deviator[2]),
                                std::sqrt(3.0) * std::hypot(deviator[3], deviator[4], deviator[5]));
    const double yield = initial_yield_ + hardening_ * alpha;
    if (!finite(stress) || !std::isfinite(q) || !std::isfinite(yield))
      throw std::runtime_error("J2 trial stress or yield radius is out of range");
    return {stress, deviator, backstress, q, yield, mean_stress(elastic_strain)};
  }

  SymmetricTensor deviatoric_stress(SymmetricTensor strain) const {
    // Form the deviator directly from elastic strain to retain its precision
    // even when the hydrostatic stress is much larger than the yield stress.
    const double mean = mean_strain(strain);
    for (int i = 0; i < 3; ++i)
      strain[i] -= mean;
    const double twice_G = 2 * elastic_.shear_modulus();
    for (auto &component : strain)
      component *= twice_G;
    return strain;
  }

  static double mean_strain(const SymmetricTensor &strain) {
    return strain[0] / 3 + strain[1] / 3 + strain[2] / 3;
  }

  double mean_stress(const SymmetricTensor &strain) const {
    return elastic_.first_lame_parameter() * (strain[0] + strain[1] + strain[2]) +
           2 * elastic_.shear_modulus() * mean_strain(strain);
  }

  static bool finite(const SymmetricTensor &tensor) {
    return std::all_of(tensor.begin(), tensor.end(), [](double value) { return std::isfinite(value); });
  }

  linear_isotropic::Material elastic_;
  double initial_yield_, hardening_, kinematic_, total_hardening_, return_modulus_;
};
} // namespace small_strain_j2
