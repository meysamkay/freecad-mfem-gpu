// SPDX-License-Identifier: MIT
#pragma once

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace linear_isotropic {

// Tensor components [xx, yy, zz, xy, xz, yz]. Strain shear entries are half engineering shear.
using SymmetricTensor = std::array<double, 6>;

class Material {
public:
  Material(double young_modulus, double poisson_ratio, std::optional<double> density = std::nullopt)
      : density_(density) {
    if (!std::isfinite(young_modulus) || young_modulus <= 0.0 || !std::isfinite(poisson_ratio) ||
        poisson_ratio <= -1.0 || poisson_ratio >= 0.5)
      throw std::runtime_error(
          "require finite E > 0 and -1 < nu < 0.5 for linear isotropic material");
    twice_mu = young_modulus / (1.0 + poisson_ratio);
    lambda = twice_mu * (poisson_ratio / (1.0 - 2.0 * poisson_ratio));
    if (!std::isfinite(twice_mu) || !std::isfinite(lambda))
      throw std::runtime_error("linear isotropic coefficients are out of range");
    if (density_ && (!std::isfinite(*density_) || *density_ < 0.0))
      throw std::runtime_error("density_kg_per_m3 must be finite and nonnegative");
  }

  SymmetricTensor stress(SymmetricTensor strain) const {
    const double volumetric = lambda * (strain[0] + strain[1] + strain[2]);
    for (auto &component : strain)
      component *= twice_mu;
    for (int d = 0; d < 3; ++d)
      strain[d] += volumetric;
    return strain;
  }

  double shear_modulus() const { return 0.5 * twice_mu; }
  double first_lame_parameter() const { return lambda; }
  std::optional<double> density_kg_per_m3() const { return density_; }

private:
  double twice_mu;
  double lambda;
  std::optional<double> density_;
};

} // namespace linear_isotropic
