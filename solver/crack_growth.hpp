// SPDX-License-Identifier: MIT
#pragma once

#include "j_integral.hpp"

#include "material_point_numeric.hpp"

#include <algorithm>
namespace fracture {

struct CrackTip {
  Point2 position_mm, direction;
};

struct StressIntensity {
  double opening, sliding; // K_I, K_II in MPa sqrt(mm), in the local tip frame.
};

struct CrackAdvance {
  CrackTip tip;
  double kink_rad, hoop_intensity_MPa_sqrt_mm;
  bool advanced;
};

// The caller provides E' (E for plane stress, E/(1-nu²) for plane strain).
// The scalar conversion applies to pure mode I.
inline double mode_i_from_j(double j_N_per_mm, double effective_modulus_MPa) {
  if (!std::isfinite(j_N_per_mm) || j_N_per_mm < 0. || !std::isfinite(effective_modulus_MPa) ||
      effective_modulus_MPa <= 0.)
    throw std::invalid_argument(
        "Mode-I recovery requires nonnegative J and a positive effective modulus");
  const double intensity = std::sqrt(j_N_per_mm) * std::sqrt(effective_modulus_MPa);
  if (!std::isfinite(intensity))
    throw std::runtime_error("Mode-I intensity is out of range");
  return intensity;
}

namespace detail {

enum class GrowthStatus { ok, invalid_input, hoop_range, position_range };

MFEM_MATERIAL_HD inline GrowthStatus try_advance(const CrackTip &committed,
                                                 StressIntensity intensity, double toughness,
                                                 double step, CrackAdvance &out) {
  using material_point_numeric::finite;
  const double length = ::hypot(committed.direction[0], committed.direction[1]);
  if (!finite(length) || length <= 0. || !finite(committed.position_mm[0]) ||
      !finite(committed.position_mm[1]) || !finite(intensity.opening) || intensity.opening < 0. ||
      !finite(intensity.sliding) || !finite(toughness) || toughness <= 0. || !finite(step) ||
      step <= 0.)
    return GrowthStatus::invalid_input;

  const double shear = ::fabs(intensity.sliding);
  const double scale = intensity.opening > shear ? intensity.opening : shear;
  out = {committed, 0., 0., false};
  if (scale == 0.)
    return GrowthStatus::ok;
  const double opening = intensity.opening / scale, sliding = intensity.sliding / scale;
  // Normalize before evaluating the kink to avoid overflow or cancellation.
  const double half = ::atan2(-2. * sliding, opening + ::hypot(opening, ::sqrt(8.) * sliding));
  const double cos_half = ::cos(half), sin_half = ::sin(half);
  const double hoop =
      scale * (cos_half * cos_half * (opening * cos_half - 3. * sliding * sin_half));
  if (!finite(hoop))
    return GrowthStatus::hoop_range;
  out.kink_rad = 2. * half;
  out.hoop_intensity_MPa_sqrt_mm = hoop;
  if (hoop < toughness)
    return GrowthStatus::ok;

  const double x = committed.direction[0] / length, y = committed.direction[1] / length;
  const double c = ::cos(out.kink_rad), s = ::sin(out.kink_rad);
  const Point2 direction{c * x - s * y, s * x + c * y};
  const Point2 position{::fma(step, direction[0], committed.position_mm[0]),
                        ::fma(step, direction[1], committed.position_mm[1])};
  if (!finite(position[0]) || !finite(position[1]) ||
      (position[0] == committed.position_mm[0] && position[1] == committed.position_mm[1]))
    return GrowthStatus::position_range;
  out.tip = {position, direction};
  out.advanced = true;
  return GrowthStatus::ok;
}

} // namespace detail

// Maximum tangential stress for an open crack in homogeneous isotropic
// linear elasticity. Positive K_II kinks clockwise with respect to direction.
// The caller accepts the trial and recovers new tip intensities before the next step.
inline CrackAdvance advance_crack(const CrackTip &committed, StressIntensity intensity,
                                  double toughness_MPa_sqrt_mm, double step_mm) {
  CrackAdvance response{};
  switch (detail::try_advance(committed, intensity, toughness_MPa_sqrt_mm, step_mm, response)) {
  case detail::GrowthStatus::ok:
    return response;
  case detail::GrowthStatus::invalid_input:
    throw std::invalid_argument(
        "Crack growth requires an open-tip intensity, finite tip, and positive toughness and step");
  case detail::GrowthStatus::hoop_range:
    throw std::runtime_error("Crack-tip hoop intensity is out of range");
  case detail::GrowthStatus::position_range:
    throw std::runtime_error("Crack advance cannot be represented at the supplied tip");
  }
  throw std::logic_error("Unknown crack growth status");
}

} // namespace fracture
