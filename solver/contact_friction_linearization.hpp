// SPDX-License-Identifier: MIT
#pragma once

#include "contact_friction.hpp"

namespace contact_search {

using FrictionDofs = std::array<double, 3>; // Gap, then two relative tangential components.

struct FrictionPointParameters {
  double area_mm2, normal_stiffness_MPa_per_mm, tangential_stiffness_MPa_per_mm, coefficient;
};

struct FrictionPointResponse {
  CoulombUpdate friction;
  double pressure_MPa;
  FrictionDofs residual_N;
  std::array<FrictionDofs, 3> tangent_N_per_mm;
  double dissipation_N_mm;
};

// Consistent derivative on the selected open, stick or slide branch, with
// frame and area held fixed. Positive gap opens the interface.
inline FrictionPointResponse evaluate_friction_point(
    const FrictionPointParameters &p, const TangentialHistory &committed,
    double gap_mm, const TangentialVector &increment_mm) {
  if (!std::isfinite(gap_mm) || !std::isfinite(p.area_mm2) || p.area_mm2 <= 0 ||
      !std::isfinite(p.normal_stiffness_MPa_per_mm) || p.normal_stiffness_MPa_per_mm <= 0)
    throw std::runtime_error("friction point requires a finite gap, positive area and positive normal stiffness");
  const double pressure = gap_mm < 0 ? -p.normal_stiffness_MPa_per_mm * gap_mm : 0;
  const auto friction = update_coulomb(committed, increment_mm, pressure, p.coefficient,
                                       p.tangential_stiffness_MPa_per_mm);
  FrictionPointResponse result{friction, pressure, {}, {}, 0};
  if (friction.status == FrictionStatus::open)
    return result;
  const auto area = p.area_mm2;
  result.residual_N = {-area * pressure, -area * friction.slave_traction_MPa[0],
                       -area * friction.slave_traction_MPa[1]};
  auto &tangent = result.tangent_N_per_mm;
  tangent[0][0] = area * p.normal_stiffness_MPa_per_mm;
  if (friction.status == FrictionStatus::stick) {
    tangent[1][1] = tangent[2][2] = area * p.tangential_stiffness_MPa_per_mm;
  } else {
    const TangentialVector trial{committed.elastic_slip_mm[0] + increment_mm[0],
                                 committed.elastic_slip_mm[1] + increment_mm[1]};
    const double length = std::hypot(trial[0], trial[1]);
    const TangentialVector direction{trial[0] / length, trial[1] / length};
    const double scale = area * (p.coefficient * pressure / length);
    for (int i = 0; i < 2; ++i) {
      tangent[1 + i][0] = -tangent[0][0] * p.coefficient * direction[i];
      for (int j = 0; j < 2; ++j)
        tangent[1 + i][1 + j] = scale * ((i == j ? 1.0 : 0.0) - direction[i] * direction[j]);
      result.dissipation_N_mm += result.residual_N[1 + i] * friction.plastic_increment_mm[i];
    }
  }
  for (int i = 0; i < 3; ++i) {
    if (!std::isfinite(result.residual_N[i]))
      throw std::runtime_error("friction point force exceeds the numeric range");
    for (double derivative : tangent[i])
      if (!std::isfinite(derivative))
        throw std::runtime_error("friction point tangent exceeds the numeric range");
  }
  if (!std::isfinite(result.dissipation_N_mm))
    throw std::runtime_error("friction dissipation exceeds the numeric range");
  return result;
}

} // namespace contact_search
