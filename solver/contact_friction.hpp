// SPDX-License-Identifier: MIT
#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

namespace contact_search {

using TangentialVector = std::array<double, 2>;

struct TangentialHistory {
  TangentialVector elastic_slip_mm{};
  double accumulated_slip_mm = 0;
};

enum class FrictionStatus { open, stick, slide };

struct CoulombUpdate {
  TangentialHistory history;
  TangentialVector slave_traction_MPa;
  TangentialVector plastic_increment_mm;
  FrictionStatus status;
};

namespace friction_detail {

#ifdef __CUDACC__
#define CONTACT_FRICTION_HD __host__ __device__
#else
#define CONTACT_FRICTION_HD
#endif

// Plain storage lets the host wrapper and device batches share the return map.
struct State {
  double elastic_slip_mm[2]{};
  double accumulated_slip_mm = 0;
};
struct Trial {
  State history;
  double traction[2]{}, plastic_increment[2]{};
  FrictionStatus status = FrictionStatus::open;
};
enum class Error { none, parameters, accumulated, slip, trial_range, traction_range, accumulated_range };

CONTACT_FRICTION_HD inline bool finite(double value) {
#ifdef __CUDA_ARCH__
  return ::isfinite(value);
#else
  return std::isfinite(value);
#endif
}

CONTACT_FRICTION_HD inline Error coulomb(const State &committed, const double *increment_mm,
                                        double pressure_MPa, double coefficient,
                                        double stiffness_MPa_per_mm, Trial &result) {
  if (!finite(pressure_MPa) || pressure_MPa < 0 || !finite(coefficient) || coefficient < 0 ||
      !finite(stiffness_MPa_per_mm) || stiffness_MPa_per_mm <= 0)
    return Error::parameters;
  if (!finite(committed.accumulated_slip_mm) || committed.accumulated_slip_mm < 0)
    return Error::accumulated;
  for (int d = 0; d < 2; ++d)
    if (!finite(committed.elastic_slip_mm[d]) || !finite(increment_mm[d]))
      return Error::slip;
  result = {};
  result.history.accumulated_slip_mm = committed.accumulated_slip_mm;
  if (pressure_MPa == 0)
    return Error::none;

  const double limit = coefficient * pressure_MPa;
  const double trial[] = {committed.elastic_slip_mm[0] + increment_mm[0],
                          committed.elastic_slip_mm[1] + increment_mm[1]};
  const double length = ::hypot(trial[0], trial[1]);
  if (!finite(limit) || !finite(length))
    return Error::trial_range;
  const double elastic_limit = limit / stiffness_MPa_per_mm;
  if (length <= elastic_limit) {
    result.status = FrictionStatus::stick;
    for (int d = 0; d < 2; ++d) {
      result.history.elastic_slip_mm[d] = trial[d];
      result.traction[d] = -stiffness_MPa_per_mm * trial[d];
      if (!finite(result.traction[d]))
        return Error::traction_range;
    }
    return Error::none;
  }

  const double slip = length - elastic_limit;
  result.history.accumulated_slip_mm += slip;
  if (!finite(result.history.accumulated_slip_mm))
    return Error::accumulated_range;
  result.status = FrictionStatus::slide;
  for (int d = 0; d < 2; ++d) {
    const double direction = trial[d] / length;
    result.history.elastic_slip_mm[d] = elastic_limit * direction;
    result.traction[d] = -limit * direction;
    result.plastic_increment[d] = slip * direction;
  }
  return Error::none;
}

#undef CONTACT_FRICTION_HD

} // namespace friction_detail

// Both displacement inputs use the same local tangent frame. A positive
// increment is slave motion relative to master, so slave traction opposes
// elastic slip. Commit the returned history only after accepting the trial.
inline CoulombUpdate update_coulomb(const TangentialHistory &committed,
                                    const TangentialVector &increment_mm, double pressure_MPa,
                                    double coefficient, double stiffness_MPa_per_mm) {
  using namespace friction_detail;
  const State state{{committed.elastic_slip_mm[0], committed.elastic_slip_mm[1]}, committed.accumulated_slip_mm};
  Trial result;
  switch (coulomb(state, increment_mm.data(), pressure_MPa, coefficient, stiffness_MPa_per_mm, result)) {
  case Error::parameters:
    throw std::runtime_error("Coulomb update requires nonnegative finite pressure and coefficient, and positive finite stiffness");
  case Error::accumulated:
    throw std::runtime_error("invalid accumulated tangential slip");
  case Error::slip:
    throw std::runtime_error("non-finite tangential slip");
  case Error::trial_range:
    throw std::runtime_error("Coulomb trial exceeds the numeric range");
  case Error::traction_range:
    throw std::runtime_error("Coulomb traction exceeds the numeric range");
  case Error::accumulated_range:
    throw std::runtime_error("accumulated tangential slip exceeds the numeric range");
  case Error::none:
    break;
  }
  return {{{result.history.elastic_slip_mm[0], result.history.elastic_slip_mm[1]},
           result.history.accumulated_slip_mm},
          {result.traction[0], result.traction[1]},
          {result.plastic_increment[0], result.plastic_increment[1]}, result.status};
}

} // namespace contact_search
