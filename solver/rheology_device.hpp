// SPDX-License-Identifier: MIT
#pragma once

#include <general/forall.hpp>
#include <linalg/kernels.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace rheology_device {

using mfem::real_t;
struct MooneyRivlin { real_t c10_MPa, c01_MPa, bulk_MPa; };
struct Maxwell { real_t bulk_MPa, equilibrium_shear_MPa; };
struct MaxwellBranch { real_t shear_MPa, relaxation_s; };
struct Norton { real_t young_MPa, poisson, rate_per_s, reference_MPa, exponent; };

template <int components> struct Result {
  real_t stress_MPa[components], tangent_action_MPa[components];
  int valid;
};

struct MooneyResult : Result<9> {
  real_t energy_density_MPa;
};

namespace detail {
using mfem::kernels::CalcInverse;
using mfem::kernels::Det;
using mfem::kernels::Mult;
using mfem::kernels::MultABt;
using mfem::kernels::MultAtB;

MFEM_HOST_DEVICE inline bool finite(real_t value) {
#ifdef __CUDA_ARCH__
  return ::isfinite(value);
#else
  return std::isfinite(value);
#endif
}

MFEM_HOST_DEVICE inline bool finite(const real_t *values, int size) {
  for (int i = 0; i < size; ++i)
    if (!finite(values[i]))
      return false;
  return true;
}

MFEM_HOST_DEVICE inline real_t dot9(const real_t *a, const real_t *b) {
  real_t result = 0;
  for (int i = 0; i < 9; ++i)
    result += a[i] * b[i];
  return result;
}

MFEM_HOST_DEVICE inline bool mooney(const MooneyRivlin &p, const real_t *F, const real_t *H, MooneyResult &r) {
  const real_t J = Det<3>(F), shear = 2 * (p.c10_MPa + p.c01_MPa);
  if (!finite(F, 9) || !finite(H, 9) || !finite(J) || J <= 0 ||
      !finite(shear) || shear <= 0 || !finite(p.bulk_MPa) || p.bulk_MPa <= 0)
    return false;
  real_t inverse[9], B[9], metric[9], Q[9], work[9], dB[9], dmetric[9], dQ[9];
  CalcInverse<3>(F, inverse);
  for (int i = 0; i < 9; ++i)
    B[i] = inverse[i / 3 + 3 * (i % 3)];
  MultAtB(3, 3, 3, B, B, metric);
  Mult(3, 3, 3, B, metric, Q);
  // B = F^-T and dB = -B H^T B.
  MultABt(3, 3, 3, B, H, work);
  Mult(3, 3, 3, work, B, dB);
  for (int i = 0; i < 9; ++i)
    dB[i] = -dB[i];
  MultAtB(3, 3, 3, B, dB, work);
  for (int i = 0; i < 9; ++i)
    dmetric[i] = work[i] + work[i / 3 + 3 * (i % 3)];
  Mult(3, 3, 3, B, dmetric, dQ);
  Mult(3, 3, 3, dB, metric, work);

  const real_t root = ::cbrt(J), scale = 1 / (root * root);
  const real_t I1 = scale * dot9(F, F), I2 = dot9(B, B) / scale;
  const real_t dlogJ = dot9(B, H), slope = (2.0 / 3) * dlogJ;
  const real_t dI1 = 2 * scale * dot9(F, H) - slope * I1;
  const real_t dI2 = 2 / scale * dot9(B, dB) + slope * I2;
  const real_t a = 2 * p.c10_MPa * scale, b = -2 * p.c01_MPa / scale;
  const real_t c = p.bulk_MPa * J * (J - 1) + (2.0 / 3) * (p.c01_MPa * I2 - p.c10_MPa * I1);
  const real_t dc = p.bulk_MPa * J * (2 * J - 1) * dlogJ +
                    (2.0 / 3) * (p.c01_MPa * dI2 - p.c10_MPa * dI1);
  for (int i = 0; i < 9; ++i) {
    r.stress_MPa[i] = a * F[i] + b * Q[i] + c * B[i];
    r.tangent_action_MPa[i] = a * (H[i] - slope * F[i]) + b * (dQ[i] + work[i] + slope * Q[i]) +
                              dc * B[i] + c * dB[i];
  }
  r.energy_density_MPa = p.c10_MPa * (I1 - 3) + p.c01_MPa * (I2 - 3) + .5 * p.bulk_MPa * (J - 1) * (J - 1);
  return finite(r.stress_MPa, 9) && finite(r.tangent_action_MPa, 9) && finite(r.energy_density_MPa);
}

MFEM_HOST_DEVICE inline real_t trace(const real_t *value) { return value[0] + value[1] + value[2]; }

MFEM_HOST_DEVICE inline bool maxwell(const Maxwell &p, const MaxwellBranch *branches, int count, real_t dt,
                                    const real_t *strain, const real_t *direction, const real_t *old,
                                    real_t *trial, Result<6> &r) {
  if (!finite(dt) || dt < 0 || !finite(p.bulk_MPa) || p.bulk_MPa <= 0 ||
      !finite(p.equilibrium_shear_MPa) || p.equilibrium_shear_MPa < 0 || !finite(strain, 6) ||
      !finite(direction, 6) || !finite(old, 6 * (1 + count)))
    return false;
  const real_t t = trace(strain), d = trace(direction);
  real_t increment[6], dev_direction[6];
  for (int i = 0; i < 6; ++i)
    increment[i] = strain[i] - old[i];
  const real_t increment_mean = trace(increment) / 3;
  for (int i = 0; i < 6; ++i) {
    trial[i] = strain[i];
    const real_t dev = strain[i] - (i < 3 ? t / 3 : 0);
    dev_direction[i] = direction[i] - (i < 3 ? d / 3 : 0);
    if (i < 3)
      increment[i] -= increment_mean;
    r.stress_MPa[i] = 2 * dev * p.equilibrium_shear_MPa + (i < 3 ? p.bulk_MPa * t : 0);
    r.tangent_action_MPa[i] = 2 * dev_direction[i] * p.equilibrium_shear_MPa + (i < 3 ? p.bulk_MPa * d : 0);
  }
  for (int j = 0; j < count; ++j) {
    const auto &branch = branches[j];
    if (!finite(branch.shear_MPa) || branch.shear_MPa <= 0 ||
        !finite(branch.relaxation_s) || branch.relaxation_s <= 0)
      return false;
    const real_t ratio = dt / branch.relaxation_s, decay = ::exp(-ratio);
    real_t ramp = 1;
    if (ratio > 0) {
      const real_t relaxed = -::expm1(-ratio);
      ramp = ratio < 1 ? relaxed / ratio : relaxed * (branch.relaxation_s / dt);
    }
    for (int i = 0; i < 6; ++i) {
      const int row = 6 * (1 + j) + i;
      trial[row] = decay * old[row] + branch.shear_MPa * (2 * ramp * increment[i]);
      r.stress_MPa[i] += trial[row];
      r.tangent_action_MPa[i] += branch.shear_MPa * (2 * ramp * dev_direction[i]);
    }
  }
  return finite(trial, 6 * (1 + count)) && finite(r.stress_MPa, 6) && finite(r.tangent_action_MPa, 6);
}

MFEM_HOST_DEVICE inline void deviator(const real_t *strain, real_t twice_G, real_t *stress) {
  const real_t d1 = strain[1] - strain[0], d2 = strain[2] - strain[0], mean = d1 / 3 + d2 / 3;
  stress[0] = -mean * twice_G;
  stress[1] = (d1 - mean) * twice_G;
  stress[2] = (d2 - mean) * twice_G;
  for (int i = 3; i < 6; ++i)
    stress[i] = strain[i] * twice_G;
}

MFEM_HOST_DEVICE inline bool norton(const Norton &p, real_t dt, const real_t *strain, const real_t *direction,
                                    const real_t *old, real_t *trial, Result<6> &r) {
  if (!finite(dt) || dt < 0 || !finite(strain, 6) || !finite(direction, 6) || !finite(old, 6) ||
      !finite(p.young_MPa) || p.young_MPa <= 0 || !finite(p.poisson) || p.poisson <= -1 || p.poisson >= .5 ||
      !finite(p.rate_per_s) || p.rate_per_s < 0 || !finite(p.reference_MPa) || p.reference_MPa <= 0 ||
      !finite(p.exponent) || p.exponent <= 0)
    return false;
  const real_t twice_G = p.young_MPa / (1 + p.poisson);
  const real_t lambda = twice_G * (p.poisson / (1 - 2 * p.poisson)), radial_modulus = 1.5 * twice_G;
  if (!finite(radial_modulus) || radial_modulus <= 0 || !finite(lambda))
    return false;
  real_t elastic[6], s[6], ds[6];
  for (int i = 0; i < 6; ++i)
    elastic[i] = strain[i] - old[i];
  deviator(elastic, twice_G, s);
  deviator(direction, twice_G, ds);
  const real_t q = ::hypot(::sqrt(1.5) * ::hypot(::hypot(s[0], s[1]), s[2]),
                           ::sqrt(3.) * ::hypot(::hypot(s[3], s[4]), s[5]));
  if (!finite(q))
    return false;
  real_t removed = 0, radius = 1, slope = 1, dq = 0;
  if (dt > 0 && p.rate_per_s > 0) {
    const real_t log_scale = ::log(radial_modulus) + ::log(dt) + ::log(p.rate_per_s);
    if (q > 0) {
      const real_t log_ratio = ::log(q) - ::log(p.reference_MPa), log_prefactor = log_scale - ::log(q);
      real_t low = 0, high = ::exp(::fmin(0., log_prefactor + p.exponent * log_ratio));
      for (int j = 0; j < 64; ++j) {
        const real_t f = low + .5 * (high - low);
        if (f == low || f == high)
          break;
        if (::log(f) - log_prefactor < p.exponent * (log_ratio + ::log1p(-f)))
          low = f;
        else
          high = f;
      }
      removed = low + .5 * (high - low);
      radius = 1 - removed;
      // Implicit derivative of q_end + 3G dt A (q_end/q_ref)^n = q_trial.
      slope = radius / (radius + p.exponent * removed);
      for (int i = 0; i < 6; ++i)
        dq += (i < 3 ? 1.5 : 3.) * (s[i] / q) * ds[i];
    } else if (p.exponent <= 1) {
      const real_t a = log_scale - ::log(p.reference_MPa);
      const real_t reciprocal = ::exp(-::fabs(a));
      const real_t ratio = (a <= 0 ? 1 : reciprocal) / (1 + reciprocal);
      // At zero deviatoric stress the tangent is the limiting radial slope.
      radius = p.exponent == 1 ? ratio : 0;
      slope = radius;
    }
  }
  const real_t pressure_increment = (lambda + twice_G / 3) * trace(direction);
  for (int i = 0; i < 6; ++i) {
    trial[i] = old[i] + removed * (s[i] / twice_G);
    r.stress_MPa[i] = twice_G * elastic[i] + (i < 3 ? lambda * trace(elastic) : 0) - removed * s[i];
    const real_t radial_direction = q > 0 ? (s[i] / q) * dq : 0;
    r.tangent_action_MPa[i] = radius * ds[i] + (i < 3 ? pressure_increment : 0) +
                              (slope - radius) * radial_direction;
  }
  return finite(trial, 6) && finite(r.stress_MPa, 6) && finite(r.tangent_action_MPa, 6);
}

inline void check_batch(int count, int stride, bool buffers_valid) {
  if (count < 0 || count > std::numeric_limits<int>::max() / stride || (count > 0 && !buffers_valid))
    throw std::invalid_argument("Rheology batch requires valid device-accessible point buffers and distinct state storage");
}
} // namespace detail

// Point-major storage. Deformation gradients are column-major within each point.
// A failed point has valid=0. Discard the batch before committing any trial state.
inline void evaluate_mooney(int count, const MooneyRivlin *parameters, const real_t *F, const real_t *direction,
                            MooneyResult *results) {
  detail::check_batch(count, 9, parameters && F && direction && results);
  mfem::forall(count, [=] MFEM_HOST_DEVICE(int i) {
    results[i].valid = detail::mooney(parameters[i], F + 9 * i, direction + 9 * i, results[i]);
  });
}

// Each point has the same branch count. State is previous strain followed by
// six overstress components per branch, in [xx, yy, zz, xy, xz, yz] order.
inline void evaluate_maxwell(int count, int branch_count, const Maxwell *parameters, const MaxwellBranch *branches,
                             real_t dt_s, const real_t *strain, const real_t *direction,
                             const real_t *accepted, real_t *trial, Result<6> *results) {
  if (branch_count < 0 || branch_count >= std::numeric_limits<int>::max() / 6)
    throw std::invalid_argument("Invalid Maxwell branch count");
  const int stride = 6 * (1 + branch_count);
  detail::check_batch(count, stride, parameters && (branch_count == 0 || branches) && strain && direction &&
                                      accepted && trial && accepted != trial && results);
  mfem::forall(count, [=] MFEM_HOST_DEVICE(int i) {
    const auto *point_branches = branch_count == 0 ? nullptr : branches + branch_count * i;
    results[i].valid = detail::maxwell(parameters[i], point_branches, branch_count, dt_s, strain + 6 * i,
                                      direction + 6 * i, accepted + stride * i, trial + stride * i, results[i]);
  });
}

// Each Norton point stores six accepted or trial creep strain components.
inline void evaluate_norton(int count, const Norton *parameters, real_t dt_s, const real_t *strain,
                            const real_t *direction, const real_t *accepted, real_t *trial, Result<6> *results) {
  detail::check_batch(count, 6, parameters && strain && direction && accepted && trial && accepted != trial && results);
  mfem::forall(count, [=] MFEM_HOST_DEVICE(int i) {
    results[i].valid = detail::norton(parameters[i], dt_s, strain + 6 * i, direction + 6 * i,
                                     accepted + 6 * i, trial + 6 * i, results[i]);
  });
}
} // namespace rheology_device
