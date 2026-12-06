// SPDX-License-Identifier: MIT
#pragma once

#include <general/forall.hpp>
#include <linalg/kernels.hpp>
#include <limits>
#include <stdexcept>

namespace finite_strain_j2::device {

using mfem::real_t;
inline constexpr int state_components = 7;

struct Parameters {
  real_t shear_MPa, bulk_MPa, yield_MPa, hardening_MPa;
};

struct Result {
  real_t kirchhoff_MPa[6];
  real_t first_piola_action_MPa[9];
  real_t elastic_energy_MPa, hardening_energy_MPa, dissipated_energy_MPa;
  int valid;
};

namespace detail {
using mfem::kernels::CalcEigenvalues;
using mfem::kernels::CalcInverse;
using mfem::kernels::Det;
using mfem::kernels::Mult;
using mfem::kernels::MultABt;
using mfem::kernels::MultAtB;

MFEM_HOST_DEVICE inline bool finite(real_t x) {
#if defined(__CUDA_ARCH__)
  return ::isfinite(x);
#else
  return std::isfinite(x);
#endif
}

MFEM_HOST_DEVICE inline bool finite(const real_t *values, int count) {
  for (int i = 0; i < count; ++i)
    if (!finite(values[i]))
      return false;
  return true;
}

MFEM_HOST_DEVICE inline void pack_symmetric(const real_t *matrix, real_t *packed) {
  packed[0] = matrix[0];
  packed[1] = matrix[4];
  packed[2] = matrix[8];
  packed[3] = matrix[3];
  packed[4] = matrix[6];
  packed[5] = matrix[7];
}

MFEM_HOST_DEVICE inline void reconstruct(const real_t *axes, const real_t *diagonal, real_t *matrix) {
  real_t scaled[9];
  for (int j = 0; j < 3; ++j)
    for (int i = 0; i < 3; ++i)
      scaled[i + 3 * j] = axes[i + 3 * j] * diagonal[j];
  MultABt(3, 3, 3, scaled, axes, matrix);
}

MFEM_HOST_DEVICE inline real_t log_difference(real_t a, real_t b) {
  const real_t low = a < b ? a : b, high = a < b ? b : a, gap = high - low;
  if (gap == 0)
    return 1 / low;
  return (gap <= low ? ::log1p(gap / low) : ::log(high) - ::log(low)) / gap;
}

MFEM_HOST_DEVICE inline bool update(const Parameters &p, const real_t *F, const real_t *dF,
                                    const real_t *accepted, real_t *trial, Result &out) {
  const real_t J = Det<3>(F), alpha = accepted[6];
  const real_t G = p.shear_MPa, K = p.bulk_MPa, H = p.hardening_MPa;
  const real_t return_modulus = 3 * G + H;
  if (!finite(F, 9) || !finite(dF, 9) || !finite(accepted, state_components) ||
      !finite(J) || J <= 0 || alpha < 0 || G <= 0 || K <= 0 || !finite(K) ||
      p.yield_MPa <= 0 || !finite(p.yield_MPa) || H < 0 || !finite(return_modulus))
    return false;
  const real_t metric[9] = {accepted[0], accepted[3], accepted[4], accepted[3], accepted[1],
                            accepted[5], accepted[4], accepted[5], accepted[2]};
  const real_t det_metric = Det<3>(metric);
  if (metric[0] <= 0 || metric[0] * metric[4] - metric[3] * metric[3] <= 0 ||
      !finite(det_metric) || ::fabs(det_metric - 1) > 1e-10)
    return false;
  real_t F_metric[9], b[9], axes[9], eigenvalues[3], logarithmic[3];
  Mult(3, 3, 3, F, metric, F_metric);
  MultABt(3, 3, 3, F_metric, F, b);
  if (!finite(b, 9))
    return false;
  CalcEigenvalues<3>(b, eigenvalues, axes);
  for (int i = 0; i < 3; ++i) {
    if (!finite(eigenvalues[i]) || eigenvalues[i] <= 0)
      return false;
    logarithmic[i] = 0.5 * ::log(eigenvalues[i]);
  }
  const real_t trace = logarithmic[0] + logarithmic[1] + logarithmic[2], pressure = K * trace;
  real_t deviator[3];
  for (int i = 0; i < 3; ++i)
    deviator[i] = 2 * G * (logarithmic[i] - trace / 3);
  const real_t q = ::sqrt(1.5) * ::hypot(::hypot(deviator[0], deviator[1]), deviator[2]);
  const real_t yield = p.yield_MPa + H * alpha;
  if (!finite(q) || !finite(yield) || !finite(pressure))
    return false;
  const bool plastic = q > yield;
  const real_t increment = plastic ? (q - yield) / return_modulus : 0;
  const real_t radius = plastic ? yield + H * increment : q;
  const real_t direction_scale = plastic ? radius / q : 1;
  real_t principal_stress[3], inverse_F[9], tau[9];
  for (int i = 0; i < 3; ++i)
    principal_stress[i] = pressure + direction_scale * deviator[i];
  reconstruct(axes, principal_stress, tau);
  CalcInverse<3>(F, inverse_F);
  pack_symmetric(tau, out.kirchhoff_MPa);

  // Differentiate (1/2) log(b) with a fixed trial basis, then the principal
  // return and the first Piola pullback. The history is frozen throughout.
  real_t work[9], rotated[9], local[9], dlog[9];
  MultABt(3, 3, 3, F_metric, dF, work);
  Mult(3, 3, 3, work, axes, rotated);
  MultAtB(3, 3, 3, axes, rotated, local);
  for (int j = 0; j < 3; ++j)
    for (int i = 0; i < 3; ++i)
      dlog[i + 3 * j] = 0.5 * (local[i + 3 * j] + local[j + 3 * i]) *
                        log_difference(eigenvalues[i], eigenvalues[j]);
  const real_t dtrace = dlog[0] + dlog[4] + dlog[8];
  real_t dq = 0;
  for (int i = 0; i < 9; ++i) {
    const real_t ds = 2 * G * (dlog[i] - (i % 4 == 0 ? dtrace / 3 : 0));
    local[i] = direction_scale * ds;
    if (plastic && i % 4 == 0)
      dq += 1.5 * (deviator[i / 4] / q) * ds;
  }
  for (int i = 0; i < 3; ++i) {
    local[4 * i] += K * dtrace;
    if (plastic)
      local[4 * i] += (deviator[i] / q) * (H / return_modulus - direction_scale) * dq;
  }
  real_t d_tau[9], P[9];
  Mult(3, 3, 3, axes, local, work);
  MultABt(3, 3, 3, work, axes, d_tau);
  MultABt(3, 3, 3, tau, inverse_F, P);
  MultABt(3, 3, 3, P, dF, work);
  for (int i = 0; i < 9; ++i)
    d_tau[i] -= work[i];
  MultABt(3, 3, 3, d_tau, inverse_F, out.first_piola_action_MPa);
  const real_t next_alpha = alpha + increment;
  out.elastic_energy_MPa = 0.5 * pressure * trace + (radius / G) * radius / 6;
  out.hardening_energy_MPa = 0.5 * H * next_alpha * next_alpha;
  out.dissipated_energy_MPa = p.yield_MPa * next_alpha;
  if (!finite(out.kirchhoff_MPa, 6) || !finite(out.first_piola_action_MPa, 9) ||
      !finite(out.elastic_energy_MPa) || !finite(out.hardening_energy_MPa) || !finite(out.dissipated_energy_MPa))
    return false;

  if (plastic) {
    real_t elastic_eigenvalues[3];
    for (int i = 0; i < 3; ++i)
      elastic_eigenvalues[i] = ::exp(2 * (logarithmic[i] - 1.5 * (deviator[i] / q) * increment));
    Mult(3, 3, 3, inverse_F, axes, work);
    reconstruct(work, elastic_eigenvalues, local);
    const real_t det = Det<3>(local);
    if (!finite(det) || ::fabs(det - 1) > 1e-10)
      return false;
    const real_t scale = ::cbrt(det);
    pack_symmetric(local, trial);
    for (int i = 0; i < 6; ++i)
      trial[i] /= scale;
    trial[6] = next_alpha;
  } else {
    for (int i = 0; i < state_components; ++i)
      trial[i] = accepted[i];
  }
  return true;
}
} // namespace detail

// Device-resident point-major buffers. F and dF are column-major per point.
// Accepted and trial must be distinct. Check every status before committing.
inline void evaluate_batch(int count, const Parameters *parameters, const real_t *F, const real_t *dF,
                           const real_t *accepted, real_t *trial, Result *results) {
  if (count < 0 || count > std::numeric_limits<int>::max() / 9 ||
      (count > 0 && (!parameters || !F || !dF || !accepted || !trial || !results || accepted == trial)))
    throw std::invalid_argument("Finite-strain J2 batch requires valid distinct state buffers");
  mfem::forall(count, [=] MFEM_HOST_DEVICE(int i) {
    auto &out = results[i];
    out.valid = detail::update(parameters[i], F + 9 * i, dF + 9 * i, accepted + state_components * i,
                               trial + state_components * i, out);
  });
}
} // namespace finite_strain_j2::device
