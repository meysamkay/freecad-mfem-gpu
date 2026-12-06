// SPDX-License-Identifier: MIT
#pragma once

#include "rayleigh_damping.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mfem.hpp>
#include <stdexcept>

namespace modal {

// The physical signal is Re[(real + i imag) exp(i omega t)].
struct Phasor {
  mfem::Vector real, imag;
};

namespace detail {

// Solve a caller-assembled real block in place.
inline Phasor solve_phasor_block(mfem::DenseMatrix &dynamic, const Phasor &load) {
  const int n = load.real.Size(), size = dynamic.Height();
  if (dynamic.CheckFinite() != 0)
    throw std::invalid_argument("Harmonic dynamic stiffness is out of range");
  mfem::Vector state(size);
  auto *values = state.HostWrite();
  std::copy_n(load.real.HostRead(), n, values);
  std::copy_n(load.imag.HostRead(), n, values + n);
  mfem::Array<int> pivots(size);
  mfem::LUFactors lu(dynamic.Data(), pivots.GetData());
  if (!lu.Factor(size))
    throw std::runtime_error("Singular harmonic dynamic stiffness");
  lu.Solve(size, 1, values);
  if (state.CheckFinite() != 0)
    throw std::runtime_error("Harmonic response is out of range");
  Phasor response{mfem::Vector(n), mfem::Vector(n)};
  std::copy_n(state.HostRead(), n, response.real.HostWrite());
  std::copy_n(state.HostRead() + n, n, response.imag.HostWrite());
  return response;
}

} // namespace detail

// Dense CPU steady-state response on the free DOFs. K, M and the load
// use the same coordinates. The real block solves (K - w² M + iw C) u = f
// with C = alpha M + beta K.
inline Phasor harmonic_response(const mfem::DenseMatrix &K, const mfem::DenseMatrix &M,
                                RayleighDamping damping, double omega_rad_per_s, const Phasor &load) {
  const int n = K.Height();
  const auto nonnegative = [](double value) { return std::isfinite(value) && value >= 0; };
  if (n <= 0 || n > std::sqrt(std::numeric_limits<int>::max()) / 2 ||
      K.Width() != n || M.Height() != n || M.Width() != n ||
      load.real.Size() != n || load.imag.Size() != n || !nonnegative(omega_rad_per_s) ||
      !nonnegative(damping.mass_per_s) || !nonnegative(damping.stiffness_s) ||
      K.CheckFinite() != 0 || M.CheckFinite() != 0 || load.real.CheckFinite() != 0 || load.imag.CheckFinite() != 0)
    throw std::invalid_argument("Harmonic response requires matching finite operators and load, nonnegative frequency and damping");

  const double omega = omega_rad_per_s, omega2 = omega * omega;
  const int size = 2 * n;
  mfem::DenseMatrix dynamic(size);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      const double stiffness = K(i, j), mass = M(i, j);
      const double a = stiffness - omega2 * mass;
      const double b = omega * (damping.mass_per_s * mass + damping.stiffness_s * stiffness);
      dynamic(i, j) = dynamic(n + i, n + j) = a;
      dynamic(i, n + j) = -b;
      dynamic(n + i, j) = b;
    }
  return detail::solve_phasor_block(dynamic, load);
}

} // namespace modal
