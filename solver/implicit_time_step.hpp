// SPDX-License-Identifier: MIT
#pragma once

#include "rayleigh_damping.hpp"

#include <cmath>
#include <limits>
#include <mfem.hpp>
#include <stdexcept>

namespace transient {

struct State {
  mfem::Vector displacement, velocity, acceleration;
};

namespace detail {

inline mfem::DenseMatrix damping_matrix(const mfem::DenseMatrix &M, const mfem::DenseMatrix &K,
                                        modal::RayleighDamping damping) {
  const int n = M.Height();
  const auto nonnegative = [](double value) { return std::isfinite(value) && value >= 0.; };
  if (n <= 0 || n > std::sqrt(std::numeric_limits<int>::max()) ||
      M.Width() != n || K.Height() != n || K.Width() != n ||
      M.CheckFinite() != 0 || K.CheckFinite() != 0 ||
      !nonnegative(damping.mass_per_s) || !nonnegative(damping.stiffness_s))
    throw std::invalid_argument("Transient Rayleigh damping requires matching finite operators and nonnegative coefficients");
  mfem::DenseMatrix C(M);
  C *= damping.mass_per_s;
  C.Add(damping.stiffness_s, K);
  if (C.CheckFinite() != 0)
    throw std::invalid_argument("Transient damping matrix is out of range");
  return C;
}

inline void solve_acceleration(mfem::DenseMatrix &matrix, mfem::Vector &rhs, const char *singular) {
  if (matrix.CheckFinite() != 0 || rhs.CheckFinite() != 0)
    throw std::runtime_error("Implicit acceleration system is out of range");
  const int n = rhs.Size();
  mfem::Array<int> pivots(n);
  mfem::LUFactors lu(matrix.Data(), pivots.GetData());
  if (!lu.Factor(n))
    throw std::runtime_error(singular);
  lu.Solve(n, 1, rhs.HostReadWrite());
  if (rhs.CheckFinite() != 0)
    throw std::runtime_error("Implicit acceleration is out of range");
}

} // namespace detail

// Restore equilibrium at the starting time using M a = f - C v - K u.
inline State initialize(const mfem::DenseMatrix &M, const mfem::DenseMatrix &K, modal::RayleighDamping damping,
                        const mfem::Vector &u, const mfem::Vector &v, const mfem::Vector &force) {
  const int n = M.Height();
  if (u.Size() != n || v.Size() != n || force.Size() != n ||
      u.CheckFinite() != 0 || v.CheckFinite() != 0 || force.CheckFinite() != 0)
    throw std::invalid_argument("Transient initial displacement, velocity and force must match the mass operator");
  const auto C = detail::damping_matrix(M, K, damping);
  State state{u, v, force};
  mfem::Vector term(n);
  K.Mult(u, term);
  state.acceleration -= term;
  C.Mult(v, term);
  state.acceleration -= term;
  mfem::DenseMatrix mass(M);
  detail::solve_acceleration(mass, state.acceleration, "Singular transient initial mass");
  return state;
}

class ImplicitScheme {
public:
  static ImplicitScheme newmark() { return {0., 0., .25, .5}; }

  static ImplicitScheme generalized_alpha(double spectral_radius) {
    if (!(spectral_radius >= 0. && spectral_radius <= 1.))
      throw std::invalid_argument("Generalized-alpha spectral radius must be in [0, 1]");
    const double alpha_m = (2 * spectral_radius - 1) / (1 + spectral_radius);
    const double alpha_f = spectral_radius / (1 + spectral_radius);
    const double gap = alpha_f - alpha_m;
    return {alpha_m, alpha_f, .25 * (1 + gap) * (1 + gap), .5 + gap};
  }

  // Linear free vibration on the constrained DOFs. The caller supplies an
  // accepted state with consistent acceleration at the start of the history.
  // Each step solves the weighted equilibrium for the next acceleration.
  State advance(const mfem::DenseMatrix &M, const mfem::DenseMatrix &K, double dt,
                const State &accepted) const {
    return advance_impl(M, K, dt, accepted, nullptr, detail::solve_acceleration);
  }

  // Supply force samples at the beginning and end of the step. Generalized-alpha
  // weights them like displacement and velocity. Newmark uses the end sample.
  State advance(const mfem::DenseMatrix &M, const mfem::DenseMatrix &K, double dt, const State &accepted,
                modal::RayleighDamping damping, const mfem::Vector &force_begin,
                const mfem::Vector &force_end) const {
    return advance(M, K, dt, accepted, damping, force_begin, force_end, detail::solve_acceleration);
  }

  // The injected backend overwrites the effective RHS with acceleration.
  template <typename Solve>
  State advance(const mfem::DenseMatrix &M, const mfem::DenseMatrix &K, double dt, const State &accepted,
                modal::RayleighDamping damping, const mfem::Vector &force_begin,
                const mfem::Vector &force_end, const Solve &solve) const {
    const int n = M.Height();
    if (force_begin.Size() != n || force_end.Size() != n ||
        force_begin.CheckFinite() != 0 || force_end.CheckFinite() != 0)
      throw std::invalid_argument("Transient force samples must be finite and match the mass operator");
    const auto C = detail::damping_matrix(M, K, damping);
    const StepForcing forcing{C, force_begin, force_end};
    return advance_impl(M, K, dt, accepted, &forcing, solve);
  }

private:
  struct StepForcing {
    const mfem::DenseMatrix &C;
    const mfem::Vector &begin, &end;
  };

  template <typename Solve>
  State advance_impl(const mfem::DenseMatrix &M, const mfem::DenseMatrix &K, double dt,
                     const State &accepted, const StepForcing *forcing, const Solve &solve) const {
    const int n = accepted.displacement.Size();
    if (n <= 0 || n > std::sqrt(std::numeric_limits<int>::max()) ||
        M.Height() != n || M.Width() != n || K.Height() != n || K.Width() != n ||
        accepted.velocity.Size() != n || accepted.acceleration.Size() != n ||
        !std::isfinite(dt) || dt <= 0. || M.CheckFinite() != 0 || K.CheckFinite() != 0 ||
        accepted.displacement.CheckFinite() != 0 || accepted.velocity.CheckFinite() != 0 ||
        accepted.acceleration.CheckFinite() != 0)
      throw std::invalid_argument("Implicit time step requires finite matching operators, state and positive time step");

    const double dt2 = dt * dt;
    if (!(dt2 > 0.) || !std::isfinite(dt2))
      throw std::invalid_argument("Implicit time step is out of range");
    const auto &u = accepted.displacement, &v = accepted.velocity, &a = accepted.acceleration;
    State next{u, v, mfem::Vector(n)};
    next.displacement.Add(dt, v);
    next.displacement.Add((.5 - beta_) * dt2, a);
    next.velocity.Add((1 - gamma_) * dt, a);

    mfem::Vector weighted_displacement(next.displacement), inertia(n);
    weighted_displacement *= 1 - alpha_f_;
    weighted_displacement.Add(alpha_f_, u);
    K.Mult(weighted_displacement, next.acceleration);
    M.Mult(a, inertia);
    next.acceleration.Add(alpha_m_, inertia);
    next.acceleration.Neg();
    mfem::DenseMatrix effective(M);
    effective *= 1 - alpha_m_;
    effective.Add((1 - alpha_f_) * beta_ * dt2, K);
    if (forcing) {
      mfem::Vector weighted_velocity(next.velocity);
      weighted_velocity *= 1 - alpha_f_;
      weighted_velocity.Add(alpha_f_, v);
      forcing->C.Mult(weighted_velocity, inertia);
      next.acceleration -= inertia;
      next.acceleration.Add(alpha_f_, forcing->begin);
      next.acceleration.Add(1 - alpha_f_, forcing->end);
      effective.Add((1 - alpha_f_) * gamma_ * dt, forcing->C);
    }
    solve(effective, next.acceleration, "Singular implicit time step effective system");
    next.displacement.Add(beta_ * dt2, next.acceleration);
    next.velocity.Add(gamma_ * dt, next.acceleration);
    if (next.displacement.CheckFinite() != 0 || next.velocity.CheckFinite() != 0 ||
        next.acceleration.CheckFinite() != 0)
      throw std::runtime_error("Implicit time step produced a nonfinite trial state");
    return next;
  }

  ImplicitScheme(double alpha_m, double alpha_f, double beta, double gamma)
      : alpha_m_(alpha_m), alpha_f_(alpha_f), beta_(beta), gamma_(gamma) {}

  double alpha_m_, alpha_f_, beta_, gamma_;
};

} // namespace transient
