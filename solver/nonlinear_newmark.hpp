// SPDX-License-Identifier: MIT
#pragma once

#include "implicit_time_step.hpp"
#include "material_point_state.hpp"
#include "newton_cutback.hpp"

namespace transient {

// Undamped Newmark average acceleration with endpoint equilibrium. Evaluate
// assembles the internal (including contact) force and its displacement
// tangent from the supplied accepted material state and writes a trial state.
// A failed Newton solve changes neither the kinematic nor material state.
template <typename Evaluate>
void advance_nonlinear_newmark(const mfem::DenseMatrix &M, double dt, const mfem::Vector &end_force,
                               State &accepted, material_state::State &material, const Evaluate &evaluate,
                               int max_updates = 16, double residual_tolerance_N = 1e-9) {
  const int n = accepted.displacement.Size();
  const double dt2 = dt * dt, acceleration_scale = 4 / dt2;
  if (n <= 0 || n > std::sqrt(std::numeric_limits<int>::max()) ||
      M.Height() != n || M.Width() != n || end_force.Size() != n ||
      accepted.velocity.Size() != n || accepted.acceleration.Size() != n ||
      !std::isfinite(dt) || dt <= 0. || !std::isfinite(dt2) ||
      !std::isfinite(acceleration_scale) || max_updates < 0 ||
      !std::isfinite(residual_tolerance_N) || residual_tolerance_N <= 0. ||
      M.CheckFinite() != 0 || end_force.CheckFinite() != 0 ||
      accepted.displacement.CheckFinite() != 0 || accepted.velocity.CheckFinite() != 0 ||
      accepted.acceleration.CheckFinite() != 0)
    throw std::invalid_argument("Nonlinear transient step requires matching finite state, load and controls");

  mfem::Vector predictor(accepted.displacement);
  predictor.Add(dt, accepted.velocity);
  predictor.Add(.25 * dt2, accepted.acceleration);
  State next{predictor, accepted.velocity, mfem::Vector(n)};
  mfem::Vector residual(n), inertia(n), correction(n);
  mfem::DenseMatrix tangent(n);
  material.advance([&](material_state::State::Trial &trial) {
    const auto committed = material.accepted(false);
    const auto evaluate_next = [&] {
      trial.reset();
      residual = 0.;
      tangent = 0.;
      if (next.displacement.CheckFinite() != 0)
        throw nonlinear::NewtonFailure(nonlinear::NewtonFailureKind::residual, "Nonfinite transient displacement");
      evaluate(next.displacement, committed, trial, residual, tangent);
      next.acceleration = next.displacement;
      next.acceleration -= predictor;
      next.acceleration *= acceleration_scale;
      M.Mult(next.acceleration, inertia);
      residual += inertia;
      residual -= end_force;
      if (residual.CheckFinite() != 0 || next.acceleration.CheckFinite() != 0)
        throw nonlinear::NewtonFailure(nonlinear::NewtonFailureKind::residual, "Nonfinite transient residual");
      return residual.Normlinf();
    };
    double norm = evaluate_next();
    for (int update = 0; ; ++update) {
      if (norm <= residual_tolerance_N) {
        next.velocity.Add(.5 * dt, accepted.acceleration);
        next.velocity.Add(.5 * dt, next.acceleration);
        if (next.velocity.CheckFinite() != 0)
          throw nonlinear::NewtonFailure(nonlinear::NewtonFailureKind::residual, "Nonfinite transient velocity");
        return;
      }
      if (update == max_updates)
        throw nonlinear::NewtonFailure(nonlinear::NewtonFailureKind::iteration_limit,
                                       "Transient Newton iteration limit reached");
      tangent.Add(acceleration_scale, M);
      correction = residual;
      correction.Neg();
      try {
        detail::solve_acceleration(tangent, correction, "Singular transient Newton system");
      } catch (const std::runtime_error &) {
        throw nonlinear::NewtonFailure(nonlinear::NewtonFailureKind::linear_solve, "Transient Newton solve failed");
      }
      const mfem::Vector previous(next.displacement);
      bool reduced = false;
      for (double scale = 1.; scale >= 1. / 1024; scale *= .5) {
        next.displacement = previous;
        next.displacement.Add(scale, correction);
        const double candidate = evaluate_next();
        if (candidate < norm) {
          norm = candidate;
          reduced = true;
          break;
        }
      }
      if (!reduced)
        throw nonlinear::NewtonFailure(nonlinear::NewtonFailureKind::line_search,
                                       "Transient line search did not reduce the residual");
    }
  });
  accepted.displacement.Swap(next.displacement);
  accepted.velocity.Swap(next.velocity);
  accepted.acceleration.Swap(next.acceleration);
}

} // namespace transient
