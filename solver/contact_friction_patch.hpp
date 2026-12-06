// SPDX-License-Identifier: MIT
#pragma once

#include "contact_friction_linearization.hpp"
#include "linear_solver.hpp"

namespace contact_search {

struct FrictionPatch {
  FrictionPointParameters contact;
  double reference_gap_mm;
  FrictionDofs support_N_per_mm;
};

struct FrictionPatchState {
  FrictionDofs displacement_mm{};
  TangentialHistory history{};
};

struct FrictionPatchSolution {
  FrictionPatchState state;
  FrictionPointResponse contact;
  int iterations;
};

namespace friction_detail {

class PatchOperator : public mfem::Operator {
public:
  PatchOperator(const FrictionPatch &patch, const FrictionPatchState &committed)
      : mfem::Operator(3), patch_(patch), committed_(committed), gradient_(3) {}

  FrictionPointResponse contact(const mfem::Vector &x) const {
    return evaluate_friction_point(patch_.contact, committed_.history, patch_.reference_gap_mm + x[0],
                                  {x[1] - committed_.displacement_mm[1], x[2] - committed_.displacement_mm[2]});
  }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    const auto response = contact(x);
    for (int i = 0; i < 3; ++i)
      y[i] = patch_.support_N_per_mm[i] * x[i] + response.residual_N[i];
  }

  mfem::Operator &GetGradient(const mfem::Vector &x) const override {
    const auto response = contact(x);
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j)
        gradient_(i, j) = response.tangent_N_per_mm[i][j];
      gradient_(i, i) += patch_.support_N_per_mm[i];
    }
    return gradient_;
  }

private:
  const FrictionPatch &patch_;
  const FrictionPatchState &committed_;
  mutable mfem::DenseMatrix gradient_;
};

} // namespace friction_detail

// Solve the three coupled equilibrium equations in the supplied fixed frame.
// A failed solve leaves the committed increment and friction history intact.
inline FrictionPatchSolution solve_friction_patch(const FrictionPatch &patch,
                                                  const FrictionPatchState &committed,
                                                  const FrictionDofs &load_N) {
  mfem::Vector x(3), load(3);
  for (int i = 0; i < 3; ++i) {
    if (!std::isfinite(load_N[i]) || !std::isfinite(committed.displacement_mm[i]) ||
        !std::isfinite(patch.support_N_per_mm[i]) || patch.support_N_per_mm[i] <= 0)
      throw std::runtime_error("friction patch requires finite load and displacement, and positive finite supports");
    x[i] = committed.displacement_mm[i];
    load[i] = load_N[i];
  }
  friction_detail::PatchOperator op(patch, committed);
  auto linear = linear_solve::make_solver(linear_solve::Method::gmres);
  linear->SetRelTol(1e-13);
  linear->SetAbsTol(1e-14);
  linear->SetMaxIter(12);
  linear->SetPrintLevel(-1);
  mfem::NewtonSolver newton;
  newton.iterative_mode = true;
  newton.SetSolver(*linear);
  newton.SetOperator(op);
  newton.SetRelTol(1e-12);
  newton.SetAbsTol(1e-12);
  newton.SetMaxIter(25);
  newton.SetPrintLevel(-1);
  newton.Mult(load, x);
  if (!newton.GetConverged())
    throw std::runtime_error("coupled friction patch did not converge");
  const auto response = op.contact(x);
  return {{{x[0], x[1], x[2]}, response.friction.history}, response, newton.GetNumIterations()};
}

} // namespace contact_search
