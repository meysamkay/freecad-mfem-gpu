// SPDX-License-Identifier: MIT
#pragma once

#include "small_strain_j2.hpp"

#include <algorithm>
#include <mfem.hpp>

namespace finite_strain_j2 {

using linear_isotropic::SymmetricTensor;

// Reference-configuration inverse plastic metric Fp^-1 Fp^-T, packed in
// [xx, yy, zz, xy, xz, yz] order. The virgin metric is the identity.
struct State {
  SymmetricTensor inverse_plastic_metric{1, 1, 1, 0, 0, 0};
  double equivalent_plastic_strain = 0;
};

struct Response {
  SymmetricTensor kirchhoff_stress_MPa;
  State state;
};

namespace detail {
inline mfem::DenseMatrix tensor_matrix(const SymmetricTensor &tensor) {
  mfem::DenseMatrix matrix(3);
  for (int i = 0; i < 3; ++i)
    matrix(i, i) = tensor[i];
  matrix(0, 1) = matrix(1, 0) = tensor[3];
  matrix(0, 2) = matrix(2, 0) = tensor[4];
  matrix(1, 2) = matrix(2, 1) = tensor[5];
  return matrix;
}

inline SymmetricTensor spectral_tensor(const mfem::DenseMatrix &axes, const SymmetricTensor &diagonal) {
  SymmetricTensor tensor{};
  for (int a = 0; a < 3; ++a) {
    const double x = axes(0, a), y = axes(1, a), z = axes(2, a), value = diagonal[a];
    tensor[0] += value * x * x;
    tensor[1] += value * y * y;
    tensor[2] += value * z * z;
    tensor[3] += value * x * y;
    tensor[4] += value * x * z;
    tensor[5] += value * y * z;
  }
  return tensor;
}

// Divided difference of log, including the limit at coincident stretches.
inline double log_divided_difference(double a, double b) {
  const double low = std::min(a, b), high = std::max(a, b), gap = high - low;
  if (gap == 0)
    return 1 / low;
  return (gap <= low ? std::log1p(gap / low) : std::log(high) - std::log(low)) / gap;
}
} // namespace detail

class Material {
public:
  Material(double young_modulus_MPa, double poisson_ratio, double initial_yield_MPa, double hardening_MPa)
      : principal_return_(young_modulus_MPa, poisson_ratio, initial_yield_MPa, hardening_MPa) {}

  // Multiplicative J2 with quadratic Hencky elasticity and isotropic hardening.
  // The deformation gradient maps reference vectors to spatial vectors.
  Response evaluate(const mfem::DenseMatrix &F, const State &committed) const {
    const auto trial = elastic_trial(F, committed);
    const auto returned = principal_return_.evaluate(trial.logarithmic_strain, {{}, committed.equivalent_plastic_strain});
    Response result{detail::spectral_tensor(trial.axes, returned.stress_MPa), committed};
    if (!std::all_of(result.kirchhoff_stress_MPa.begin(), result.kirchhoff_stress_MPa.end(),
                     [](double value) { return std::isfinite(value); }))
      throw std::runtime_error("Finite-strain J2 spatial stress is out of range");
    const auto &increment = returned.state.plastic_strain;
    if (increment == SymmetricTensor{})
      return result;

    // Exponentiate the returned principal elastic strains and pull the metric
    // back to reference coordinates. Plastic flow has zero logarithmic trace.
    SymmetricTensor elastic_eigenvalues{};
    for (int i = 0; i < 3; ++i)
      elastic_eigenvalues[i] = std::exp(2 * (trial.logarithmic_strain[i] - increment[i]));
    mfem::DenseMatrix inverse_F(3), reference_axes(3);
    mfem::CalcInverse(F, inverse_F);
    mfem::Mult(inverse_F, trial.axes, reference_axes);
    auto updated = detail::spectral_tensor(reference_axes, elastic_eigenvalues);
    const double det_updated = detail::tensor_matrix(updated).Det();
    if (!std::isfinite(det_updated) || std::abs(det_updated - 1) > 1e-10)
      throw std::runtime_error("Finite-strain J2 plastic update lost unit determinant");
    const double scale = std::cbrt(det_updated);
    for (auto &value : updated)
      value /= scale;
    result.state = {updated, returned.state.equivalent_plastic_strain};
    return result;
  }

  // Directional derivative of P = tau F^-T with the accepted state held fixed.
  mfem::DenseMatrix first_piola_tangent_action(const mfem::DenseMatrix &F, const State &committed,
                                               const mfem::DenseMatrix &direction) const {
    if (direction.Height() != 3 || direction.Width() != 3 || direction.CheckFinite() != 0)
      throw std::invalid_argument("Finite-strain J2 requires a finite 3x3 tangent direction");
    const auto trial = elastic_trial(F, committed);
    const small_strain_j2::State principal_state{{}, committed.equivalent_plastic_strain};

    // Differentiate b_e, then use the Frechet derivative of (1/2) log(b_e)
    // in the fixed trial eigenbasis. This also captures changes in the axes.
    mfem::DenseMatrix half_db(3), work(3), local(3);
    mfem::MultABt(trial.F_metric, direction, half_db);
    mfem::Mult(half_db, trial.axes, work);
    mfem::MultAtB(trial.axes, work, local);
    const auto log_entry = [&](int i, int j) {
      return 0.5 * (local(i, j) + local(j, i)) *
             detail::log_divided_difference(trial.eigenvalues[i], trial.eigenvalues[j]);
    };
    const SymmetricTensor strain_direction{log_entry(0, 0), log_entry(1, 1), log_entry(2, 2),
                                            log_entry(0, 1), log_entry(0, 2), log_entry(1, 2)};
    const auto local_stress = principal_return_.tangent_action(trial.logarithmic_strain, principal_state,
                                                               strain_direction);
    mfem::DenseMatrix stress_direction(3);
    mfem::Mult(trial.axes, detail::tensor_matrix(local_stress), work);
    mfem::MultABt(work, trial.axes, stress_direction);

    const auto stress = principal_return_.evaluate(trial.logarithmic_strain, principal_state).stress_MPa;
    const auto tau = detail::tensor_matrix(detail::spectral_tensor(trial.axes, stress));
    mfem::DenseMatrix inverse_F(3), P(3), action(3);
    mfem::CalcInverse(F, inverse_F);
    mfem::MultABt(tau, inverse_F, P);
    // dP = (d tau - P dF^T) F^-T.
    mfem::MultABt(P, direction, work);
    stress_direction -= work;
    mfem::MultABt(stress_direction, inverse_F, action);
    if (action.CheckFinite() != 0)
      throw std::runtime_error("Finite-strain J2 first Piola tangent is out of range");
    return action;
  }

private:
  struct Trial {
    mfem::DenseMatrix F_metric{3}, axes{3};
    std::array<mfem::real_t, 3> eigenvalues;
    SymmetricTensor logarithmic_strain{};
  };

  static Trial elastic_trial(const mfem::DenseMatrix &F, const State &committed) {
    if (F.Height() != 3 || F.Width() != 3 || F.CheckFinite() != 0)
      throw std::invalid_argument("Finite-strain J2 requires a finite 3x3 deformation gradient");
    const double J = F.Det();
    if (!std::isfinite(J) || J <= 0)
      throw std::invalid_argument("Finite-strain J2 requires positive det F");
    const auto metric = detail::tensor_matrix(committed.inverse_plastic_metric);
    const double determinant = metric.Det();
    const double minor = metric(0, 0) * metric(1, 1) - metric(0, 1) * metric(0, 1);
    if (metric.CheckFinite() != 0 || metric(0, 0) <= 0 || !std::isfinite(minor) || minor <= 0 ||
        !std::isfinite(determinant) || std::abs(determinant - 1) > 1e-10)
      throw std::invalid_argument("Finite-strain J2 requires a positive-definite unit-determinant plastic metric");

    // Trial elastic left Cauchy-Green tensor b_e = F C_p^-1 F^T.
    Trial trial;
    mfem::DenseMatrix elastic_metric(3);
    mfem::Mult(F, metric, trial.F_metric);
    mfem::MultABt(trial.F_metric, F, elastic_metric);
    if (elastic_metric.CheckFinite() != 0)
      throw std::runtime_error("Finite-strain J2 trial elastic metric is out of range");
    elastic_metric.CalcEigenvalues(trial.eigenvalues.data(), trial.axes.Data());
    for (int i = 0; i < 3; ++i) {
      if (!std::isfinite(trial.eigenvalues[i]) || trial.eigenvalues[i] <= 0)
        throw std::runtime_error("Finite-strain J2 trial elastic stretches must be positive");
      trial.logarithmic_strain[i] = 0.5 * std::log(trial.eigenvalues[i]);
    }
    return trial;
  }

  small_strain_j2::Material principal_return_;
};
} // namespace finite_strain_j2
