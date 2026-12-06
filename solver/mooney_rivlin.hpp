// SPDX-License-Identifier: MIT
#pragma once

#include <cmath>
#include <stdexcept>
#include <utility>

#include <mfem.hpp>

namespace mooney_rivlin {

struct Response {
  mfem::DenseMatrix first_piola_MPa;
  double energy_density_MPa; // Energy per unit reference volume.
};

class Material {
public:
  Material(double c10_MPa, double c01_MPa, double bulk_modulus_MPa)
      : c10_(c10_MPa), c01_(c01_MPa), bulk_(bulk_modulus_MPa) {
    const double shear = 2 * (c10_ + c01_);
    if (!std::isfinite(c10_) || !std::isfinite(c01_) || !std::isfinite(shear) || shear <= 0 ||
        !std::isfinite(bulk_) || bulk_ <= 0)
      throw std::invalid_argument("Mooney-Rivlin requires finite coefficients and positive initial shear and bulk moduli");
  }

  // W = C10 (I1bar - 3) + C01 (I2bar - 3) + K/2 (J - 1)^2.
  // Hyperelastic response depends only on the current deformation gradient.
  Response evaluate(const mfem::DenseMatrix &F) const {
    const auto k = kinematics(F);
    const double volume = k.J - 1;
    const double energy = c10_ * (k.I1 - 3) + c01_ * (k.I2 - 3) + .5 * bulk_ * volume * volume;
    mfem::DenseMatrix P(F);
    P *= 2 * c10_ * k.scale;
    P.Add(-2 * c01_ / k.scale, k.inverse_product);
    P.Add(inverse_factor(k), k.inverse_transpose);
    if (!std::isfinite(energy) || P.CheckFinite() != 0)
      throw std::runtime_error("Mooney-Rivlin energy or first Piola stress is out of range");
    return {std::move(P), energy};
  }

  // Exact directional derivative of the first Piola stress with respect to F.
  mfem::DenseMatrix first_piola_tangent_action(const mfem::DenseMatrix &F,
                                               const mfem::DenseMatrix &direction) const {
    validate_matrix(direction, "Mooney-Rivlin requires a finite 3x3 tangent direction");
    const auto k = kinematics(F);
    const auto &B = k.inverse_transpose;
    const double relative_volume = contraction(B, direction);
    const double log_scale_slope = (2.0 / 3) * relative_volume;

    // dB = -B dF^T B and Q = B (B^T B).
    mfem::DenseMatrix work(3), dB(3), dmetric(3), dQ(3);
    mfem::MultABt(B, direction, work);
    mfem::Mult(work, B, dB);
    dB *= -1;
    mfem::MultAtB(B, dB, dmetric);
    work.Transpose(dmetric);
    dmetric += work;
    mfem::Mult(B, dmetric, dQ);
    mfem::Mult(dB, k.inverse_metric, work);
    dQ += work;

    const double dI1 = 2 * k.scale * contraction(F, direction) - log_scale_slope * k.I1;
    const double dI2 = 2 / k.scale * contraction(B, dB) + log_scale_slope * k.I2;
    const double d_factor = bulk_ * (2 * k.J - 1) * k.J * relative_volume +
                            (2.0 / 3) * (c01_ * dI2 - c10_ * dI1);
    mfem::DenseMatrix action(direction);
    action *= 2 * c10_ * k.scale;
    action.Add(-2 * c10_ * k.scale * log_scale_slope, F);
    action.Add(-2 * c01_ / k.scale, dQ);
    action.Add(-2 * c01_ / k.scale * log_scale_slope, k.inverse_product);
    action.Add(d_factor, B);
    action.Add(inverse_factor(k), dB);
    if (action.CheckFinite() != 0)
      throw std::runtime_error("Mooney-Rivlin first Piola tangent is out of range");
    return action;
  }

private:
  struct Kinematics {
    double J, scale, I1, I2;
    mfem::DenseMatrix inverse_transpose{3}, inverse_metric{3}, inverse_product{3};
  };

  static void validate_matrix(const mfem::DenseMatrix &matrix, const char *message) {
    if (matrix.Height() != 3 || matrix.Width() != 3 || matrix.CheckFinite() != 0)
      throw std::invalid_argument(message);
  }

  static double contraction(const mfem::DenseMatrix &a, const mfem::DenseMatrix &b) {
    double result = 0;
    for (int j = 0; j < 3; ++j)
      for (int i = 0; i < 3; ++i)
        result += a(i, j) * b(i, j);
    return result;
  }

  static Kinematics kinematics(const mfem::DenseMatrix &F) {
    validate_matrix(F, "Mooney-Rivlin requires a finite 3x3 deformation gradient");
    Kinematics k;
    k.J = F.Det();
    if (!std::isfinite(k.J) || k.J <= 0)
      throw std::invalid_argument("Mooney-Rivlin requires positive det F");
    const double root = std::cbrt(k.J);
    k.scale = 1 / (root * root);
    auto &B = k.inverse_transpose;
    mfem::CalcInverseTranspose(F, B);
    // The second invariant of the unit-determinant metric equals the
    // squared norm of the isochoric inverse transpose.
    k.I1 = k.scale * contraction(F, F);
    k.I2 = contraction(B, B) / k.scale;
    mfem::MultAtB(B, B, k.inverse_metric);
    mfem::Mult(B, k.inverse_metric, k.inverse_product);
    return k;
  }

  double inverse_factor(const Kinematics &k) const {
    return bulk_ * k.J * (k.J - 1) + (2.0 / 3) * (c01_ * k.I2 - c10_ * k.I1);
  }

  const double c10_, c01_, bulk_;
};

} // namespace mooney_rivlin
