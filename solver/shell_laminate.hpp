// SPDX-License-Identifier: MIT
#pragma once

#include "shell_kinematics.hpp"

#include <vector>

namespace shell_kinematics {

struct Ply {
  double thickness_mm, angle_rad;
  double E1_MPa, E2_MPa, nu12, G12_MPa, G13_MPa, G23_MPa;
};

// Plies are ordered along the positive shell normal. Positive angles rotate
// the shell x axis toward y to obtain the material 1 axis.
class Laminate {
public:
  Laminate(const std::vector<Ply> &plies, double offset_mm, double shear_factor = 5. / 6)
      : stiffness_(8) {
    if (plies.empty() || !std::isfinite(offset_mm) || !positive(shear_factor))
      throw std::invalid_argument("Laminate requires plies, a finite offset and a positive finite shear factor");
    double total = 0;
    for (const auto &ply : plies) {
      if (!positive(ply.thickness_mm))
        throw std::invalid_argument("Laminate ply thickness must be positive and finite");
      total += ply.thickness_mm;
    }
    double bottom = offset_mm - .5 * total;
    stiffness_ = 0.;
    layers_.reserve(plies.size());
    for (const auto &ply : plies) {
      const double t = ply.thickness_mm, top = bottom + t, center = bottom + .5 * t;
      if (!std::isfinite(top) || !(top > bottom))
        throw std::invalid_argument("Laminate interfaces are out of range");
      layers_.emplace_back(ply, bottom);
      const auto &layer = layers_.back();
      mfem::DenseMatrix QT(3), Qbar(3);
      mfem::Mult(layer.Q, layer.T, QT);
      mfem::MultAtB(layer.T, QT, Qbar);
      const double moments[] = {t, t * center, t * (center * center + t * t / 12)};
      for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
              stiffness_(3 * a + i, 3 * b + j) += moments[a + b] * Qbar(i, j);

      const double c = std::cos(ply.angle_rad), s = std::sin(ply.angle_rad);
      const double shear[2][2] = {
          {c * c * ply.G13_MPa + s * s * ply.G23_MPa, c * s * (ply.G13_MPa - ply.G23_MPa)},
          {c * s * (ply.G13_MPa - ply.G23_MPa), s * s * ply.G13_MPa + c * c * ply.G23_MPa}};
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
          stiffness_(6 + i, 6 + j) += t * shear_factor * shear[i][j];
      bottom = top;
    }
    if (stiffness_.CheckFinite() != 0)
      throw std::invalid_argument("Laminate section stiffness is out of range");
  }

  const mfem::DenseMatrix &stiffness() const { return stiffness_; }

  // In-plane ply stresses (sigma_11, sigma_22, tau_12), in MPa. A fraction
  // of 0 or 1 samples the selected ply's side of an interface.
  std::array<double, 3> ply_stress(std::size_t ply, double fraction, const mfem::Vector &generalized) const {
    if (ply >= layers_.size() || !(fraction >= 0 && fraction <= 1) ||
        generalized.Size() != 8 || generalized.CheckFinite() != 0)
      throw std::invalid_argument("Ply recovery requires a valid ply, thickness fraction and generalized strain");
    const auto &layer = layers_[ply];
    const double z = layer.bottom + fraction * layer.thickness;
    mfem::Vector shell_strain(3), material_strain(3), stress(3);
    for (int i = 0; i < 3; ++i)
      shell_strain[i] = generalized[i] + z * generalized[3 + i];
    layer.T.Mult(shell_strain, material_strain);
    layer.Q.Mult(material_strain, stress);
    if (stress.CheckFinite() != 0)
      throw std::invalid_argument("Ply stress is out of range");
    return {stress[0], stress[1], stress[2]};
  }

private:
  static bool positive(double x) { return std::isfinite(x) && x > 0; }

  struct Layer {
    Layer(const Ply &ply, double z) : bottom(z), thickness(ply.thickness_mm), Q(3), T(3) {
      if (!positive(ply.E1_MPa) || !positive(ply.E2_MPa) || !positive(ply.G12_MPa) ||
          !positive(ply.G13_MPa) || !positive(ply.G23_MPa) || !std::isfinite(ply.angle_rad))
        throw std::invalid_argument("Ply requires positive finite moduli and a finite angle");
      const double nu21 = ply.nu12 * (ply.E2_MPa / ply.E1_MPa);
      const double denominator = 1 - ply.nu12 * nu21;
      if (!positive(denominator))
        throw std::invalid_argument("Ply plane-stress compliance must be positive definite");
      Q = 0.;
      Q(0, 0) = ply.E1_MPa / denominator;
      Q(1, 1) = ply.E2_MPa / denominator;
      Q(0, 1) = Q(1, 0) = ply.nu12 * Q(1, 1);
      Q(2, 2) = ply.G12_MPa;

      // Transform engineering strains from shell axes to material axes.
      const double c = std::cos(ply.angle_rad), s = std::sin(ply.angle_rad);
      T(0, 0) = T(1, 1) = c * c;
      T(0, 1) = T(1, 0) = s * s;
      T(2, 2) = c * c - s * s;
      T(0, 2) = c * s;
      T(1, 2) = -c * s;
      T(2, 0) = -2 * c * s;
      T(2, 1) = 2 * c * s;
    }

    double bottom, thickness;
    mfem::DenseMatrix Q, T;
  };

  std::vector<Layer> layers_;
  mfem::DenseMatrix stiffness_;
};

} // namespace shell_kinematics
