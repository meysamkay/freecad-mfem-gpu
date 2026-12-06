// SPDX-License-Identifier: MIT
#pragma once

#include "linear_isotropic.hpp"

#include <variant>

namespace linear_elastic {

using linear_isotropic::SymmetricTensor;
using Vector = std::array<double, 3>;
using Axes = std::array<Vector, 3>;
// Maps engineering strain [exx, eyy, ezz, 2exy, 2exz, 2eyz] to tensor stress.
using Stiffness = std::array<SymmetricTensor, 6>;

namespace detail {

inline Axes transform(const Axes &tensor, const Axes &axes) {
  Axes result{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
          result[i][j] += axes[i][a] * tensor[a][b] * axes[j][b];
  return result;
}

inline SymmetricTensor contract(const Stiffness &stiffness, SymmetricTensor strain) {
  for (int i = 3; i < 6; ++i)
    strain[i] *= 2.0;
  SymmetricTensor stress{};
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      stress[i] += stiffness[i][j] * strain[j];
  return stress;
}

} // namespace detail

// Axes are the material basis vectors expressed in global coordinates, one axis per row.
inline Stiffness orthotropic_stiffness(const Vector &young, const Vector &poisson,
                                       const Vector &shear, const Axes &axes) {
  constexpr double axes_tolerance = 1e-10;
  Axes transpose{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      transpose[j][i] = axes[i][j];
      double dot = 0.0;
      for (int k = 0; k < 3; ++k)
        dot += axes[i][k] * axes[j][k];
      if (!(std::abs(dot - (i == j ? 1.0 : 0.0)) <= axes_tolerance))
        throw std::runtime_error("material axes must be orthonormal");
    }
  const auto &[a, b, c] = axes;
  const double handedness = a[0] * (b[1] * c[2] - b[2] * c[1]) +
                            a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
  if (handedness <= 0.0)
    throw std::runtime_error("material axes must be right-handed");

  Vector root_young;
  for (int i = 0; i < 3; ++i) {
    if (!std::isfinite(young[i]) || young[i] <= 0.0 || !std::isfinite(shear[i]) || shear[i] <= 0.0)
      throw std::runtime_error("orthotropic Young's and shear moduli must be finite and positive");
    root_young[i] = std::sqrt(young[i]);
  }
  // Normalize the normal compliance by sqrt(E_i E_j). Reciprocity follows from symmetry.
  const double x = -poisson[0] * (root_young[1] / root_young[0]);
  const double y = -poisson[1] * (root_young[2] / root_young[0]);
  const double z = -poisson[2] * (root_young[2] / root_young[1]);
  const double det = 1.0 + 2.0 * x * y * z - x * x - y * y - z * z;
  if (!(std::abs(x) < 1.0 && std::abs(y) < 1.0 && std::abs(z) < 1.0 && det > 0.0))
    throw std::runtime_error("orthotropic normal compliance must be positive definite");
  const Axes cofactors{{{1.0 - z * z, y * z - x, x * z - y},
                        {y * z - x, 1.0 - y * y, x * y - z},
                        {x * z - y, x * y - z, 1.0 - x * x}}};
  Stiffness local{};
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j)
      local[i][j] = (cofactors[i][j] / det * root_young[i]) * root_young[j];
    local[i + 3][i + 3] = shear[i];
  }

  constexpr int rows[] = {0, 1, 2, 0, 0, 1};
  constexpr int cols[] = {0, 1, 2, 1, 2, 2};
  Stiffness global{};
  for (int j = 0; j < 6; ++j) {
    const int row = rows[j], col = cols[j];
    Axes unit_strain{};
    unit_strain[row][col] = unit_strain[col][row] = j < 3 ? 1.0 : 0.5;
    const auto e = detail::transform(unit_strain, axes);
    const auto s = detail::contract(local, {e[0][0], e[1][1], e[2][2], e[0][1], e[0][2], e[1][2]});
    const auto world = detail::transform(
        {{{s[0], s[3], s[4]}, {s[3], s[1], s[5]}, {s[4], s[5], s[2]}}}, transpose);
    for (int i = 0; i < 6; ++i) {
      global[i][j] = world[rows[i]][cols[i]];
      if (!std::isfinite(global[i][j]))
        throw std::runtime_error("orthotropic stiffness is out of range");
    }
  }
  // Restore exact symmetry lost to roundoff during the tensor rotation.
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < i; ++j)
      global[i][j] = global[j][i] = 0.5 * global[i][j] + 0.5 * global[j][i];
  return global;
}

class Material {
public:
  Material(linear_isotropic::Material isotropic)
      : law_(isotropic), density_(isotropic.density_kg_per_m3()) {}

  Material(const Stiffness &orthotropic, std::optional<double> density)
      : law_(orthotropic), density_(density) {
    if (density_ && (!std::isfinite(*density_) || *density_ < 0.0))
      throw std::runtime_error("density_kg_per_m3 must be finite and nonnegative");
  }

  const linear_isotropic::Material *isotropic() const {
    return std::get_if<linear_isotropic::Material>(&law_);
  }

  std::optional<double> density_kg_per_m3() const { return density_; }

  SymmetricTensor stress(const SymmetricTensor &strain) const {
    if (const auto *material = isotropic())
      return material->stress(strain);
    return detail::contract(std::get<Stiffness>(law_), strain);
  }

  Stiffness stiffness() const {
    if (!isotropic())
      return std::get<Stiffness>(law_);
    const double lambda = isotropic()->first_lame_parameter();
    const double mu = isotropic()->shear_modulus();
    Stiffness result{};
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j)
        result[i][j] = lambda + (i == j ? 2.0 * mu : 0.0);
      result[i + 3][i + 3] = mu;
    }
    return result;
  }

private:
  std::variant<linear_isotropic::Material, Stiffness> law_;
  std::optional<double> density_;
};

} // namespace linear_elastic
