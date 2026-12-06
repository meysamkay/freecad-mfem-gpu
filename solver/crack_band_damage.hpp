// SPDX-License-Identifier: MIT
#pragma once

#include "material_point_numeric.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace crack_band_damage {

struct State {
  double max_tensile_strain = 0;
};

struct Response {
  double stress_MPa, tangent_MPa, damage;
  double stored_energy_MPa, dissipated_energy_MPa; // N mm per mm^3.
  State state;
};

// Validated by Material on the host and copied by value to material batches.
struct Coefficients {
  double young, strength, onset, energy_density, softening_width;
};

MFEM_MATERIAL_HD inline bool valid_input(double strain, double history) {
  return material_point_numeric::finite(strain) && material_point_numeric::finite(history) && history >= 0;
}

// Uniaxial tensile damage with a linear envelope, secant unloading and
// elastic compression. The ramp area times the band length equals G_f.
MFEM_MATERIAL_HD inline Response update(const Coefficients &c, double strain, double history) {
  const double kappa = history > strain ? history : strain;
  const double fraction = (kappa - c.onset) / c.softening_width;
  const double progress = kappa <= c.onset ? 0 : (fraction < 1 ? fraction : 1);
  const double degraded = (kappa > c.onset) ? (c.strength / kappa) * (1 - progress) : c.young;
  const double secant = degraded < c.young ? degraded : c.young;
  const double stiffness = strain < 0 ? c.young : secant;
  const double stress = stiffness * strain;
  const bool loading = strain > history && kappa >= c.onset && progress < 1;
  const double tangent = loading ? -c.strength / c.softening_width : stiffness;
  // Integral(sigma depsilon) - sigma*kappa/2 grows linearly from zero
  // to G_f / h on the envelope. Unloading leaves it unchanged.
  return {stress, tangent, 1 - secant / c.young, (0.5 * stress) * strain, c.energy_density * progress, {kappa}};
}

MFEM_MATERIAL_HD inline bool finite_response(const Response &response) {
  return material_point_numeric::finite(response.stress_MPa) &&
         material_point_numeric::finite(response.stored_energy_MPa);
}

class Material {
public:
  Material(double young_MPa, double strength_MPa, double fracture_energy_N_per_mm, double length_mm)
      : coefficients_{young_MPa, strength_MPa, 0, 0, 0} {
    if (!positive(young_MPa) || !positive(strength_MPa) || !positive(fracture_energy_N_per_mm) || !positive(length_mm))
      throw std::invalid_argument("Crack-band damage requires positive finite modulus, strength, fracture energy and length");
    auto &c = coefficients_;
    c.onset = c.strength / c.young;
    c.energy_density = fracture_energy_N_per_mm / length_mm;
    c.softening_width = 2 * (c.energy_density / c.strength) - c.onset;
    if (!positive(c.onset) || !positive(c.energy_density) || !positive(c.softening_width) ||
        !positive(c.strength / c.softening_width))
      throw std::invalid_argument("Crack-band length and parameters must permit finite softening beyond peak strain");
  }

  Coefficients coefficients() const { return coefficients_; }

  Response evaluate(double strain, const State &committed) const {
    if (!valid_input(strain, committed.max_tensile_strain))
      throw std::invalid_argument("Crack-band damage requires finite strain and nonnegative finite tensile history");
    const auto response = update(coefficients_, strain, committed.max_tensile_strain);
    if (!finite_response(response))
      throw std::runtime_error("Crack-band damage stress or stored energy is out of range");
    return response;
  }

private:
  static bool positive(double value) { return std::isfinite(value) && value > 0; }

  Coefficients coefficients_;
};

} // namespace crack_band_damage
