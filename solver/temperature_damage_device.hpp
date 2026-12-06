// SPDX-License-Identifier: MIT
#pragma once

#include "crack_band_damage.hpp"
#include "material_table.hpp"

#include <mfem.hpp>
#include <general/forall.hpp>

namespace temperature_damage_device {

struct Query { double temperature_K, rate_per_s; };
struct TableResult { double value; int valid; };

struct DamageResult {
  double stress_MPa, tangent_MPa, damage, stored_energy_MPa, dissipated_energy_MPa;
  int valid;
};

// The table view and queries must be accessible on the active MFEM backend.
inline void evaluate_table(int count, material_table::View table, const Query *queries, TableResult *results) {
  if (count < 0 || (count > 0 && (!queries || !results || !table.temperatures || !table.rates ||
                                  !table.values || table.temperature_count == 0 || table.rate_count == 0)))
    throw std::invalid_argument("Temperature/rate batch requires a validated table and query/result buffers");
  mfem::forall(count, [=] MFEM_HOST_DEVICE(int i) {
    const auto &query = queries[i];
    if (!material_table::View::valid_coordinate(query.temperature_K) ||
        !material_table::View::valid_coordinate(query.rate_per_s)) {
      results[i] = {0, 0};
      return;
    }
    results[i] = {table.lookup(query.temperature_K, query.rate_per_s), 1};
  });
}

// Coefficients come from the CPU material constructor. History is one maximum
// tensile strain per point. Inspect all statuses before promoting trial.
inline void evaluate_damage(int count, const crack_band_damage::Coefficients *coefficients,
                            const double *strain, const double *accepted, double *trial, DamageResult *results) {
  if (count < 0 || (count > 0 && (!coefficients || !strain || !accepted || !trial || accepted == trial || !results)))
    throw std::invalid_argument("Crack-band batch requires distinct accepted and trial buffers");
  mfem::forall(count, [=] MFEM_HOST_DEVICE(int i) {
    if (!crack_band_damage::valid_input(strain[i], accepted[i])) {
      results[i].valid = 0;
      return;
    }
    const auto r = crack_band_damage::update(coefficients[i], strain[i], accepted[i]);
    if (!crack_band_damage::finite_response(r)) {
      results[i].valid = 0;
      return;
    }
    trial[i] = r.state.max_tensile_strain;
    results[i] = {r.stress_MPa, r.tangent_MPa, r.damage, r.stored_energy_MPa, r.dissipated_energy_MPa, 1};
  });
}
} // namespace temperature_damage_device
