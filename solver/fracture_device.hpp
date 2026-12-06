// SPDX-License-Identifier: MIT
#pragma once

#include "cohesive_traction.hpp"
#include "crack_growth.hpp"

#include <mfem.hpp>
#include <general/forall.hpp>

namespace fracture_device {

struct OpeningQuery {
  double opening_mm, max_opening_mm;
};

struct OpeningResult {
  double traction_MPa, tangent_MPa_per_mm, damage;
  double stored_energy_N_per_mm, dissipated_energy_N_per_mm, max_opening_mm;
  bool valid;
};

struct GrowthQuery {
  fracture::CrackTip committed;
  fracture::StressIntensity intensity;
};

struct GrowthResult {
  fracture::CrackAdvance value;
  fracture::detail::GrowthStatus status;
};

// Inputs and outputs belong to the active backend. Kernels write independent
// trials and statuses. A caller can promote the trials after every status passes.
inline void evaluate_opening(int count, cohesive::Coefficients law, const OpeningQuery *inputs,
                             OpeningResult *outputs) {
  mfem::forall(count, [=] MFEM_HOST_DEVICE(int i) {
    const auto &query = inputs[i];
    const cohesive::State committed{query.max_opening_mm};
    OpeningResult result{};
    if (cohesive::valid_input(query.opening_mm, committed)) {
      const auto value = cohesive::update(law, query.opening_mm, committed);
      result = {value.traction_MPa,
                value.tangent_MPa_per_mm,
                value.damage,
                value.stored_energy_N_per_mm,
                value.dissipated_energy_N_per_mm,
                value.trial.max_opening_mm,
                cohesive::finite_response(value)};
    }
    outputs[i] = result;
  });
}

inline void evaluate_growth(int count, double toughness, double step, const GrowthQuery *inputs,
                            GrowthResult *outputs) {
  mfem::forall(count, [=] MFEM_HOST_DEVICE(int i) {
    const auto &query = inputs[i];
    GrowthResult result{};
    result.status = fracture::detail::try_advance(query.committed, query.intensity, toughness, step,
                                                  result.value);
    outputs[i] = result;
  });
}

} // namespace fracture_device
