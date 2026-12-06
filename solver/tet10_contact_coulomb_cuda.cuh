// SPDX-License-Identifier: MIT
#pragma once

#include "contact_coulomb_batch_cuda.cuh"
#include "tet10_curved_contact.hpp"

namespace tet10::curved_contact {

class CudaCoulombAssembly final : public CoulombAssembly {
public:
  std::vector<FrictionResult> run(const std::vector<FrictionSample> &samples) override {
    const auto batch = batch_.run(samples.size(), [&](int i, auto &input, auto &committed) {
      const auto &point = samples[i];
      input = {{point.area_mm2, point.penalty, point.stiffness, point.coefficient}, point.effective_gap_mm,
               {point.increment[0], point.increment[1]}};
      const auto &slip = point.transported;
      committed = {{slip.elastic_slip_mm[0], slip.elastic_slip_mm[1]}, slip.accumulated_slip_mm};
    });
    std::vector<FrictionResult> result;
    result.reserve(samples.size());
    for (std::size_t i = 0; i < samples.size(); ++i) {
      const auto &trial = batch.history[i];
      const auto &force = batch.forces[i].slave_force_N.xyz;
      result.push_back({{{trial.elastic_slip_mm[0], trial.elastic_slip_mm[1]}, trial.accumulated_slip_mm},
                        {force[1], force[2]}});
    }
    return result;
  }

private:
  contact_search::device::CoulombBatch batch_;
};

} // namespace tet10::curved_contact
