// SPDX-License-Identifier: MIT
#pragma once

#include "checkpoint.hpp"
#include "implicit_time_step.hpp"

namespace transient {

struct AcceptedStep {
  int step;
  State state;
};

inline checkpoint::json snapshot(int step, double dt, const State &state) {
  const auto field = [&](const mfem::Vector &v) {
    if (v.Size() != state.displacement.Size() || v.Size() == 0 || v.CheckFinite() != 0)
      throw std::invalid_argument("Invalid transient checkpoint field");
    const auto *data = v.HostRead();
    return std::vector<double>(data, data + v.Size());
  };
  const double time = step * dt;
  if (step < 0 || !(dt > 0.) || !std::isfinite(dt) || !std::isfinite(time))
    throw std::invalid_argument("Invalid transient checkpoint time");
  return {{"step", step}, {"time_s", time}, {"displacement_mm", field(state.displacement)},
          {"velocity_mm_per_s", field(state.velocity)}, {"acceleration_mm_per_s2", field(state.acceleration)}};
}

// The model fingerprint must bind the operators, load law, scheme and
// initial conditions. A fixed time increment is checked separately.
inline void save_transient(const std::filesystem::path &path, const std::string &model_hash,
                           double dt, const AcceptedStep &accepted) {
  auto saved = snapshot(accepted.step, dt, accepted.state);
  saved["transient_checkpoint_version"] = 1;
  saved["model_hash"] = model_hash;
  saved["dt_s"] = dt;
  checkpoint::write(path, saved);
}

inline AcceptedStep load_transient(const std::filesystem::path &path, const std::string &model_hash,
                                   double dt, int dofs) {
  std::ifstream file(path);
  if (!file)
    throw std::runtime_error("Cannot open transient checkpoint");
  const auto saved = checkpoint::json::parse(file);
  const auto &step = saved.at("step");
  if (saved.at("transient_checkpoint_version") != 1 || saved.at("model_hash") != model_hash ||
      !(dt > 0.) || !std::isfinite(dt) || saved.at("dt_s") != dt ||
      !job_reader::is_nonnegative_integer(step) || step.get<std::uint64_t>() > std::numeric_limits<int>::max())
    throw std::runtime_error("Transient checkpoint identity or time step does not match");
  const int count = step.get<int>();
  if (!std::isfinite(count * dt) || saved.at("time_s") != count * dt)
    throw std::runtime_error("Transient checkpoint timestamp does not match its accepted step");
  const auto field = [&](const char *key) {
    const auto &entries = saved.at(key);
    if (dofs <= 0 || !entries.is_array() || entries.size() != static_cast<std::size_t>(dofs))
      throw std::runtime_error("Invalid transient checkpoint field size");
    mfem::Vector result(dofs);
    auto *data = result.HostWrite();
    for (int i = 0; i < dofs; ++i) {
      if (!entries[i].is_number() || !std::isfinite(entries[i].get<double>()))
        throw std::runtime_error("Invalid transient checkpoint field value");
      data[i] = entries[i].get<double>();
    }
    return result;
  };
  return {count, {field("displacement_mm"), field("velocity_mm_per_s"), field("acceleration_mm_per_s2")}};
}

} // namespace transient
