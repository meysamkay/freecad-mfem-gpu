// SPDX-License-Identifier: MIT
#pragma once

#include "load_steps.hpp"

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <mfem.hpp>
#include <unistd.h>

namespace checkpoint {
using job_reader::json;
inline constexpr int snapshot_version = 2;

inline std::string hash(const json &value) {
  const auto bytes = value.dump();
  mfem::Hasher hasher;
  hasher.init();
  hasher.append(reinterpret_cast<const std::uint8_t *>(bytes.data()), bytes.size());
  // Pad the last block explicitly. JSON encodes NUL bytes as escapes.
  const std::uint8_t padding[16]{};
  hasher.append(padding, (16 - bytes.size() % 16) % 16);
  hasher.finalize();
  constexpr char hex[] = "0123456789abcdef";
  std::string result;
  result.reserve(32);
  for (const auto word : hasher.data)
    for (int shift = 60; shift >= 0; shift -= 4)
      result.push_back(hex[(word >> shift) & 15]);
  return result;
}

struct Fingerprint {
  std::string mesh_hash, model_hash;

  explicit Fingerprint(json job) {
    mesh_hash = hash({{"nodes", job.at("nodes")}, {"elements", job.at("elements")}});
    job.erase("device");
    if (job.contains("solver") && job["solver"].is_object()) {
      job["solver"].erase("verify_tangent");
      if (job["solver"].empty())
        job.erase("solver");
    }
    model_hash = hash(job);
  }

  std::string id(int accepted) const { return model_hash + ":" + std::to_string(accepted); }

  json metadata(int accepted, double factor) const {
    return {{"checkpoint_version", snapshot_version},
            {"checkpoint_id", id(accepted)},
            {"mesh_hash", mesh_hash},
            {"model_hash", model_hash},
            {"accepted_increments", accepted},
            {"load_factor", factor}};
  }
};

inline void write(const std::filesystem::path &path, const json &metadata) {
  const auto bytes = metadata.dump(2) + '\n';
  std::string temporary = path.string() + ".tmp.XXXXXX";
  const int fd = ::mkstemp(temporary.data());
  if (fd < 0)
    throw std::runtime_error("Cannot create temporary checkpoint for " + path.string());
  auto *file = ::fdopen(fd, "wb");
  if (!file) {
    ::close(fd);
    ::unlink(temporary.c_str());
    throw std::runtime_error("Cannot open temporary checkpoint for " + path.string());
  }
  const bool written = std::fwrite(bytes.data(), 1, bytes.size(), file) == bytes.size() &&
                       std::fflush(file) == 0 && ::fsync(fd) == 0;
  const bool closed = std::fclose(file) == 0;
  std::error_code error;
  if (written && closed) {
    std::filesystem::rename(temporary, path, error);
    if (!error)
      return;
  }
  ::unlink(temporary.c_str());
  throw std::runtime_error("Cannot replace checkpoint " + path.string() +
                           (error ? ": " + error.message() : ": write failed"));
}

inline json validate(const std::filesystem::path &path, const Fingerprint &fingerprint,
                     const std::vector<load_steps::Increment> &schedule) {
  std::ifstream source(path);
  if (!source)
    throw std::runtime_error("Cannot open checkpoint " + path.string());
  const auto stored = json::parse(source);
  if (stored.at("checkpoint_version") != 1 && stored.at("checkpoint_version") != snapshot_version)
    throw std::runtime_error("Unsupported checkpoint version");
  if (stored.at("mesh_hash") != fingerprint.mesh_hash)
    throw std::runtime_error("Checkpoint mesh hash does not match the job");
  if (stored.at("model_hash") != fingerprint.model_hash)
    throw std::runtime_error("Checkpoint model hash does not match the job");
  const auto &count = stored.at("accepted_increments");
  if (!job_reader::is_nonnegative_integer(count) || count == 0 ||
      count.get<std::uint64_t>() > schedule.size())
    throw std::runtime_error("Checkpoint accepted increment is outside the load schedule");
  const int accepted = count.get<int>();
  if (stored.at("checkpoint_id") != fingerprint.id(accepted) ||
      stored.at("load_factor") != schedule[accepted - 1].factor)
    throw std::runtime_error("Checkpoint ID or load factor does not match the accepted increment");
  return stored;
}

inline std::vector<mfem::real_t> validate_state(const json &stored, std::size_t dofs,
                                                const std::vector<load_steps::Increment> &schedule,
                                                bool explicit_steps) {
  if (stored.at("checkpoint_version") != snapshot_version)
    throw std::runtime_error("Metadata-only checkpoint cannot restore committed state");
  const auto &displacement = stored.at("displacement");
  if (!displacement.is_array() || displacement.size() != dofs)
    throw std::runtime_error("Checkpoint displacement size does not match the solver");
  std::vector<mfem::real_t> values;
  values.reserve(dofs);
  for (const auto &entry : displacement) {
    if (!entry.is_number() || !std::isfinite(entry.get<mfem::real_t>()))
      throw std::runtime_error("Checkpoint displacement must contain finite numbers");
    values.push_back(entry.get<mfem::real_t>());
  }

  const auto &history = stored.at("history");
  const int accepted = stored.at("accepted_increments").get<int>();
  int step = 0;
  std::size_t iteration = 0;
  if (!history.is_array())
    throw std::runtime_error("Checkpoint history must be an array");
  for (const auto &event : history) {
    if (event.at("step") == step + 1) {
      ++step;
      iteration = 0;
    } else {
      ++iteration;
    }
    if (step < 1 || step > accepted || event.at("step") != step ||
        event.at("iteration") != iteration || event.at("steps") != schedule.size())
      throw std::runtime_error("Checkpoint history does not match the accepted steps");
    const auto &residual = event.at("residual_N");
    const auto &jacobian = event.at("min_J");
    if (!residual.is_number() || !std::isfinite(residual.get<double>()) || residual < 0 ||
        !jacobian.is_number() || !std::isfinite(jacobian.get<double>()) || jacobian <= 0)
      throw std::runtime_error("Checkpoint history contains an invalid residual or Jacobian");
    const auto &increment = schedule[step - 1];
    if (explicit_steps && (event.at("load_step") != increment.load_step ||
                           event.at("increment") != increment.increment ||
                           event.at("step_fraction") != increment.fraction ||
                           event.at("load_factor") != increment.factor))
      throw std::runtime_error("Checkpoint history does not match the load schedule");
  }
  if (step != accepted)
    throw std::runtime_error("Checkpoint history does not reach the accepted increment");
  return values;
}

} // namespace checkpoint
