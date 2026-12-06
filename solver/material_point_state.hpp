// SPDX-License-Identifier: MIT
#pragma once

#include <mfem.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace material_state {

// Element-major, then local quadrature slot, with contiguous state components.
// The caller supplies the quadrature order and the component meaning, and
// uses valid element and point indices. Views are borrowed during evaluation.
template <typename Scalar>
struct View {
  const int *element_offsets;
  Scalar *values;
  int components;

  MFEM_HOST_DEVICE int points(int element) const {
    return element_offsets[element + 1] - element_offsets[element];
  }
  MFEM_HOST_DEVICE Scalar *point(int element, int q) const {
    return values + (element_offsets[element] + q) * components;
  }
};

class State {
public:
  using json = nlohmann::json;

  State(const std::vector<int> &points_per_element, int components) : components_(components) {
    constexpr auto limit = std::numeric_limits<int>::max();
    if (components <= 0 || points_per_element.size() >= std::size_t(limit))
      throw std::invalid_argument("Invalid material point layout");
    offsets_.SetSize(static_cast<int>(points_per_element.size()) + 1);
    auto *offsets = offsets_.HostWrite();
    offsets[0] = 0;
    for (std::size_t element = 0; element < points_per_element.size(); ++element) {
      const auto points = points_per_element[element];
      if (points < 0 || points > limit / components - offsets[element])
        throw std::invalid_argument("Invalid or oversized material point layout");
      offsets[element + 1] = offsets[element] + points;
    }
    const int size = offsets[points_per_element.size()] * components;
    accepted_.SetSize(size);
    trial_.SetSize(size);
    accepted_.UseDevice(true);
    trial_.UseDevice(true);
    if (size != 0)
      accepted_ = 0.0;
  }

  State(const State &) = delete;
  State &operator=(const State &) = delete;

  View<const mfem::real_t> accepted(bool on_device = true) const {
    return {offsets_.Read(on_device), accepted_.Read(on_device), components_};
  }

  class Trial {
  public:
    Trial(const Trial &) = delete;
    Trial &operator=(const Trial &) = delete;

    // Do not retain a writable view after a reset or after the callback returns.
    View<mfem::real_t> edit(bool on_device = true) {
      return {state_.offsets_.Read(on_device), state_.trial_.ReadWrite(on_device), state_.components_};
    }
    void reset() { state_.trial_ = state_.accepted_; }

  private:
    friend class State;
    explicit Trial(State &state) : state_(state) {}
    State &state_;
  };

  // The callback may reset the trial between Newton evaluations. Only a
  // successful return promotes state; exceptions discard the trial.
  template <typename Solve>
  void advance(const Solve &solve) {
    if (advancing_)
      throw std::logic_error("Material point increment already active");
    Trial trial(*this);
    trial.reset();
    advancing_ = true;
    try {
      solve(trial);
    } catch (...) {
      advancing_ = false;
      throw;
    }
    accepted_.Swap(trial_);
    advancing_ = false;
  }

  // Snapshot only the accepted buffer. MFEM synchronizes device-owned values
  // to the host here and uploads restored values on the next device read.
  json serialize() const {
    const auto *offsets = offsets_.HostRead();
    auto values = json::array();
    if (accepted_.Size() != 0) {
      const auto *accepted = accepted_.HostRead();
      for (int i = 0; i < accepted_.Size(); ++i) {
        if (!std::isfinite(accepted[i]))
          throw std::runtime_error("Material point state contains a non-finite value");
        values.push_back(accepted[i]);
      }
    }
    return {{"version", 1}, {"components", components_},
            {"element_point_offsets", std::vector<int>(offsets, offsets + offsets_.Size())},
            {"accepted", std::move(values)}};
  }

  void restore(const json &snapshot) {
    if (advancing_)
      throw std::logic_error("Cannot restore material point state during an increment");
    const auto *offsets = offsets_.HostRead();
    const auto &stored_offsets = snapshot.at("element_point_offsets");
    const auto &values = snapshot.at("accepted");
    if (!snapshot.at("version").is_number_integer() || snapshot.at("version") != 1 ||
        !snapshot.at("components").is_number_integer() || snapshot.at("components") != components_ ||
        !stored_offsets.is_array() || stored_offsets.size() != std::size_t(offsets_.Size()) ||
        !values.is_array() || values.size() != std::size_t(accepted_.Size()))
      throw std::runtime_error("Material point snapshot layout mismatch");
    for (int i = 0; i < offsets_.Size(); ++i)
      if (!stored_offsets[i].is_number_integer() || stored_offsets[i] != offsets[i])
        throw std::runtime_error("Material point snapshot layout mismatch");
    std::vector<mfem::real_t> restored;
    restored.reserve(values.size());
    for (const auto &value : values) {
      if (!value.is_number() || !std::isfinite(value.get<mfem::real_t>()))
        throw std::runtime_error("Material point snapshot contains an invalid value");
      restored.push_back(value.get<mfem::real_t>());
    }
    if (!restored.empty())
      std::copy(restored.begin(), restored.end(), accepted_.HostWrite());
  }

private:
  int components_;
  mfem::Array<int> offsets_;
  mfem::Vector accepted_, trial_;
  bool advancing_ = false;
};
} // namespace material_state
