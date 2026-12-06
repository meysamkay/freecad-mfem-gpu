// SPDX-License-Identifier: MIT
#pragma once

#include "user_material_v1.h"

#include <dlfcn.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace user_material {

using Tensor = std::array<double, 6>;
enum class Device : uint32_t { cpu = MFG_USER_MATERIAL_CPU, cuda = MFG_USER_MATERIAL_CUDA };

struct Trial {
  Tensor stress_MPa;
  Tensor tangent_action_MPa;
  std::vector<double> state;
};

class Material {
public:
  explicit Material(const std::filesystem::path &path) : library_(open(path)) {
    dlerror();
    const auto entry = reinterpret_cast<decltype(&mfg_get_user_material_v1)>(
        dlsym(library_.get(), MFG_USER_MATERIAL_V1_SYMBOL));
    if (const char *error = dlerror())
      throw std::runtime_error(std::string("Cannot resolve user-material v1 entry point. ") +
                               error);
    if (!entry)
      throw std::runtime_error("Missing user-material v1 entry point");
    descriptor_ = entry();
    if (!descriptor_ || descriptor_->abi_version != MFG_USER_MATERIAL_ABI_V1 ||
        descriptor_->struct_size != sizeof(mfg_user_material_descriptor_v1))
      throw std::runtime_error("Incompatible user-material ABI version or descriptor size");
    if (descriptor_->supported_devices != MFG_USER_MATERIAL_CPU || !descriptor_->material_id ||
        !descriptor_->material_id[0] || !descriptor_->evaluate)
      throw std::runtime_error("Invalid user-material v1 capabilities or descriptor");
  }

  Material(const Material &) = delete;
  Material &operator=(const Material &) = delete;

  uint32_t abi_version() const { return descriptor_->abi_version; }
  std::string_view id() const { return descriptor_->material_id; }
  uint32_t parameter_count() const { return descriptor_->parameter_count; }
  uint32_t state_components() const { return descriptor_->state_components; }
  uint32_t supported_devices() const { return descriptor_->supported_devices; }
  bool supports(Device device) const {
    return (supported_devices() & static_cast<uint32_t>(device)) != 0;
  }

  Trial evaluate(const std::vector<double> &parameters, const Tensor &strain,
                 const Tensor &direction, const std::vector<double> &committed, double dt_s,
                 Device device = Device::cpu) const {
    if (!supports(device))
      throw std::invalid_argument("Requested device is unsupported by the user material");
    if (parameters.size() != parameter_count() || committed.size() != state_components() ||
        !finite(parameters) || !finite(strain) || !finite(direction) || !finite(committed) ||
        !std::isfinite(dt_s) || dt_s < 0.)
      throw std::invalid_argument("Invalid user-material parameter, strain, state or time input");

    mfg_user_material_input_v1 input{parameters.data(), committed.data(), {}, {}, dt_s};
    std::copy(strain.begin(), strain.end(), input.strain);
    std::copy(direction.begin(), direction.end(), input.strain_direction);
    const double unwritten = std::numeric_limits<double>::quiet_NaN();
    Trial trial{{}, {}, std::vector<double>(state_components(), unwritten)};
    mfg_user_material_output_v1 output{{}, {}, trial.state.data()};
    std::fill_n(output.stress_MPa, 6, unwritten);
    std::fill_n(output.tangent_action_MPa, 6, unwritten);
    const auto status = descriptor_->evaluate(&input, &output);
    if (status == MFG_USER_MATERIAL_INVALID_INPUT)
      throw std::invalid_argument("User material rejected its input");
    if (status != MFG_USER_MATERIAL_OK)
      throw std::runtime_error("User-material evaluation failed with status " +
                               std::to_string(status));
    std::copy_n(output.stress_MPa, 6, trial.stress_MPa.begin());
    std::copy_n(output.tangent_action_MPa, 6, trial.tangent_action_MPa.begin());
    if (output.trial_state != trial.state.data() || !finite(trial.stress_MPa) ||
        !finite(trial.tangent_action_MPa) || !finite(trial.state))
      throw std::runtime_error("User material returned invalid or incomplete trial output");
    return trial;
  }

private:
  static void *open(const std::filesystem::path &path) {
    if (path.empty())
      throw std::invalid_argument("User material requires a shared library path");
    auto handle = dlopen(std::filesystem::absolute(path).c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!handle)
      throw std::runtime_error(std::string("Cannot open user-material library. ") + dlerror());
    return handle;
  }

  template <typename Values> static bool finite(const Values &values) {
    return std::all_of(values.begin(), values.end(),
                       [](double value) { return std::isfinite(value); });
  }

  struct Close {
    void operator()(void *handle) const { dlclose(handle); }
  };
  std::unique_ptr<void, Close> library_;
  const mfg_user_material_descriptor_v1 *descriptor_;
};

} // namespace user_material
