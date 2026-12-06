// SPDX-License-Identifier: MIT
#pragma once

#include "user_operator_v1.h"

#include <dlfcn.h>
#include <mfem.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace user_operator {

enum class Device : uint32_t { cpu = MFG_USER_OPERATOR_CPU, cuda = MFG_USER_OPERATOR_CUDA };

class ElementOperator final : public mfem::Operator {
public:
  ElementOperator(const std::filesystem::path &path, std::vector<double> parameters,
                  Device device = Device::cpu)
      : library_(open(path)), parameters_(std::move(parameters)) {
    dlerror();
    const auto entry = reinterpret_cast<decltype(&mfg_get_user_operator_v1)>(
        dlsym(library_.get(), MFG_USER_OPERATOR_V1_SYMBOL));
    if (const char *error = dlerror())
      throw std::runtime_error(std::string("Cannot resolve user-operator v1 entry point. ") +
                               error);
    if (!entry)
      throw std::runtime_error("Missing user-operator v1 entry point");
    descriptor_ = entry();
    if (!descriptor_ || descriptor_->abi_version != MFG_USER_OPERATOR_ABI_V1 ||
        descriptor_->struct_size != sizeof(mfg_user_operator_descriptor_v1))
      throw std::runtime_error("Incompatible user-operator ABI version or descriptor size");
    if (descriptor_->supported_devices != MFG_USER_OPERATOR_CPU || !descriptor_->operator_id ||
        !descriptor_->operator_id[0] || !descriptor_->apply || descriptor_->dof_count == 0 ||
        descriptor_->dof_count > static_cast<uint32_t>(std::numeric_limits<int>::max()))
      throw std::runtime_error("Invalid user-operator v1 capabilities or descriptor");
    if (!supports(device))
      throw std::invalid_argument("Requested device is unsupported by the user operator");
    if (parameters_.size() != descriptor_->parameter_count || !finite(parameters_))
      throw std::invalid_argument("Invalid user-operator parameter array");
    height = width = static_cast<int>(descriptor_->dof_count);
  }

  ElementOperator(const ElementOperator &) = delete;
  ElementOperator &operator=(const ElementOperator &) = delete;

  uint32_t abi_version() const { return descriptor_->abi_version; }
  std::string_view id() const { return descriptor_->operator_id; }
  uint32_t parameter_count() const { return descriptor_->parameter_count; }
  uint32_t supported_devices() const { return descriptor_->supported_devices; }
  bool supports(Device device) const {
    return (supported_devices() & static_cast<uint32_t>(device)) != 0;
  }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    if (x.Size() != Width() || y.Size() != Height())
      throw std::invalid_argument("User-operator vector sizes do not match its local DOFs");
    const auto *values = x.HostRead();
    const std::vector<double> input(values, values + Width());
    if (!finite(input))
      throw std::invalid_argument("User-operator input vector must be finite");
    std::vector<double> output(Height(), std::numeric_limits<double>::quiet_NaN());
    const auto status = descriptor_->apply(parameters_.data(), input.data(), output.data());
    if (status == MFG_USER_OPERATOR_INVALID_INPUT)
      throw std::invalid_argument("User operator rejected its input");
    if (status != MFG_USER_OPERATOR_OK)
      throw std::runtime_error("User-operator action failed with status " + std::to_string(status));
    if (std::any_of(output.begin(), output.end(), [](double value) {
          return !std::isfinite(value) ||
                 std::abs(value) > std::numeric_limits<mfem::real_t>::max();
        }))
      throw std::runtime_error("User operator returned invalid or incomplete output");
    std::copy(output.begin(), output.end(), y.HostWrite());
  }

private:
  static void *open(const std::filesystem::path &path) {
    if (path.empty())
      throw std::invalid_argument("User operator requires a shared library path");
    auto handle = dlopen(std::filesystem::absolute(path).c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!handle)
      throw std::runtime_error(std::string("Cannot open user-operator library. ") + dlerror());
    return handle;
  }

  static bool finite(const std::vector<double> &values) {
    return std::all_of(values.begin(), values.end(),
                       [](double value) { return std::isfinite(value); });
  }

  struct Close {
    void operator()(void *handle) const { dlclose(handle); }
  };
  std::unique_ptr<void, Close> library_;
  const mfg_user_operator_descriptor_v1 *descriptor_;
  std::vector<double> parameters_;
};

} // namespace user_operator
