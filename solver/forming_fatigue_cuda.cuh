// SPDX-License-Identifier: MIT
#pragma once

#include "fatigue_cycles.hpp"
#include "forming_springback.hpp"
#include "strain_life.hpp"

#include <cuda_runtime.h>

#include <string>

namespace forming_fatigue_cuda {

inline void check(cudaError_t status, const char *operation) {
  if (status != cudaSuccess)
    throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

inline void require_device() {
  int count = 0;
  check(cudaGetDeviceCount(&count), "cudaGetDeviceCount");
  if (count == 0)
    throw std::runtime_error("CUDA selected but no device is visible");
}

template <typename T> class DeviceBuffer {
public:
  explicit DeviceBuffer(std::size_t count) : bytes_(count * sizeof(T)) {
    check(cudaMalloc(&data_, bytes_), "cudaMalloc");
  }
  ~DeviceBuffer() { cudaFree(data_); }
  DeviceBuffer(const DeviceBuffer &) = delete;
  DeviceBuffer &operator=(const DeviceBuffer &) = delete;

  T *data() const { return data_; }
  void upload(const T *host) {
    check(cudaMemcpy(data_, host, bytes_, cudaMemcpyHostToDevice), "CUDA input copy");
  }
  void download(T *host) const {
    check(cudaMemcpy(host, data_, bytes_, cudaMemcpyDeviceToHost), "CUDA result copy");
  }
  void verify_residency() const {
    cudaPointerAttributes attributes{};
    check(cudaPointerGetAttributes(&attributes, data_), "cudaPointerGetAttributes");
    if (attributes.type != cudaMemoryTypeDevice)
      throw std::runtime_error("CUDA batch buffer is not device resident");
  }

private:
  T *data_ = nullptr;
  std::size_t bytes_;
};

inline unsigned int blocks(std::size_t count) {
  if (count == 0 || count > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    throw std::invalid_argument(
        "Explicit CUDA requires a nonempty batch with at most INT_MAX items");
  return static_cast<unsigned int>(1 + (count - 1) / 128);
}

inline void finish() {
  check(cudaGetLastError(), "CUDA kernel launch");
  check(cudaDeviceSynchronize(), "CUDA kernel execution");
}

__global__ void layer_kernel(std::size_t count, forming::detail::BendingLaw law,
                             const double *edges, forming::Layer *layers) {
  const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < count)
    layers[i] = forming::detail::form_layer(law, edges[i], edges[i + 1]);
}

inline forming::SectionState form(const std::vector<double> &edges, double imposed, double young,
                                  double yield) {
  const auto law = forming::detail::bending_law(edges, imposed, young, yield);
  const std::size_t count = edges.size() - 1;
  const auto grid = blocks(count);
  DeviceBuffer<double> input(edges.size());
  DeviceBuffer<forming::Layer> output(count);
  input.verify_residency();
  output.verify_residency();
  input.upload(edges.data());
  layer_kernel<<<grid, 128>>>(count, law, input.data(), output.data());
  finish();
  forming::SectionState result{edges, std::vector<forming::Layer>(count)};
  output.download(result.layers.data());
  forming::detail::validate(result);
  return result;
}

struct CycleInput {
  double range, count, peak_stress;
};

struct CycleResult {
  double life, damage;
};

__global__ void cycle_kernel(std::size_t count, fatigue::StrainLife law, bool swt,
                             const CycleInput *cycles, CycleResult *results) {
  const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= count)
    return;
  const auto cycle = cycles[i];
  if (cycle.range == 0. || cycle.count == 0.) {
    results[i] = {std::numeric_limits<double>::infinity(), 0.};
    return;
  }
  const double life = law.evaluate(0.5 * cycle.range, swt, cycle.peak_stress);
  results[i] = {life, life > 0. ? cycle.count / life : 0.};
}

inline std::vector<CycleResult> evaluate(const fatigue::StrainLife &law, bool swt,
                                         const std::vector<fatigue::Cycle> &cycles,
                                         const std::vector<double> &peak_stresses) {
  const auto grid = blocks(cycles.size());
  std::vector<CycleInput> queries;
  queries.reserve(cycles.size());
  for (std::size_t i = 0; i < cycles.size(); ++i) {
    const auto &[range, mean, count] = cycles[i];
    if (!std::isfinite(range) || range < 0. || !std::isfinite(mean) || !std::isfinite(count) ||
        count < 0.)
      throw std::invalid_argument(
          "Fatigue cycles require finite range, mean and nonnegative count");
    queries.push_back({range, count, swt ? peak_stresses[i] : 0.});
  }
  DeviceBuffer<CycleInput> input(cycles.size());
  DeviceBuffer<CycleResult> output(cycles.size());
  input.verify_residency();
  output.verify_residency();
  input.upload(queries.data());
  cycle_kernel<<<grid, 128>>>(cycles.size(), law, swt, input.data(), output.data());
  finish();
  std::vector<CycleResult> results(cycles.size());
  output.download(results.data());
  for (const auto &result : results) {
    if (!(result.life > 0.))
      throw std::range_error("Strain-life solution is outside the representable cycle range");
    if (!std::isfinite(result.damage))
      throw std::overflow_error("Cumulative fatigue damage is out of range");
  }
  return results;
}

} // namespace forming_fatigue_cuda
