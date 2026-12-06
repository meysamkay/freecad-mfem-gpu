// SPDX-License-Identifier: MIT
#include "contact_friction_cuda.cuh"

#include <algorithm>
#include <iostream>
#include <memory>
#include <string_view>

namespace {
using namespace contact_search;
namespace gpu = contact_search::device;
constexpr gpu::Index count = 257;
constexpr FrictionPointParameters parameters{2, 1000, 512, 0.5};

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

void check(cudaError_t status) {
  if (status != cudaSuccess)
    throw std::runtime_error(cudaGetErrorString(status));
}

template <class T> struct Buffer {
  T *data = nullptr;
  explicit Buffer(std::size_t size = count) { check(cudaMalloc(&data, size * sizeof(T))); }
  Buffer(const Buffer &) = delete;
  Buffer &operator=(const Buffer &) = delete;
  ~Buffer() { cudaFree(data); }
  void upload(const std::vector<T> &values) {
    check(cudaMemcpy(data, values.data(), values.size() * sizeof(T), cudaMemcpyHostToDevice));
  }
  void download(std::vector<T> &values) const {
    check(cudaMemcpy(values.data(), data, values.size() * sizeof(T), cudaMemcpyDeviceToHost));
  }
};

struct DeviceBuffers {
  Buffer<gpu::FrictionInput> points;
  Buffer<gpu::FrictionHistory> committed, trial;
  Buffer<gpu::FrictionEvaluation> output;
  Buffer<int> error{1};
};

struct Stage {
  const char *name;
  double gap;
  TangentialVector increment;
  FrictionStatus status;
  bool accept = true;
  bool invalid = false;
};

void verify(bool cuda) {
  const Stage stages[] = {
      {"stick", -0.008, {0.00390625, 0}, FrictionStatus::stick},
      {"forward slide", -0.008, {0.015, 0.02}, FrictionStatus::slide},
      {"rejected opening", 0.002, {0.1, 0.2}, FrictionStatus::open, false},
      {"reverse slide", -0.008, {-0.03, -0.04}, FrictionStatus::slide},
      {"invalid trial", -0.008, {0.015, 0.02}, FrictionStatus::slide, false, true},
      {"opening", 0.01, {}, FrictionStatus::open},
      {"open drift", 0.01, {0.05, -0.03}, FrictionStatus::open},
      {"reclosure", -0.004, {}, FrictionStatus::stick},
      {"reclosed slide", -0.004, {0.012, 0.016}, FrictionStatus::slide},
  };
  std::vector<gpu::FrictionInput> points(count);
  std::vector<gpu::FrictionHistory> committed(count), trial(count);
  std::vector<gpu::FrictionEvaluation> output(count);
  std::vector<TangentialHistory> reference(count);
  std::unique_ptr<DeviceBuffers> buffers;
  if (cuda) {
    buffers = std::make_unique<DeviceBuffers>();
    buffers->committed.upload(committed);
  }
  double force_error = 0, slip_error = 0, history_error = 0;
  for (const auto &stage : stages) {
    for (gpu::Index i = 0; i < count; ++i) {
      const auto u = stage.increment[0], v = stage.increment[1];
      points[i] = {parameters, stage.gap, {i % 2 == 0 ? u : -v, i % 2 == 0 ? v : u}};
    }
    if (stage.invalid)
      points.back().parameters.area_mm2 = -1;
    int error = 0;
    if (buffers) {
      buffers->points.upload(points);
      check(cudaMemset(buffers->error.data, 0, sizeof(int)));
      check(gpu::evaluate_friction_batch(buffers->points.data, buffers->committed.data, buffers->trial.data,
                                        buffers->output.data, count, buffers->error.data));
      check(cudaMemcpy(&error, buffers->error.data, sizeof(error), cudaMemcpyDeviceToHost));
      buffers->output.download(output);
      buffers->trial.download(trial);
    } else {
      for (gpu::Index i = 0; i < count; ++i)
        if (!gpu::friction_cuda_detail::evaluate(points[i], committed[i], trial[i], output[i]))
          error = 1;
    }
    require(error == (stage.invalid ? 1 : 0), "unexpected batch status");
    for (gpu::Index i = 0; i < count - (stage.invalid ? 1 : 0); ++i) {
      const auto &point = points[i];
      const auto cpu = evaluate_friction_point(point.parameters, reference[i], point.gap_mm,
                                               {point.increment_mm[0], point.increment_mm[1]});
      require(output[i].status == cpu.friction.status && output[i].status == stage.status,
              "Coulomb branch mismatch");
      for (int d = 0; d < 3; ++d)
        force_error = std::max(force_error, std::abs(output[i].slave_force_N.xyz[d] + cpu.residual_N[d]));
      for (int d = 0; d < 2; ++d) {
        slip_error = std::max(slip_error,
            std::abs(output[i].plastic_increment_mm[d] - cpu.friction.plastic_increment_mm[d]));
        history_error = std::max(history_error,
            std::abs(trial[i].elastic_slip_mm[d] - cpu.friction.history.elastic_slip_mm[d]));
      }
      history_error = std::max(history_error,
          std::abs(trial[i].accumulated_slip_mm - cpu.friction.history.accumulated_slip_mm));
      if (stage.status == FrictionStatus::open || std::string_view(stage.name) == "reclosure")
        require(output[i].slave_force_N.xyz[1] == 0 && output[i].slave_force_N.xyz[2] == 0 &&
                    trial[i].elastic_slip_mm[0] == 0 && trial[i].elastic_slip_mm[1] == 0 &&
                    trial[i].accumulated_slip_mm == committed[i].accumulated_slip_mm,
                "opening or reclosure retained elastic slip or erased sliding history");
      if (stage.accept)
        reference[i] = cpu.friction.history;
    }
    if (stage.accept) {
      if (buffers)
        std::swap(buffers->committed.data, buffers->trial.data);
      else
        committed.swap(trial);
    }
    if (buffers)
      buffers->committed.download(committed);
    for (gpu::Index i = 0; i < count; ++i) {
      for (int d = 0; d < 2; ++d)
        require(std::abs(committed[i].elastic_slip_mm[d] - reference[i].elastic_slip_mm[d]) <= 1e-12,
                "committed elastic slip mismatch");
      require(std::abs(committed[i].accumulated_slip_mm - reference[i].accumulated_slip_mm) <= 1e-12,
              "committed sliding history mismatch");
    }
    std::cout << stage.name << (stage.accept ? " committed" : " discarded") << '\n';
  }
  require(force_error <= 1e-11 && slip_error <= 1e-12 && history_error <= 1e-12,
          "friction force, slip or history parity failed");
  std::cout << "max force error " << force_error << " N, plastic slip error " << slip_error
            << " mm, history error " << history_error << " mm\n";
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2 || (std::string_view(argv[1]) != "cuda" && std::string_view(argv[1]) != "host"))
    throw std::runtime_error("usage: check_contact_friction_cuda cuda|host");
  const bool cuda = std::string_view(argv[1]) == "cuda";
  if (cuda) {
    int devices = 0;
    const auto status = cudaGetDeviceCount(&devices);
    if (status != cudaSuccess || devices == 0) {
      std::cerr << cudaGetErrorName(status) << " (" << cudaGetErrorString(status)
                << "), visible devices=" << devices << '\n';
      return 2;
    }
    cudaDeviceProp device{};
    check(cudaGetDeviceProperties(&device, 0));
    std::cout << "CUDA backend " << device.name << '\n';
  }
  verify(cuda);
  std::cout << "PASS " << (cuda ? "CUDA" : "host") << " friction history through opening and reclosure\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
