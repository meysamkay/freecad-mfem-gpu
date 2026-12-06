// SPDX-License-Identifier: MIT
#include "central_difference.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using transient::LumpedCentralDifference;
using json = nlohmann::json;
constexpr double length = 4000, E = 210000, rho = 7800e-12, area = 100;
constexpr double center = 600, width = 60, amplitude = .01, courant = .65;
constexpr double gauges[] = {1200, 2400};
const double speed = std::sqrt(E / rho);

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

void verify_device(const mfem::Vector &v, bool cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda) {
    cudaPointerAttributes attributes{};
    require(v.GetMemory().DeviceIsValid() &&
            cudaPointerGetAttributes(&attributes, v.Read()) == cudaSuccess &&
            attributes.type == cudaMemoryTypeDevice, "Explicit update did not leave a CUDA-resident buffer");
  }
#else
  (void)v;
  (void)cuda;
#endif
}

void record(int step, int first, int second, const mfem::Vector &u, mfem::Vector &history) {
  const auto *displacement = u.Read();
  auto *recorded = step == 0 ? history.Write() : history.ReadWrite();
  mfem::forall(1, [=] MFEM_HOST_DEVICE(int) {
    recorded[2 * step] = displacement[first];
    recorded[2 * step + 1] = displacement[second];
  });
}

double pulse(double offset) {
  const double x = offset / width;
  return amplitude * std::exp(-.5 * x * x);
}

void check_constant_force(bool cuda) {
  const mfem::Vector mass({2., 5.}), force({4., -5.}), initial_velocity({3., 2.});
  mfem::Vector u({1., -.5});
  constexpr double dt = .125;
  const LumpedCentralDifference stepper(mass, dt);
  auto half = stepper.previous_half_velocity(force, initial_velocity);
  verify_device(half, cuda);
  stepper.advance(force, u, half);
  verify_device(u, cuda);
  require(u.HostRead()[0] == 1. + dt * 3. + dt * dt && u.HostRead()[1] == -.5 + dt * 2. - .5 * dt * dt &&
          half.HostRead()[0] == 3. + dt && half.HostRead()[1] == 2. - .5 * dt,
          "Constant force failed the mass-scaled half-step and displacement update");
}

double arrival(const double *trace, int steps, int gauge, double dt) {
  int peak = 0;
  for (int i = 1; i <= steps; ++i)
    if (trace[2 * i + gauge] > trace[2 * peak + gauge])
      peak = i;
  require(peak > 0 && peak < steps, "Wave peak outside the measured time window");
  const double a = trace[2 * (peak - 1) + gauge], b = trace[2 * peak + gauge], c = trace[2 * (peak + 1) + gauge];
  const double shift = .5 * (a - c) / (a - 2 * b + c);
  require(std::isfinite(shift) && std::abs(shift) <= .5, "Invalid interpolated pulse peak");
  return (peak + shift) * dt;
}

struct Wave {
  double waveform_error, travel_error;
  int steps;
  json history;
};

Wave wave(int elements, bool cuda) {
  const double h = length / elements, dt = courant * h / speed;
  const int steps = static_cast<int>(2200 / (courant * h)), n = elements + 1;
  const double k = E * area / h, lump = rho * area * h;
  mfem::SparseMatrix restoring(n);
  mfem::Vector mass(n), u(n), v(n), force(n), history(2 * (steps + 1));
  for (int i = 0; i < n; ++i) {
    const double offset = i * h - center;
    mass[i] = (i == 0 || i == elements) ? .5 * lump : lump;
    u[i] = pulse(offset);
    v[i] = speed * offset * u[i] / (width * width);
  }
  for (int i = 0; i < elements; ++i) {
    restoring.Add(i, i, -k);
    restoring.Add(i + 1, i + 1, -k);
    restoring.Add(i, i + 1, k);
    restoring.Add(i + 1, i, k);
  }
  restoring.Finalize();
  restoring.UseGPUSparse(false);
  const LumpedCentralDifference advance(mass, dt);
  const int first = static_cast<int>(gauges[0] / h), second = static_cast<int>(gauges[1] / h);
  restoring.Mult(u, force);
  auto half = advance.previous_half_velocity(force, v);
  record(0, first, second, u, history);
  for (int i = 1; i <= steps; ++i) {
    advance.advance(force, u, half);
    record(i, first, second, u, history);
    if (i < steps)
      restoring.Mult(u, force);
  }
  verify_device(u, cuda);
  verify_device(half, cuda);
  verify_device(force, cuda);
  verify_device(history, cuda);
  const auto *trace = history.HostRead();
  double error = 0;
  for (int i = 0; i <= steps; ++i)
    for (int j = 0; j < 2; ++j)
      error = std::max(error, std::abs(trace[2 * i + j] - pulse(gauges[j] - center - speed * i * dt)));
  const double arrive_first = arrival(trace, steps, 0, dt), arrive_second = arrival(trace, steps, 1, dt);
  const double travel = arrive_second - arrive_first, expected = (gauges[1] - gauges[0]) / speed;
  const double travel_error = std::abs(travel / expected - 1);
  std::cout << elements << " elements, " << steps << " steps, travel " << travel << " s, expected " << expected
            << " s, relative travel error " << travel_error << ", max waveform error " << error << " mm\n";
  const auto *position = u.HostRead(), *velocity = half.HostRead();
  return {error, travel_error, steps, {{"dt_s", dt}, {"trace_mm", std::vector<double>(trace, trace + history.Size())},
           {"final_displacement_mm", std::vector<double>(position, position + n)},
           {"final_half_velocity_mm_per_s", std::vector<double>(velocity, velocity + n)}}};
}

double difference(const json &a, const json &b) {
  require(a.is_array() && b.is_array() && a.size() == b.size(), "Wave history sizes differ");
  double error = 0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    const double x = a.at(i).get<double>(), y = b.at(i).get<double>();
    require(std::isfinite(x) && std::isfinite(y), "Nonfinite wave history");
    error = std::max(error, std::abs(x - y));
  }
  return error;
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 3 || argc == 4 ? argv[1] : "";
  const bool cuda = backend == "cuda";
  require(backend == "cpu" || backend == "debug" || cuda, "usage: check_explicit_wave cpu|debug|cuda output.json [cpu.json]");
  if (cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << ", visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("Wave reference was built without CUDA");
#endif
    require(argc == 4, "CUDA wave check requires the staged CPU reference");
  }
  mfem::Device device(argv[1]);
  require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA), "Native CUDA backend inactive");
  require(backend != "debug" || mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "Debug backend inactive");
  device.Print();
  std::cout << std::setprecision(12);
  check_constant_force(cuda);
  const auto coarse = wave(800, cuda), fine = wave(1600, cuda);
  require(fine.travel_error <= .001 && fine.waveform_error <= 5e-5 &&
          coarse.waveform_error / fine.waveform_error >= 3.8 && coarse.waveform_error / fine.waveform_error <= 4.2,
          "Explicit wave travel time or waveform refinement failed");
  if (argc == 4) {
    std::ifstream reference_file(argv[3]);
    const auto reference = json::parse(reference_file);
    require(reference.at("dt_s") == fine.history.at("dt_s"), "CPU reference time step differs");
    const double trace = difference(fine.history.at("trace_mm"), reference.at("trace_mm"));
    const double displacement = difference(fine.history.at("final_displacement_mm"), reference.at("final_displacement_mm"));
    const double velocity = difference(fine.history.at("final_half_velocity_mm_per_s"),
                                       reference.at("final_half_velocity_mm_per_s"));
    std::cout << "CPU parity trace " << trace << " mm, displacement " << displacement
              << " mm, half velocity " << velocity << " mm/s\n";
    require(trace <= 1e-12 && displacement <= 1e-12 && velocity <= 1e-7, "Wave backend parity failed");
  }
  std::ofstream output(argv[2]);
  require(bool(output << fine.history.dump() << '\n' << std::flush), "Could not save wave history");
  std::cout << "Stage backends: assembly=cpu, force=" << backend << ", update=" << backend << ", recording=" << backend
            << ", comparison=cpu, wave_steps=" << coarse.steps + fine.steps << '\n'
            << "PASS " << backend << " lumped central difference and wave travel time\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
