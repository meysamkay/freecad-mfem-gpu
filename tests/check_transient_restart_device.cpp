// SPDX-License-Identifier: MIT
#include "transient_checkpoint.hpp"
#include "transient_cuda_solve.hpp"

#include <complex>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace transient;
using checkpoint::json;
using Complex = std::complex<double>;
constexpr int fine_steps = 400, restart_step = 173;
constexpr double excitation = 2., duration = 2.;
constexpr modal::RayleighDamping damping{.25, .005};

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

mfem::Vector load(double time) { return mfem::Vector({2 * std::cos(excitation * time), std::cos(excitation * time)}); }

std::array<double, 2> exact(double time) {
  const Complex carrier = std::polar(1., excitation * time);
  const double omega2[] = {9., 49.}, q[] = {.8, -.4}, v[] = {.2, .5};
  double modal_position[2];
  for (int i = 0; i < 2; ++i) {
    const double c = damping.mass_per_s + damping.stiffness_s * omega2[i], decay = c / 2;
    const double wd = std::sqrt(omega2[i] - decay * decay);
    const Complex steady = 1. / Complex(omega2[i] - excitation * excitation, c * excitation);
    const double A = q[i] - steady.real(), B = (v[i] + excitation * steady.imag() + decay * A) / wd;
    modal_position[i] = (steady * carrier).real() +
        std::exp(-decay * time) * (A * std::cos(wd * time) + B * std::sin(wd * time));
  }
  return {modal_position[1], modal_position[0] - modal_position[1]};
}

template <typename Solve>
void check(const std::filesystem::path &out, std::string_view backend, const Solve &solve) {
  mfem::DenseMatrix M(2), K(2);
  M(0, 0) = 2.;
  M(0, 1) = M(1, 0) = M(1, 1) = 1.;
  K(0, 0) = 58.;
  K(0, 1) = K(1, 0) = K(1, 1) = 9.;
  const auto scheme = ImplicitScheme::newmark();
  const auto initial = initialize(M, K, damping, mfem::Vector({-.4, 1.2}), mfem::Vector({.5, -.3}), load(0));
  const std::string hash = checkpoint::hash({{"mass", {2., 1., 1., 1.}}, {"stiffness", {58., 9., 9., 9.}},
      {"damping", {damping.mass_per_s, damping.stiffness_s}}, {"force", {2., 1., excitation}},
      {"initial", snapshot(0, 1., initial)}, {"scheme", "Newmark average acceleration"}});
  const double dt = duration / fine_steps;

  const auto advance = [&](AcceptedStep &state, double h, int through, json &history) {
    double displacement_error = 0;
    while (state.step < through) {
      const double time = (state.step + 1) * h;
      state.state = scheme.advance(M, K, h, state.state, damping, load(state.step * h), load(time), solve);
      ++state.step;
      history.push_back(snapshot(state.step, h, state.state));
      const auto reference = exact(time);
      for (int i = 0; i < 2; ++i)
        displacement_error = std::max(displacement_error, std::abs(state.state.displacement[i] - reference[i]));
    }
    return displacement_error;
  };
  AcceptedStep coarse{0, initial}, fine{0, initial}, split{0, initial};
  json scratch = json::array(), whole = json::array({snapshot(0, dt, initial)}), resumed = whole;
  const double coarse_error = advance(coarse, 2 * dt, fine_steps / 2, scratch);
  const double fine_error = advance(fine, dt, fine_steps, whole);
  require(fine_error > 0 && fine_error <= .002 && coarse_error / fine_error >= 3.8 && coarse_error / fine_error <= 4.2,
          "Transient time refinement did not match the analytical displacement history");
  advance(split, dt, restart_step, resumed);
  const auto path = out / "transient-checkpoint.json";
  save_transient(path, hash, dt, split);
  auto restored = load_transient(path, hash, dt, 2);
  require(restored.step == restart_step, "Restart restored the wrong accepted step");
  advance(restored, dt, fine_steps, resumed);
  require(resumed == whole, "Restarted and uninterrupted time histories differ");
  try {
    load_transient(path, hash, 2 * dt, 2);
    throw std::logic_error("Transient restart accepted a changed time step");
  } catch (const std::runtime_error &) {
  }
  checkpoint::write(out / "transient-history.json",
                    {{"solve_backend", backend}, {"restart_step", restart_step}, {"frames", resumed}});
  std::cout << "Maximum displacement error coarse " << coarse_error << " mm, fine " << fine_error
            << " mm, refinement " << coarse_error / fine_error << ", exact restart frames " << resumed.size()
            << ", checkpoint time " << restart_step * dt << " s\n";
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 3 ? argv[1] : "";
  require(backend == "cpu" || backend == "cuda", "usage: check_transient_restart_device cpu|cuda output-directory");
  std::cout << std::setprecision(12);
  if (backend == "cuda") {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << ", visible devices=" << count << '\n';
      return 2;
    }
    mfem::Device device("cuda");
    device.Print();
    const CudaAccelerationSolve solve;
    check(argv[2], backend, solve);
    require(solve.solves() == 1000, "Unexpected number of CUDA acceleration solves");
    std::cout << "Stage backends: initialization=cpu, assembly=cpu, linear_solve=cuda_cublas, update=cpu, "
              << "checkpoint=cpu, cuda_solves=" << solve.solves() << '\n';
#else
    throw std::runtime_error("Transient check was built without CUDA");
#endif
  } else {
    mfem::Device device("cpu");
    device.Print();
    check(argv[2], backend, detail::solve_acceleration);
    std::cout << "Stage backends: initialization=cpu, assembly=cpu, linear_solve=cpu_lu, update=cpu, "
              << "checkpoint=cpu, cuda_solves=0\n";
  }
  std::cout << "PASS " << backend << " implicit transient convergence and restart\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
