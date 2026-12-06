// SPDX-License-Identifier: MIT
#include "response_spectrum.hpp"

#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace modal;
const double pi = std::acos(-1.);

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

class CheckedMass final : public mfem::Operator {
public:
  explicit CheckedMass(bool cuda) : Operator(2), cuda_(cuda), matrix_(2) {
    matrix_.Add(0, 0, 2.);
    matrix_.Add(0, 1, 1.);
    matrix_.Add(1, 0, 1.);
    matrix_.Add(1, 1, 1.);
    matrix_.Finalize();
    matrix_.UseGPUSparse(false); // Native MFEM CSR action.
  }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    matrix_.Mult(x, y);
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    if (cuda_) {
      require(cudaDeviceSynchronize() == cudaSuccess, "CUDA spectrum mass action failed");
      const mfem::Vector *buffers[] = {&x, &y};
      for (const auto *v : buffers) {
        require(v->GetMemory().DeviceIsValid(), "Spectrum mass action did not leave a valid device buffer");
        cudaPointerAttributes attributes{};
        require(cudaPointerGetAttributes(&attributes, v->Read()) == cudaSuccess &&
                attributes.type == cudaMemoryTypeDevice, "Spectrum mass action vectors are not CUDA resident");
      }
    }
#endif
    ++actions_;
  }

  int actions() const { return actions_; }

private:
  bool cuda_;
  mfem::SparseMatrix matrix_;
  mutable int actions_ = 0;
};

void compare_paths(bool cuda, std::string_view backend) {
  // Physical coordinates x with unit modal masses and q = (x0+x1, x0).
  // The exact mass-normalized shapes are (0,1) and (1,-1), up to sign.
  mfem::DenseMatrix K(2), M(2);
  M(0, 0) = 2;
  M(0, 1) = M(1, 0) = M(1, 1) = 1;
  K(0, 0) = 221;
  K(0, 1) = K(1, 0) = K(1, 1) = 100;
  auto modes = first_modes(K, M, 2);
  require(modes.size() == 2, "Expected two flexible modes");
  const mfem::Vector direction({1., 1.});
  const std::vector<SpectrumPoint> curve{{.5, 100}, {.7, 120}}; // Sa(T) = 50 + 100T.
  constexpr double damping = .05;
  const double ratio = 10. / 11, ratio2 = ratio * ratio;
  const double rho = 8 * damping * damping * (1 + ratio) * std::pow(ratio, 1.5) /
                     (std::pow(1 - ratio2, 2) + 4 * damping * damping * ratio * std::pow(1 + ratio, 2));
  const double first = 2 * (50 + 100 * (2 * pi / 10)) / 100;
  const double second = (50 + 100 * (2 * pi / 11)) / 121;
  CheckedMass sparse(cuda);
  double participation_error = 0, response_error = 0, parity_error = 0;
  for (const auto combination : {SpectrumCombination::srss, SpectrumCombination::cqc}) {
    const auto cpu = response_spectrum(M, direction, modes, curve, combination, damping);
    const auto result = response_spectrum(sparse, direction, modes, curve, combination, damping);
    const double reference[] = {second, std::sqrt(first * first + second * second -
                              (combination == SpectrumCombination::cqc ? 2 * rho * first * second : 0))};
    require(result.directional_mass_tonne == 5., "Directional mass differs from r^T M r");
    const double effective[] = {4., 1.};
    double captured = 0;
    for (int i = 0; i < 2; ++i) {
      const auto &p = result.participation[i];
      captured += p.effective_mass_tonne;
      participation_error = std::max({participation_error, std::abs(p.effective_mass_tonne - effective[i]),
                                     std::abs(std::abs(p.factor) - (2 - i))});
      response_error = std::max(response_error, std::abs(result.displacement_envelope_mm[i] - reference[i]));
      parity_error = std::max({parity_error,
                              std::abs(p.factor - cpu.participation[i].factor),
                              std::abs(result.displacement_envelope_mm[i] - cpu.displacement_envelope_mm[i])});
    }
    require(std::abs(captured - result.directional_mass_tonne) <= 1e-12, "Modal effective masses do not close");
    std::cout << (combination == SpectrumCombination::srss ? "SRSS" : "CQC") << " effective masses "
              << result.participation[0].effective_mass_tonne << ", " << result.participation[1].effective_mass_tonne
              << " tonnes, envelope " << result.displacement_envelope_mm[0] << ", "
              << result.displacement_envelope_mm[1] << " mm\n";
  }
  const auto original = response_spectrum(sparse, direction, modes, curve, SpectrumCombination::cqc, damping);
  modes[1].shape.Neg();
  const auto flipped = response_spectrum(sparse, direction, modes, curve, SpectrumCombination::cqc, damping);
  for (int i = 0; i < 2; ++i)
    require(flipped.displacement_envelope_mm[i] == original.displacement_envelope_mm[i],
            "Spectrum envelope changed with the eigenvector sign");
  require(flipped.participation[1].factor == -original.participation[1].factor,
          "Participation did not track the flipped eigenvector sign");
  modes.pop_back();
  const auto truncated = response_spectrum(sparse, direction, modes, curve, SpectrumCombination::srss);
  require(std::abs(truncated.participation[0].effective_mass_tonne / truncated.directional_mass_tonne - .8) <= 1e-12,
          "Single-mode spectrum did not preserve the effective mass fraction");

  const std::vector<Mode> repeated{{10., mfem::Vector({0., 1.})}, {10., mfem::Vector({1., -1.})}};
  const auto equal = response_spectrum(sparse, direction, repeated, {{2 * pi / 10, 100}, {.7, 120}},
                                       SpectrumCombination::cqc, damping);
  require(equal.displacement_envelope_mm[0] == 1. && equal.displacement_envelope_mm[1] == 1.,
          "Equal-frequency CQC did not combine fully correlated modes algebraically");
  try {
    response_spectrum(M, direction, modes, {{.1, 100}, {.2, 120}}, SpectrumCombination::srss);
    throw std::logic_error("Out-of-range spectrum period was accepted");
  } catch (const std::invalid_argument &) {
  }
  std::cout << "CQC cross-correlation " << rho << ", max participation error " << participation_error
            << ", envelope error " << response_error << " mm, backend parity error " << parity_error << '\n';
  require(participation_error <= 1e-12 && response_error <= 1e-12 && parity_error <= 1e-12 &&
          sparse.actions() == 6, "Spectrum participation, combination or backend parity failed");
  std::cout << "Stage backends: assembly=cpu, eigensolve=cpu_lapack, mass_action=" << backend
            << ", projection=cpu, interpolation=cpu, combination=cpu, mass_actions=" << sparse.actions() << '\n';
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 2 ? argv[1] : "";
  const bool cuda = backend == "cuda";
  require(backend == "cpu" || backend == "debug" || cuda, "usage: check_response_spectrum cpu|debug|cuda");
  if (cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << ", visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("Spectrum check was built without CUDA");
#endif
  }
  mfem::Device device(argv[1]);
  require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA), "Native CUDA backend inactive");
  require(backend != "debug" || mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "Debug backend inactive");
  device.Print();
  std::cout << std::setprecision(12);
  compare_paths(cuda, backend);
  std::cout << "PASS " << backend << " response-spectrum combinations and modal participation\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
