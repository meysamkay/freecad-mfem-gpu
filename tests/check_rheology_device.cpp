// SPDX-License-Identifier: MIT
#include "generalized_maxwell.hpp"
#include "mooney_rivlin.hpp"
#include "power_law_creep.hpp"
#include "rheology_device.hpp"

#include <iomanip>
#include <iostream>
#include <limits>
#include <string_view>
#include <type_traits>

namespace {
namespace dev = rheology_device;
using dev::real_t;
using linear_isotropic::SymmetricTensor;
constexpr int points = 129;
constexpr double stress_limit = 1e-10, tangent_limit = 2e-8, state_limit = 1e-11, energy_limit = 1e-10;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

void verify_residency(std::initializer_list<const void *> pointers, bool cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda)
    for (const auto *pointer : pointers) {
      cudaPointerAttributes info{};
      require(cudaPointerGetAttributes(&info, pointer) == cudaSuccess && info.type == cudaMemoryTypeDevice,
              "rheology batch pointer is not CUDA resident");
    }
#else
  (void)pointers;
  (void)cuda;
#endif
}

struct Errors {
  double stress = 0, tangent = 0, state = 0, energy = 0;

  template <int N>
  void compare(const dev::Result<N> &result, const double *p, const double *dp) {
    require(result.valid == 1, "valid rheology point was rejected");
    double error2 = 0, norm2 = 0;
    for (int i = 0; i < N; ++i) {
      stress = std::max(stress, std::abs(result.stress_MPa[i] - p[i]));
      const double difference = result.tangent_action_MPa[i] - dp[i];
      error2 += difference * difference;
      norm2 += dp[i] * dp[i];
    }
    tangent = std::max(tangent, std::sqrt(error2 / std::max(1., norm2)));
  }

  void report(const char *law) const {
    std::cout << law << " maximum stress error " << stress << " MPa, relative tangent error " << tangent
              << ", state component error " << state << ", energy density error " << energy << " MPa\n";
    require(stress <= stress_limit && tangent <= tangent_limit && state <= state_limit && energy <= energy_limit,
            "material-point parity exceeds tolerance");
  }
};

void check_mooney(bool cuda) {
  mfem::Array<dev::MooneyRivlin> parameters(points);
  mfem::Vector F(9 * points), H(9 * points);
  mfem::Array<dev::MooneyResult> results(points);
  auto *p = parameters.HostWrite();
  auto *f = F.HostWrite(), *h = H.HostWrite();
  for (int i = 0; i < points; ++i) {
    const double t = double(i) / (points - 1);
    p[i] = {.5 + t, .3 + .2 * t, 40 + 20 * t};
    const double rows[9] = {1 + .2 * t, -.04 * t, .03 * t, .08 * t, 1 - .13 * t,
                            -.02 * t, .03 * t, .07 * t, 1 + .14 * t};
    const double perturbation[9] = {.23, -.17, .31, .37, -.22, .15, -.14, .27, .11};
    std::copy_n(rows, 9, f + 9 * i);
    std::copy_n(perturbation, 9, h + 9 * i);
  }
  const auto *params = parameters.Read();
  const auto *input = F.Read(), *direction = H.Read();
  auto *output = results.Write();
  verify_residency({params, input, direction, output}, cuda);
  dev::evaluate_mooney(points, params, input, direction, output);
  const auto *computed = results.HostRead();
  p = parameters.HostReadWrite();
  f = F.HostReadWrite();
  h = H.HostReadWrite();
  Errors errors;
  for (int i = 0; i < points; ++i) {
    const mooney_rivlin::Material material(p[i].c10_MPa, p[i].c01_MPa, p[i].bulk_MPa);
    mfem::DenseMatrix gradient(f + 9 * i, 3, 3), tangent_direction(h + 9 * i, 3, 3);
    const auto reference = material.evaluate(gradient);
    const auto action = material.first_piola_tangent_action(gradient, tangent_direction);
    errors.compare<9>(computed[i], reference.first_piola_MPa.Data(), action.Data());
    errors.energy = std::max(errors.energy, std::abs(computed[i].energy_density_MPa - reference.energy_density_MPa));
  }
  f[0] = -1;
  dev::evaluate_mooney(points, parameters.Read(), F.Read(), H.Read(), results.Write());
  require(results.HostRead()[0].valid == 0 && results.HostRead()[1].valid == 1, "inverted Mooney row was accepted");
  errors.report("Mooney-Rivlin");
}

template <typename Evaluate>
SymmetricTensor numerical_action(const SymmetricTensor &strain, const SymmetricTensor &direction,
                                 Evaluate evaluate) {
  constexpr double step = 1e-6;
  auto plus = strain, minus = strain;
  for (int i = 0; i < 6; ++i) {
    plus[i] += step * direction[i];
    minus[i] -= step * direction[i];
  }
  const auto p = evaluate(plus).stress_MPa, m = evaluate(minus).stress_MPa;
  SymmetricTensor result;
  for (int i = 0; i < 6; ++i)
    result[i] = (p[i] - m[i]) / (2 * step);
  return result;
}

template <bool maxwell>
void check_history(bool cuda) {
  using Parameters = std::conditional_t<maxwell, dev::Maxwell, dev::Norton>;
  using State = std::conditional_t<maxwell, generalized_maxwell::State, power_law_creep::State>;
  constexpr int branch_count = 2, stride = maxwell ? 6 * (1 + branch_count) : 6;
  mfem::Array<Parameters> parameters(points);
  mfem::Array<dev::MaxwellBranch> branches(maxwell ? branch_count * points : 0);
  mfem::Vector strain(6 * points), H(6 * points), accepted(stride * points), trial(stride * points);
  mfem::Array<dev::Result<6>> results(points);
  accepted = 0.;
  std::vector<State> cpu(points);
  auto *p = parameters.HostWrite();
  for (int i = 0; i < points; ++i) {
    const double t = double(i) / (points - 1);
    if constexpr (maxwell) {
      p[i] = {130 + 20 * t, 10 + t};
      auto *b = branches.HostWrite() + branch_count * i;
      b[0] = {24 + t, .1 + .08 * t};
      b[1] = {8 + 2 * t, 2 + t};
      cpu[i].overstress_MPa.resize(branch_count);
    } else {
      p[i] = {280 + 20 * t, .29, .018 + .002 * t, 9 + t, i == 0 ? 1. : 1.5 + t};
    }
  }
  const auto launch = [&](double dt) {
    const auto *params = parameters.Read();
    const auto *input = strain.Read(), *direction = H.Read(), *committed = accepted.Read();
    auto *next = trial.Write();
    auto *output = results.Write();
    verify_residency({params, input, direction, committed, next, output}, cuda);
    if constexpr (maxwell) {
      const auto *b = branches.Read();
      verify_residency({b}, cuda);
      dev::evaluate_maxwell(points, branch_count, params, b, dt, input, direction, committed, next, output);
    } else {
      dev::evaluate_norton(points, params, dt, input, direction, committed, next, output);
    }
  };
  Errors errors;
  const SymmetricTensor direction{.23, -.22, .11, .37, -.14, .27};
  const double durations[] = {0, .03, 1.4, .28, 2.1}, amplitudes[] = {1, 1.3, 1.3, -.6, -.2};
  for (int step = 0; step < 5; ++step) {
    const double dt = durations[step];
    auto *input = strain.HostWrite(), *h = H.HostWrite();
    for (int i = 0; i < points; ++i) {
      const double a = amplitudes[step] * (.8 + .005 * i);
      const SymmetricTensor epsilon = i == 0 ? SymmetricTensor{.01, .01, .01, 0, 0, 0}
                                             : SymmetricTensor{.035 * a, -.009 * a, .003 * a, .012 * a,
                                                               .006 * a, -.005 * a};
      std::copy(epsilon.begin(), epsilon.end(), input + 6 * i);
      std::copy(direction.begin(), direction.end(), h + 6 * i);
    }
    auto *old = accepted.HostRead();
    const std::vector<real_t> snapshot(old, old + accepted.Size());
    launch(-.1);
    const auto *invalid = results.HostRead();
    for (int i = 0; i < points; ++i)
      require(invalid[i].valid == 0, "negative duration was accepted");
    require(std::equal(snapshot.begin(), snapshot.end(), accepted.HostRead()), "rejected batch mutated accepted state");
    launch(dt);
    const auto *computed = results.HostRead();
    const auto *next = trial.HostRead();
    const auto *strains = strain.HostRead();
    const auto *params = parameters.HostRead();
    for (int i = 0; i < points; ++i) {
      SymmetricTensor epsilon;
      std::copy_n(strains + 6 * i, 6, epsilon.begin());
      const auto compare = [&](const auto &material) {
        const auto evaluate = [&](const auto &value) { return material.evaluate(value, cpu[i], dt); };
        const auto reference = evaluate(epsilon);
        const auto tangent = numerical_action(epsilon, direction, evaluate);
        errors.compare<6>(computed[i], reference.stress_MPa.data(), tangent.data());
        const auto check = [&](const SymmetricTensor &expected, int offset) {
          for (int c = 0; c < 6; ++c)
            errors.state = std::max(errors.state, std::abs(next[stride * i + offset + c] - expected[c]));
        };
        if constexpr (maxwell) {
          check(reference.state.strain, 0);
          for (int j = 0; j < branch_count; ++j)
            check(reference.state.overstress_MPa[j], 6 * (j + 1));
        } else {
          check(reference.state.creep_strain, 0);
        }
        cpu[i] = reference.state;
      };
      const auto &param = params[i];
      if constexpr (maxwell) {
        const auto *b = branches.HostRead() + branch_count * i;
        compare(generalized_maxwell::Material(param.bulk_MPa, param.equilibrium_shear_MPa,
                    {{b[0].shear_MPa, b[0].relaxation_s}, {b[1].shear_MPa, b[1].relaxation_s}}));
      } else {
        compare(power_law_creep::Material(param.young_MPa, param.poisson, param.rate_per_s,
                                         param.reference_MPa, param.exponent));
      }
    }
    require(std::equal(snapshot.begin(), snapshot.end(), accepted.HostRead()), "trial batch mutated accepted state");
    accepted.Swap(trial);
  }
  const auto *old = accepted.HostRead();
  const std::vector<real_t> snapshot(old, old + accepted.Size());
  strain.HostReadWrite()[0] = std::numeric_limits<real_t>::quiet_NaN();
  launch(.1);
  const auto *partial = results.HostRead();
  require(partial[0].valid == 0 && partial[1].valid == 1 &&
          std::equal(snapshot.begin(), snapshot.end(), accepted.HostRead()),
          "partially rejected batch changed accepted state");
  errors.report(maxwell ? "Generalized Maxwell" : "Norton creep");
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 2 ? argv[1] : "";
  require(backend == "cpu" || backend == "debug" || backend == "cuda", "usage: check_rheology_device cpu|debug|cuda");
  const bool cuda = backend == "cuda";
  if (cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << ", visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("test was built without CUDA");
#endif
  }
  mfem::Device device(argv[1]);
  require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA), "native CUDA backend inactive");
  require(backend != "debug" || mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "debug-device backend inactive");
  device.Print();
  std::cout << std::setprecision(12);
  check_mooney(cuda);
  check_history<true>(cuda);
  check_history<false>(cuda);
  std::cout << "PASS " << backend << " rheology stress, local state and tangent parity\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
