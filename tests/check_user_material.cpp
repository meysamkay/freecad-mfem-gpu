// SPDX-License-Identifier: MIT
#include "generalized_maxwell.hpp"
#include "material_point_state.hpp"
#include "user_material.hpp"

#include <iomanip>
#include <iostream>

namespace {
using user_material::Device;
using user_material::Tensor;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

template <typename Error, typename Function> void rejects(Function run, std::string_view message) {
  try {
    run();
  } catch (const Error &error) {
    require(std::string_view(error.what()).find(message) != std::string_view::npos,
            "wrong user-material error");
    return;
  }
  throw std::runtime_error("invalid user-material request was accepted");
}

template <typename Left, typename Right> double difference(const Left &left, const Right &right) {
  double error = 0.;
  for (std::size_t i = 0; i < left.size(); ++i)
    error = std::max(error, std::abs(left[i] - right[i]));
  return error;
}

struct RejectedIncrement {};
} // namespace

int main(int argc, char **argv) try {
  require(argc == 3, "usage: check_user_material extension.so incompatible-version.so");
  const user_material::Material material(argv[1]);
  require(material.abi_version() == MFG_USER_MATERIAL_ABI_V1 &&
              material.id() == "fixture.maxwell.1" && material.parameter_count() == 4 &&
              material.state_components() == 12 &&
              material.supported_devices() == MFG_USER_MATERIAL_CPU &&
              material.supports(Device::cpu) && !material.supports(Device::cuda),
          "unexpected version or capabilities");
  std::cout << "material " << material.id() << ", ABI " << material.abi_version()
            << ", supported devices: cpu, CUDA requests rejected\n";
  rejects<std::runtime_error>([&] { user_material::Material incompatible(argv[2]); },
                              "ABI version");

  const std::vector<double> parameters{12500., 3400., 1100., .4};
  const generalized_maxwell::Material reference(parameters[0], parameters[1],
                                                {{parameters[2], parameters[3]}});
  auto accepted_reference = reference.initial_state();
  material_state::State points({1}, material.state_components());
  const Tensor ramp{.012, -.006, .003, .004, -.001, .002};
  const Tensor reverse{-.007, .009, -.002, -.003, .002, .001};
  const Tensor direction{.002, -.001, .003, -.002, .004, -.003};
  const Tensor zero{};
  struct Increment {
    Tensor strain;
    double duration_s;
    bool accept;
  };
  const std::array<Increment, 5> path{{{ramp, 0., true},
                                       {ramp, .7, true},
                                       {reverse, .15, false},
                                       {reverse, .15, true},
                                       {zero, 1.2, true}}};
  double stress_error = 0., strain_error = 0., state_error = 0., tangent_error = 0.;
  for (const auto &increment : path) {
    const auto &strain = increment.strain;
    const double duration = increment.duration_s;
    const auto snapshot = points.serialize();
    const auto expected = reference.evaluate(strain, accepted_reference, duration);
    const auto *input = points.accepted(false).point(0, 0);
    const std::vector<double> committed(input, input + material.state_components());
    const auto computed = material.evaluate(parameters, strain, direction, committed, duration);
    stress_error = std::max(stress_error, difference(computed.stress_MPa, expected.stress_MPa));
    const auto &branch = expected.state.overstress_MPa[0];
    for (std::size_t i = 0; i < branch.size(); ++i) {
      strain_error = std::max(strain_error, std::abs(computed.state[i] - expected.state.strain[i]));
      state_error = std::max(state_error, std::abs(computed.state[i + 6] - branch[i]));
    }

    auto plus = strain, minus = strain;
    constexpr double h = 1e-4;
    for (std::size_t i = 0; i < direction.size(); ++i) {
      plus[i] += h * direction[i];
      minus[i] -= h * direction[i];
    }
    const auto above = reference.evaluate(plus, accepted_reference, duration).stress_MPa;
    const auto below = reference.evaluate(minus, accepted_reference, duration).stress_MPa;
    Tensor fd{};
    for (std::size_t i = 0; i < fd.size(); ++i)
      fd[i] = (above[i] - below[i]) / (2. * h);
    tangent_error = std::max(tangent_error, difference(computed.tangent_action_MPa, fd));
    require(points.serialize() == snapshot, "material evaluation advanced accepted state");

    try {
      points.advance([&](auto &trial) {
        auto *values = trial.edit(false).point(0, 0);
        std::copy(computed.state.begin(), computed.state.end(), values);
        if (!increment.accept) {
          require(computed.state != committed, "rejection fixture did not change trial state");
          throw RejectedIncrement{};
        }
      });
      require(increment.accept, "rejected trial committed");
      accepted_reference = expected.state;
      const auto *accepted = points.accepted(false).point(0, 0);
      require(std::equal(computed.state.begin(), computed.state.end(), accepted),
              "accepted trial did not reach the state buffer");
    } catch (const RejectedIncrement &) {
      require(!increment.accept && points.serialize() == snapshot,
              "rejection advanced committed state");
    }
  }

  require(stress_error < 5e-12 && strain_error < 5e-12 && state_error < 5e-12 &&
              tangent_error < 2e-8,
          "user material did not match built-in Maxwell stress, state or tangent");
  const std::vector<double> virgin(12);
  rejects<std::invalid_argument>(
      [&] { material.evaluate(parameters, ramp, direction, virgin, 0., Device::cuda); },
      "unsupported");
  rejects<std::invalid_argument>(
      [&] { material.evaluate(parameters, ramp, direction, std::vector<double>(11), 0.); },
      "Invalid user-material");
  auto invalid = parameters;
  invalid[3] = 0.;
  const auto snapshot = points.serialize();
  rejects<std::invalid_argument>(
      [&] {
        points.advance([&](auto &) { material.evaluate(invalid, ramp, direction, virgin, 0.); });
      },
      "rejected its input");
  require(points.serialize() == snapshot, "callback failure advanced committed state");

  std::cout << std::setprecision(12) << "maximum stress error " << stress_error
            << " MPa, stored strain error " << strain_error << ", branch stress error "
            << state_error << " MPa, tangent FD error " << tangent_error << " MPa\n";
  std::cout << "PASS C user material ABI, built-in Maxwell parity, rollback and capabilities\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
