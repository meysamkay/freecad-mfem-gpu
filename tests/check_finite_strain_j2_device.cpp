// SPDX-License-Identifier: MIT
#include "finite_strain_j2.hpp"
#include "finite_strain_j2_device.hpp"
#include "material_point_state.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace finite_strain_j2;
using BatchResult = device::Result;
using PointState = material_state::State;
using Matrix = mfem::DenseMatrix;
using mfem::real_t;
constexpr int count = 257, state_size = device::state_components;
constexpr int load = 0, unload = 1, reload = 2;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

Matrix elastic_unload(const State &state) {
  const auto metric = detail::tensor_matrix(state.inverse_plastic_metric);
  Matrix axes(3);
  std::array<real_t, 3> eigenvalues;
  metric.CalcEigenvalues(eigenvalues.data(), axes.Data());
  SymmetricTensor stretch{};
  for (int i = 0; i < 3; ++i)
    stretch[i] = std::exp(0.0005) / std::sqrt(eigenvalues[i]);
  return detail::tensor_matrix(detail::spectral_tensor(axes, stretch));
}

struct Expected {
  State state;
  BatchResult result;
};

Expected reference(const Material &material, const device::Parameters &parameters,
                   const Matrix &F, const Matrix &direction, const State &committed) {
  const auto response = material.evaluate(F, committed);
  Expected expected{response.state, {}};
  const auto &tau = response.kirchhoff_stress_MPa;
  std::copy(tau.begin(), tau.end(), expected.result.kirchhoff_MPa);
  const auto action = material.first_piola_tangent_action(F, committed, direction);
  std::copy_n(action.Data(), 9, expected.result.first_piola_action_MPa);
  // Independent complementary form of quadratic Hencky energy from stress.
  const double pressure = (tau[0] + tau[1] + tau[2]) / 3;
  double norm2 = 0;
  for (int i = 0; i < 6; ++i) {
    const double value = tau[i] - (i < 3 ? pressure : 0);
    norm2 += (i < 3 ? 1 : 2) * value * value;
  }
  const auto alpha = response.state.equivalent_plastic_strain;
  expected.result.elastic_energy_MPa = pressure * pressure / (2 * parameters.bulk_MPa) +
                                       norm2 / (4 * parameters.shear_MPa);
  expected.result.hardening_energy_MPa = 0.5 * parameters.hardening_MPa * alpha * alpha;
  expected.result.dissipated_energy_MPa = parameters.yield_MPa * alpha;
  return expected;
}

std::array<real_t, state_size> pack(const State &state) {
  const auto &m = state.inverse_plastic_metric;
  return {m[0], m[1], m[2], m[3], m[4], m[5], state.equivalent_plastic_strain};
}

struct Errors {
  double stress = 0, tangent = 0, state = 0, energy = 0;
};

void compare(Errors &errors, const Expected &expected, const BatchResult &actual, const real_t *state) {
  require(actual.valid == 1, "device batch rejected a valid material point");
  const auto expected_state = pack(expected.state);
  for (int i = 0; i < state_size; ++i)
    errors.state = std::max(errors.state, std::abs(state[i] - expected_state[i]));
  for (int i = 0; i < 6; ++i)
    errors.stress = std::max(errors.stress, std::abs(actual.kirchhoff_MPa[i] - expected.result.kirchhoff_MPa[i]));
  double difference2 = 0, norm2 = 0;
  for (int i = 0; i < 9; ++i) {
    const double diff = actual.first_piola_action_MPa[i] - expected.result.first_piola_action_MPa[i];
    difference2 += diff * diff;
    norm2 += expected.result.first_piola_action_MPa[i] * expected.result.first_piola_action_MPa[i];
  }
  errors.tangent = std::max(errors.tangent, std::sqrt(difference2 / std::max(1.0, norm2)));
  errors.energy = std::max({errors.energy, std::abs(actual.elastic_energy_MPa - expected.result.elastic_energy_MPa),
                           std::abs(actual.hardening_energy_MPa - expected.result.hardening_energy_MPa),
                           std::abs(actual.dissipated_energy_MPa - expected.result.dissipated_energy_MPa)});
}

void check_residency(std::initializer_list<const void *> pointers, bool cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda)
    for (auto *pointer : pointers) {
      cudaPointerAttributes attributes{};
      require(cudaPointerGetAttributes(&attributes, pointer) == cudaSuccess &&
                  attributes.type == cudaMemoryTypeDevice,
              "batch input, state or result is not CUDA resident");
    }
#else
  (void)pointers;
  (void)cuda;
#endif
}

struct Step {
  Step() : deformation(9 * count) {}
  mfem::Vector deformation;
  std::vector<Expected> reference;
};

void verify(const char *checkpoint_path, bool cuda) {
  PointState state({129, 0, 128}, state_size);
  auto virgin = state.serialize();
  const auto initial = pack({});
  for (int i = 0; i < count; ++i)
    for (int c = 0; c < state_size; ++c)
      virgin["accepted"][i * state_size + c] = initial[c];
  state.restore(virgin);
  mfem::Array<device::Parameters> parameters(count);
  auto *params = parameters.HostWrite();
  mfem::Vector direction(9 * count);
  auto *directions = direction.HostWrite();
  std::array<Step, 3> path;
  for (auto &step : path)
    step.reference.reserve(count);
  for (int i = 0; i < count; ++i) {
    constexpr double nu = 0.3, H = 1800;
    const double E = 200000 + 10000 * (i % 3);
    const double yield = 230 + 10 * (i % 5);
    const Material material(E, nu, yield, H);
    params[i] = {E / (2 * (1 + nu)), E / (3 * (1 - 2 * nu)), yield, H};
    Matrix D(3);
    for (int k = 0; k < 9; ++k)
      D.Data()[k] = 0.04 * (k - 4) + 0.015 * (i % 3);
    std::copy_n(D.Data(), 9, directions + 9 * i);
    State committed;
    for (int step = load; step <= reload; ++step) {
      Matrix F(3);
      F = 0.0;
      if (step == unload) {
        F = elastic_unload(committed);
      } else {
        F(0, 0) = step == load ? 1.08 + 0.002 * (i % 4) : 0.91;
        F(1, 1) = 0.98;
        F(2, 2) = step == load ? 0.98 : 1.12;
        if ((i % 2) != 0 || step == reload) {
          F(0, 1) = step == load ? 0.075 : -0.14;
          F(1, 2) = 0.031;
        }
      }
      std::copy_n(F.Data(), 9, path[step].deformation.HostReadWrite() + 9 * i);
      auto expected = reference(material, params[i], F, D, committed);
      require((expected.state.equivalent_plastic_strain > committed.equivalent_plastic_strain) == (step != unload),
              "reference failed to exercise the load or unload branch");
      committed = expected.state;
      path[step].reference.push_back(expected);
    }
  }

  mfem::Array<BatchResult> results(count);
  Errors errors;
  const auto execute = [&](PointState &points, const mfem::Vector &F, PointState::Trial &trial) {
    auto *output = results.Write();
    const auto *material = parameters.Read();
    const auto *deformation = F.Read();
    const auto *increment = direction.Read();
    const auto *accepted = points.accepted().values;
    auto *next = trial.edit().values;
    check_residency({output, material, deformation, increment, accepted, next}, cuda);
    device::evaluate_batch(count, material, deformation, increment, accepted, next, output);
    return results.HostRead();
  };
  const auto advance = [&](PointState &points, int step) {
    points.advance([&](auto &trial) {
      const auto *actual = execute(points, path[step].deformation, trial);
      const auto *next = trial.edit(false).values;
      for (int i = 0; i < count; ++i)
        compare(errors, path[step].reference[i], actual[i], next + state_size * i);
    });
  };
  advance(state, load);
  const auto loaded = results.HostRead()[0];
  const auto snapshot = state.serialize();
  {
    std::ofstream file(checkpoint_path);
    file << snapshot.dump() << '\n';
    file.close();
    require(bool(file), "cannot write material checkpoint");
  }
  // Reject a batch after valid points have written trial values.
  struct Rejected {};
  mfem::Vector invalid(path[reload].deformation);
  auto *inverted = invalid.HostReadWrite();
  std::fill_n(inverted, 9, 0);
  inverted[0] = -1;
  inverted[4] = inverted[8] = 1;
  try {
    state.advance([&](auto &trial) {
      const auto *actual = execute(state, invalid, trial);
      require(actual[0].valid == 0 && actual[1].valid == 1, "invalid batch was not isolated by point");
      throw Rejected{};
    });
    throw std::runtime_error("expected rejected batch");
  } catch (const Rejected &) {
  }
  require(state.serialize() == snapshot, "rejection changed committed plastic state");

  PointState restarted({129, 0, 128}, state_size);
  std::ifstream file(checkpoint_path);
  restarted.restore(PointState::json::parse(file));
  for (int step = unload; step <= reload; ++step) {
    advance(state, step);
    const std::vector<BatchResult> uninterrupted(results.HostRead(), results.HostRead() + count);
    advance(restarted, step);
    require(state.serialize() == restarted.serialize(), "restart changed the committed plastic state");
    if (step == unload) {
      require(state.serialize() == snapshot, "elastic unloading changed the accepted plastic state");
      const auto &unloaded = uninterrupted[0];
      require(unloaded.elastic_energy_MPa < loaded.elastic_energy_MPa &&
                  unloaded.hardening_energy_MPa == loaded.hardening_energy_MPa &&
                  unloaded.dissipated_energy_MPa == loaded.dissipated_energy_MPa,
              "elastic unloading did not preserve hardening and dissipation");
      std::cout << "Point 0 elastic energy on load/unload " << loaded.elastic_energy_MPa << ' '
                << unloaded.elastic_energy_MPa << " MPa, retained hardening and dissipation "
                << unloaded.hardening_energy_MPa << ' ' << unloaded.dissipated_energy_MPa << " MPa\n";
    }
    const auto *actual = results.HostRead();
    for (int i = 0; i < count; ++i)
      require(actual[i].elastic_energy_MPa == uninterrupted[i].elastic_energy_MPa &&
                  actual[i].hardening_energy_MPa == uninterrupted[i].hardening_energy_MPa &&
                  actual[i].dissipated_energy_MPa == uninterrupted[i].dissipated_energy_MPa,
              "restart changed the point energies");
  }
  std::cout << "Points " << count << ", max Kirchhoff error " << errors.stress << " MPa, tangent relative L2 "
            << errors.tangent << ", state error " << errors.state << ", energy error " << errors.energy << " MPa\n";
  require(errors.stress <= 1e-7 && errors.tangent <= 1e-8 && errors.state <= 1e-11 && errors.energy <= 1e-9,
          "finite-strain J2 batch disagrees with CPU reference");
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 3 ? argv[1] : "";
  require(backend == "cpu" || backend == "debug" || backend == "cuda",
          "usage: check_finite_strain_j2_device cpu|debug|cuda checkpoint.json");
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
  mfem::Device backend_device(argv[1]);
  if (cuda)
    require(mfem::Device::Allows(mfem::Backend::CUDA), "native CUDA backend inactive");
  if (backend == "debug")
    require(mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "debug-device backend inactive");
  backend_device.Print();
  std::cout << std::setprecision(12);
  verify(argv[2], cuda);
  std::cout << "PASS " << backend << " finite-strain J2 state, tangent and energy through unloading and restart\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
