// SPDX-License-Identifier: MIT
#include "explicit_prestress.hpp"
#include "explicit_step_limit.hpp"

#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using checkpoint::json;
constexpr int elements = 20, bar_nodes = elements + 1, nodes = 2 * bar_nodes;
constexpr int left_tip = 3 * (bar_nodes - 1), right_tip = 3 * bar_nodes;
constexpr double length = 20., rho = 1e-6, axial_rigidity = 10000., area = 10.;
constexpr double gap = .1, preload_N = 5., launch = 120., penalty = 10000.;
constexpr double h = length / elements, spring = axial_rigidity / h, bar_mass = rho * area * length;
constexpr double prestress_energy = .5 * preload_N * preload_N * length / axial_rigidity;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

void connect(mfem::SparseMatrix &K, int a, int b, double k) {
  K.Add(a, a, k);
  K.Add(b, b, k);
  K.Add(a, b, -k);
  K.Add(b, a, -k);
}

mfem::SparseMatrix stiffness(bool closed) {
  mfem::SparseMatrix K(3 * nodes);
  for (int first : {0, 3 * bar_nodes})
    for (int e = 0; e < elements; ++e)
      connect(K, first + 3 * e, first + 3 * (e + 1), spring);
  if (closed)
    connect(K, left_tip, right_tip, penalty);
  K.Finalize();
  K.UseGPUSparse(false);
  return K;
}

checkpoint::Fingerprint fingerprint() {
  auto points = json::array(), connectivity = json::array();
  for (int bar = 0; bar < 2; ++bar) {
    for (int i = 0; i <= elements; ++i)
      points.push_back({bar * (length + gap) + i * h, 0, 0});
    for (int i = 0; i < elements; ++i)
      connectivity.push_back({bar * bar_nodes + i, bar * bar_nodes + i + 1});
  }
  return checkpoint::Fingerprint({{"nodes", points}, {"elements", connectivity}, {"axial_rigidity_N", axial_rigidity},
      {"preload_N", preload_N}, {"steps", 1}, {"analysis", "balanced_axial_bar_preload"}});
}

void write_preload(const std::filesystem::path &path, const checkpoint::Fingerprint &model) {
  // Fix the left end for the static solve to remove the rigid translation.
  // Its reaction is the balancing held force applied at release.
  mfem::DenseMatrix K(elements);
  K = 0.;
  for (int i = 0; i < elements; ++i)
    K(i, i) = i == elements - 1 ? spring : 2 * spring;
  for (int i = 0; i < elements - 1; ++i)
    K(i, i + 1) = K(i + 1, i) = -spring;
  mfem::Vector load(elements), axial(elements), residual(elements);
  load = 0.;
  load[elements - 1] = preload_N;
  mfem::DenseMatrixInverse(K, true).Mult(load, axial);
  K.Mult(axial, residual);
  residual -= load;
  require(residual.Normlinf() <= 1e-10, "Static impact preload did not converge");
  std::vector<double> u(3 * nodes);
  for (int i = 1; i <= elements; ++i)
    u[3 * i] = axial[i - 1];
  auto data = model.metadata(1, 1.);
  data["displacement"] = u;
  data["history"] = json::array({{{"step", 1}, {"steps", 1}, {"iteration", 0},
      {"residual_N", residual.Normlinf()}, {"min_J", 1 + preload_N / axial_rigidity}}});
  checkpoint::write(path, data);
}

void verify_gpu(const transient::ExplicitContactState &state, bool cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda) {
    require(cudaDeviceSynchronize() == cudaSuccess, "CUDA explicit impact action failed");
    for (const auto *v : {&state.displacement, &state.half_velocity}) {
      cudaPointerAttributes attributes{};
      require(v->GetMemory().DeviceIsValid() && cudaPointerGetAttributes(&attributes, v->Read()) == cudaSuccess &&
              attributes.type == cudaMemoryTypeDevice, "Explicit impact state was not CUDA resident after the step");
    }
  }
#else
  (void)state;
  (void)cuda;
#endif
}

json run(const std::filesystem::path &path, const checkpoint::Fingerprint &model, const mfem::SparseMatrix &K,
         const mfem::Vector &mass, double dt, int steps, bool cuda) {
  using namespace contact_search;
  const InterfaceLink link{{bar_nodes, bar_nodes - 1, 0, 0}, {1, -1, 0, 0},
                           make_friction_frame({0, 1, 0}, {0, 0, 1}), gap};
  const transient::ExplicitContactDynamics dynamics(K, mass, {link}, penalty, dt);
  const auto schedule = load_steps::schedule(json::object(), {{"steps", 1}});
  mfem::Vector held(3 * nodes), speed(3 * nodes);
  held = 0.;
  speed = 0.;
  held[0] = -preload_N;
  held[left_tip] = preload_N;
  for (int i = 0; i < bar_nodes; ++i)
    speed[3 * i] = launch;
  auto state = transient::release_prestress(path, model, schedule, K, held, speed, dynamics, 1e-10);
  const double expected_energy = prestress_energy + .5 * bar_mass * launch * launch;
  const auto initial = dynamics.energy(state);
  require(std::abs(initial.internal_N_mm - prestress_energy) <= 1e-12 &&
          std::abs(initial.kinetic_N_mm - .5 * bar_mass * launch * launch) <= 1e-12 &&
          initial.contact_N_mm == 0., "Prestress transfer did not preserve initial strain and kinetic energies");
  bool closed = false;
  double energy_error = 0., momentum_error = 0.;
  auto result = json::array();
  for (int i = 0; i <= steps; ++i) {
    if (i != 0) {
      dynamics.advance(state);
      if (i == 1 || i == steps)
        verify_gpu(state, cuda);
    }
    const auto report = dynamics.energy(state);
    const auto *u = state.displacement.HostRead();
    const double total = report.kinetic_N_mm + report.internal_N_mm + report.contact_N_mm;
    energy_error = std::max(energy_error, std::abs(total - expected_energy));
    momentum_error = std::max(momentum_error, std::abs(report.momentum_N_s[0] - bar_mass * launch));
    closed = closed || report.contact_N_mm > 0.;
    result.push_back({{"time_s", i * dt}, {"left_tip_mm", u[left_tip]}, {"right_tip_mm", u[right_tip]},
                      {"kinetic_N_mm", report.kinetic_N_mm}, {"internal_N_mm", report.internal_N_mm},
                      {"contact_N_mm", report.contact_N_mm}});
  }
  require(closed && result.back().at("contact_N_mm") == 0. &&
          energy_error <= 1e-3 && momentum_error <= 1e-12, "Prestressed impact failed energy, momentum or separation");
  std::cout << steps << " steps at " << dt << " s, initial strain energy " << initial.internal_N_mm
            << " N mm, max energy error " << energy_error << " N mm, momentum error " << momentum_error << " N s\n";
  return result;
}

double trajectory_error(const json &coarse, const json &fine) {
  require(fine.size() == 2 * coarse.size() - 1, "Impact refinement grids differ");
  double error = 0;
  for (std::size_t i = 0; i < coarse.size(); ++i)
    for (const auto *key : {"left_tip_mm", "right_tip_mm"})
      error = std::max(error, std::abs(coarse[i].at(key).get<double>() - fine[2 * i].at(key).get<double>()));
  return error;
}

void compare(const json &cpu, const json &actual) {
  require(cpu.size() == actual.size(), "Impact history sizes differ");
  double trajectory = 0, energy = 0;
  for (std::size_t i = 0; i < cpu.size(); ++i) {
    require(cpu[i].at("time_s") == actual[i].at("time_s"), "Impact timestamps differ");
    for (const auto *key : {"left_tip_mm", "right_tip_mm"})
      trajectory = std::max(trajectory, std::abs(cpu[i].at(key).get<double>() - actual[i].at(key).get<double>()));
    for (const auto *key : {"kinetic_N_mm", "internal_N_mm", "contact_N_mm"})
      energy = std::max(energy, std::abs(cpu[i].at(key).get<double>() - actual[i].at(key).get<double>()));
  }
  std::cout << "CPU parity trajectory " << trajectory << " mm, energy " << energy << " N mm\n";
  require(trajectory <= 1e-10 && energy <= 1e-9, "Explicit impact backend parity failed");
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 4 || argc == 5 ? argv[1] : "";
  const bool cuda = backend == "cuda";
  require(backend == "cpu" || backend == "debug" || cuda,
          "usage: check_explicit_prestress cpu|debug|cuda preload.json output.json [cpu.json]");
  if (cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << ", visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("Impact check was built without CUDA");
#endif
    require(argc == 5, "CUDA impact requires CPU parity data");
  }
  mfem::Device device(argv[1]);
  require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA), "Native CUDA backend inactive");
  require(backend != "debug" || mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "Debug backend inactive");
  device.Print();
  std::cout << std::setprecision(12);
  const auto K = stiffness(false), closed = stiffness(true);
  mfem::Vector mass(nodes), diagonal(3 * nodes);
  for (int i = 0; i < nodes; ++i) {
    const int local = i % bar_nodes;
    mass[i] = rho * area * h * (local == 0 || local == elements ? .5 : 1.);
    for (int d = 0; d < 3; ++d)
      diagonal[3 * i + d] = mass[i];
  }
  const auto model = fingerprint();
  if (backend == "cpu" && argc == 4)
    write_preload(argv[2], model);
  const double dt = .2 * transient::LumpedStepEstimate(closed).estimate(diagonal, .9).safe_step_s;
  const int steps = static_cast<int>(.0028 / dt);
  const auto coarse = run(argv[2], model, K, mass, dt, steps, cuda);
  const auto medium = run(argv[2], model, K, mass, dt / 2, 2 * steps, cuda);
  const auto fine = run(argv[2], model, K, mass, dt / 4, 4 * steps, cuda);
  const double before = trajectory_error(coarse, medium), after = trajectory_error(medium, fine);
  std::cout << "Aligned trajectory changes " << before << " mm, then " << after << " mm\n";
  require(after < .6 * before && after <= 5e-4, "Explicit impact trajectory refinement failed");
  if (argc == 5) {
    std::ifstream reference(argv[4]);
    compare(json::parse(reference).at("frames"), fine);
  }
  checkpoint::write(argv[3], {{"backend", backend}, {"frames", fine}});
  std::cout << "Stage backends: prestress_load=cpu, elastic_action=" << backend << ", contact=cpu, update=" << backend
            << ", energy=cpu, steps=" << 7 * steps << '\n'
            << "PASS " << backend << " explicit prestress transfer and impact refinement\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
