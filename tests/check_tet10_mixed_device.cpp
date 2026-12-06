// SPDX-License-Identifier: MIT
#include "tet10_mixed_cantilever.hpp"
#include "tet10_mixed_device.hpp"

#include <fstream>
#include <iostream>

namespace {
using job_reader::json;
using tet10::mixed::BlockTangentOperator;
using tet10::mixed::DeviceBlockPreconditioner;
using tet10::mixed::DeviceBlockTangent;
using tet10::mixed::ResidualOperator;

std::unique_ptr<mfem::BlockOperator> block_view(tet10::mixed::Tangent &tangent, bool reference) {
  if (reference)
    return std::make_unique<BlockTangentOperator>(tangent);
  return std::make_unique<DeviceBlockTangent>(tangent);
}

json fields(const mfem::Vector &vector, int displacement_size) {
  const auto *v = vector.HostRead();
  return {{"displacement", std::vector<double>(v, v + displacement_size)},
          {"pressure", std::vector<double>(v + displacement_size, v + vector.Size())}};
}

json curved_action(const job_reader::Job &job, bool reference) {
  const ResidualOperator mixed(job, 0.001);
  const int nu = tet10::dof_count(job);
  mfem::Vector u(nu), p(static_cast<int>(mixed.pressure_nodes().size()));
  for (int i = 0; i < u.Size(); ++i)
    u(i) = 0.03 * std::sin(0.7 * i);
  for (int i = 0; i < p.Size(); ++i)
    p(i) = 23 * std::cos(0.8 * i);
  auto tangent = mixed.linearize(u, p);
  const auto op = block_view(tangent, reference);
  mfem::Vector direction(op->Width()), action(op->Height());
  for (int i = 0; i < direction.Size(); ++i)
    direction(i) = (i < nu ? 1.0 : 30.0) * std::cos(0.4 + 0.65 * i);
  direction.UseDevice(true);
  action.UseDevice(true);
  op->Mult(direction, action);
  if (mfem::Device::Allows(mfem::Backend::DEVICE_MASK) && !action.GetMemory().DeviceIsValid())
    throw std::runtime_error("mixed action must produce a device-valid result");
  return fields(action, nu);
}

class TrueResidual : public mfem::IterativeSolverMonitor {
public:
  TrueResidual(const mfem::Operator &op, const mfem::BlockVector &rhs, const mfem::Array<int> &offsets)
      : op_(op), rhs_(rhs), residual_(offsets) {
    residual_.UseDevice(true);
    residual_.GetBlock(0).UseDevice(true);
    residual_.GetBlock(1).UseDevice(true);
  }

  void MonitorSolution(int, mfem::real_t, const mfem::Vector &x, bool) override {
    op_.Mult(x, residual_);
    residual_ -= rhs_;
    residual_.SyncToBlocks();
    force = residual_.GetBlock(0).Norml2();
    volume = residual_.GetBlock(1).Norml2();
    converged = force <= 1e-9 && volume <= 1e-11;
  }

  double force = 0.0, volume = 0.0;

private:
  const mfem::Operator &op_;
  const mfem::BlockVector &rhs_;
  mfem::BlockVector residual_;
};

json solve_beam(bool reference) {
  const auto beam = mixed_test::cantilever(2);
  const double lambda = beam.job.region_materials.at(7).isotropic()->first_lame_parameter();
  const ResidualOperator mixed(beam.job, 1.0 / lambda);
  const int nu = beam.load.Size();
  mfem::Vector u(nu), p(static_cast<int>(mixed.pressure_nodes().size()));
  u = 0.0;
  p = 0.0;
  auto tangent = mixed.linearize(u, p);
  tangent.constrain_displacement(beam.clamp);
  const auto op = block_view(tangent, reference);
  DeviceBlockPreconditioner preconditioner(tangent);
  const auto offsets = tangent.offsets();
  mfem::BlockVector rhs(offsets), solution(offsets);
  auto *load = rhs.HostWrite();
  std::copy_n(beam.load.HostRead(), nu, load);
  std::fill_n(load + nu, p.Size(), 0.0);
  rhs.UseDevice(true);
  solution.UseDevice(true);
  TrueResidual monitor(*op, rhs, offsets);
  mfem::MINRESSolver solver;
  solver.SetPreconditioner(preconditioner);
  solver.SetOperator(*op);
  solver.SetMonitor(monitor);
  solver.SetRelTol(0.0);
  solver.SetAbsTol(0.0);
  solver.SetMaxIter(1500);
  solver.SetPrintLevel(-1);
  solver.Mult(rhs, solution);
  if (!solver.GetConverged() || !monitor.HasConverged())
    throw std::runtime_error("mixed MINRES failed the true residual tolerances after " +
                             std::to_string(solver.GetNumIterations()) + " iterations");
  const auto *x = solution.HostRead();
  double clamp_error = 0.0;
  for (const int dof : beam.clamp)
    clamp_error = std::max(clamp_error, std::abs(x[dof]));
  if (!(clamp_error <= 1e-11))
    throw std::runtime_error("mixed solve changed a clamped displacement");
  return {{"elements", beam.job.elements.size()}, {"pressure_nodes", mixed.pressure_nodes()},
          {"iterations", solver.GetNumIterations()}, {"force_residual_N", monitor.force},
          {"volume_residual_mm3", monitor.volume}, {"clamp_max_error_mm", clamp_error},
          {"fields", fields(solution, nu)}};
}

double relative_error(const json &actual, const json &reference) {
  const auto a = actual.get<std::vector<double>>(), b = reference.get<std::vector<double>>();
  if (a.size() != b.size())
    throw std::runtime_error("mixed parity field lengths differ");
  double diff = 0.0, norm = 0.0;
  for (std::size_t i = 0; i < b.size(); ++i) {
    const double delta = a[i] - b[i];
    diff += delta * delta;
    norm += b[i] * b[i];
  }
  if (!(norm > 0.0) || !std::isfinite(norm) || !std::isfinite(diff))
    throw std::runtime_error("invalid mixed parity norm");
  return std::sqrt(diff / norm);
}
} // namespace

int main(int argc, char **argv) try {
  if (argc < 4 || argc > 5)
    throw std::runtime_error(
        "usage: check_tet10_mixed_device curved.json reference|cpu|debug|cuda out.json [reference.json]");
  const std::string mode = argv[2];
  const bool reference = mode == "reference";
  const auto backend = reference ? "cpu" : mode;
  if ((backend != "cpu" && backend != "cuda" && backend != "debug") ||
      argc != (reference ? 4 : 5))
    throw std::runtime_error("expected reference output or a backend comparison against it");
  if (backend == "cuda") {
#ifdef MFEM_USE_CUDA
    int devices = 0;
    const auto status = cudaGetDeviceCount(&devices);
    if (status != cudaSuccess || devices == 0) {
      std::cerr << "CUDA unavailable: " << cudaGetErrorName(status) << " ("
                << cudaGetErrorString(status) << "), visible devices=" << devices << '\n';
      return 2;
    }
#else
    throw std::runtime_error("CUDA unavailable: built against CPU MFEM");
#endif
  }
  mfem::Device device(backend.c_str());
  device.Print();
  if (backend == "cuda" && !mfem::Device::Allows(mfem::Backend::CUDA))
    throw std::runtime_error("native CUDA backend was not enabled");
  std::ifstream fixture(argv[1]);
  json result{{"backend", backend}, {"mode", mode}, {"preconditioner", "chebyshev_pressure_mass"},
              {"curved_action", curved_action(job_reader::read(fixture), reference)},
              {"solve", solve_beam(reference)}};
  if (!reference) {
    std::ifstream input(argv[4]);
    const auto cpu = json::parse(input);
    if (cpu.at("mode") != "reference" ||
        cpu.at("solve").at("pressure_nodes") != result.at("solve").at("pressure_nodes"))
      throw std::runtime_error("mixed comparison requires a matching CPU reference");
    const int cpu_iterations = cpu.at("solve").at("iterations");
    const int iterations = result.at("solve").at("iterations");
    // Roundoff in the Krylov reductions can shift the stopping iteration on this saddle system.
    const int iteration_tolerance = std::max(8, cpu_iterations / 5);
    json parity{{"iteration_difference", std::abs(iterations - cpu_iterations)},
                {"iteration_tolerance", iteration_tolerance}};
    bool passed = std::abs(iterations - cpu_iterations) <= iteration_tolerance;
    for (const char *field : {"displacement", "pressure"}) {
      const double action = relative_error(result.at("curved_action").at(field),
                                           cpu.at("curved_action").at(field));
      const double solve = relative_error(result.at("solve").at("fields").at(field),
                                          cpu.at("solve").at("fields").at(field));
      parity[field] = {{"action_relative_l2", action}, {"solution_relative_l2", solve}};
      passed &= action <= 1e-12 && solve <= 1e-7;
    }
    result["parity"] = std::move(parity);
    if (!passed)
      throw std::runtime_error("mixed parity tolerance exceeded: " + result.at("parity").dump());
  }
  std::ofstream output(argv[3]);
  output << result.dump(2) << '\n';
  output.flush();
  if (!output)
    throw std::runtime_error("failed to write mixed parity report");
  const auto &solve = result.at("solve");
  std::cout << "PASS " << mode << " mixed MINRES, iterations " << solve.at("iterations")
            << ", force residual " << solve.at("force_residual_N")
            << " N, volume residual " << solve.at("volume_residual_mm3") << " mm^3\n";
  if (!reference)
    std::cout << result.at("parity").dump() << '\n';
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
