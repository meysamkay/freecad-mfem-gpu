// SPDX-License-Identifier: MIT
#include "hex27_lor.hpp"
#include "tet10_device_residual.hpp"

#include <chrono>
#include <fstream>
#include <iostream>

namespace {
using job_reader::json;
constexpr double tolerance = 1e-8;

// Match termination on the physical residual for both preconditioners.
class ForceResidual : public mfem::IterativeSolverMonitor {
public:
  ForceResidual(const mfem::Operator &op, const mfem::Vector &rhs)
      : op_(op), rhs_(rhs), residual_(rhs.Size()), norm_(rhs.Norml2()) {}

  void MonitorSolution(int, mfem::real_t, const mfem::Vector &x, bool) override {
    op_.Mult(x, residual_);
    residual_ -= rhs_;
    relative_error = residual_.Norml2() / norm_;
    converged = relative_error <= tolerance;
  }

  double relative_error = 0.0;

private:
  const mfem::Operator &op_;
  const mfem::Vector &rhs_;
  mfem::Vector residual_;
  double norm_;
};

json solve(const mfem::Operator &op, const mfem::Vector &rhs, mfem::Solver &preconditioner,
           mfem::Vector &x) {
  ForceResidual monitor(op, rhs);
  mfem::CGSolver cg;
  cg.SetPreconditioner(preconditioner);
  cg.SetOperator(op);
  cg.SetMonitor(monitor);
  cg.SetRelTol(0.0);
  cg.SetAbsTol(0.0);
  cg.SetMaxIter(1000);
  cg.SetPrintLevel(-1);
  cg.iterative_mode = true;
  cg.Mult(rhs, x);
  if (!cg.GetConverged() || !(monitor.relative_error <= tolerance))
    throw std::runtime_error("Hex27 PCG failed the true residual check");
  return {{"iterations", cg.GetNumIterations()}, {"true_relative_residual", monitor.relative_error}};
}

void check(const std::string &backend, const char *fixture) {
  std::ifstream file(fixture);
  const auto job = job_reader::read(file);
  using Clock = std::chrono::steady_clock;
  auto start = Clock::now();
  json stages = json::object();
  const auto finish = [&](const char *stage, const std::string &execution) {
#ifdef MFEM_USE_CUDA
    if (backend == "cuda" && execution != "cpu") {
      const auto status = cudaDeviceSynchronize();
      if (status != cudaSuccess)
        throw std::runtime_error(std::string(stage) + ": " + cudaGetErrorString(status));
    }
#endif
    const auto now = Clock::now();
    stages[stage] = {{"backend", execution}, {"seconds", std::chrono::duration<double>(now - start).count()}};
    start = now;
  };
  tet10::VolumeDeviceResidual<27> packed(job);
  const tet10::DeviceConstraints essential(job);
  finish("high_order_pack", "cpu");
  auto low = hex27::assemble_lor(job);
  const int size = packed.Height();
  const std::size_t csr_bytes = (std::size_t(size) + 1) * sizeof(int) +
                               std::size_t(low.HostReadI()[size]) * (sizeof(int) + sizeof(mfem::real_t));
  finish("lor_assembly", "cpu");
  mfem::ConstrainedOperator op(&packed, essential.dofs);
  mfem::Vector rhs(size), diagonal(size), warm(size);
  auto *force = rhs.HostWrite();
  std::fill_n(force, size, 0.0);
  for (const auto &entry : job.input.at("loads")) {
    const auto [dof, value] = tet10::nodal_value(entry, size, "loads");
    force[dof] += value;
  }
  finish("load_assembly", "cpu");
  rhs.UseDevice(true);
  op.EliminateRHS(essential.values, rhs);
  finish("constraints_and_high_order_upload", backend);

  diagonal.UseDevice(true);
  op.AssembleDiagonal(diagonal);
  mfem::OperatorJacobiSmoother jacobi(diagonal, essential.dofs);
  jacobi.Mult(rhs, warm);
  finish("jacobi_prepare", backend);
  mfem::Vector x_jacobi(essential.values);
  const auto base = solve(op, rhs, jacobi, x_jacobi);
  finish("jacobi_pcg_with_residual_checks", backend);

  hex27::LorChebyshev lor(low);
  lor.Mult(rhs, warm);
  finish("lor_coefficients_upload_and_warmup", backend == "cuda" ? "cpu+cuda" : "cpu");
  mfem::Vector x_lor(essential.values);
  const auto refined = solve(op, rhs, lor, x_lor);
  finish("lor_pcg_with_residual_checks", backend);

  const auto *x = x_lor.HostRead();
  const auto *base_x = x_jacobi.HostRead();
  double difference = 0.0, norm = 0.0;
  for (int i = 0; i < size; ++i) {
    const auto delta = x[i] - base_x[i];
    difference += delta * delta;
    norm += base_x[i] * base_x[i];
  }
  for (const auto &[dof, prescribed] : tet10::prescribed_dofs(job))
    if (std::abs(x[dof] - prescribed) > 1e-12 || std::abs(base_x[dof] - prescribed) > 1e-12)
      throw std::runtime_error("Hex27 constrained displacement changed");
  const auto displacement_error = std::sqrt(difference / norm);
  if (!(displacement_error <= 1e-6))
    throw std::runtime_error("Hex27 LOR and Jacobi solutions differ");
  finish("solution_readback_and_comparison", backend == "cuda" ? "cpu+cuda" : "cpu");

  std::cout << json{{"fixture", fixture}, {"backend", backend}, {"hex27_elements", job.elements.size()},
                    {"dofs", size}, {"jacobi", base}, {"lor", refined},
                    {"relative_displacement_difference", displacement_error},
                    {"true_residual_tolerance", tolerance},
                    {"memory_analytic_bytes", {{"high_order_packed", packed.packed_bytes()},
                                                {"jacobi_diagonals", 2 * std::size_t(size) * sizeof(mfem::real_t)},
                                                {"lor_csr", csr_bytes}, {"lor_vectors", lor.vector_bytes()}}},
                    {"stages", stages}}.dump() << '\n';
}
} // namespace

int main(int argc, char **argv) {
  try {
    if (argc < 3)
      throw std::runtime_error("usage: check_hex27_lor cpu|cuda hex27.job.json [...]");
    const std::string backend = argv[1];
    if (backend != "cpu" && backend != "cuda")
      throw std::runtime_error("backend must be cpu or cuda");
    if (backend == "cuda") {
#ifdef MFEM_USE_CUDA
      int count = 0;
      const auto status = cudaGetDeviceCount(&count);
      if (status != cudaSuccess || count == 0) {
        std::cerr << "CUDA unavailable: " << cudaGetErrorName(status) << " ("
                  << cudaGetErrorString(status) << "), visible devices=" << count << '\n';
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
    for (int i = 2; i < argc; ++i)
      check(backend, argv[i]);
    std::cout << "PASS " << backend << " Hex27 low-order-refined preconditioner\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
