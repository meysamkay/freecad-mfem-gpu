// SPDX-License-Identifier: MIT
#pragma once

#include "hex27_lor.hpp"
#include "tet10_results.hpp"
#include "tet10_device_residual.hpp"
#include "tet10_body_force.hpp"
#include "tet10_surface_load.hpp"

#include <chrono>
#include <csignal>
#include <memory>

namespace tet10 {

namespace detail {

class CancellationMonitor : public mfem::IterativeSolverMonitor {
public:
  explicit CancellationMonitor(const volatile std::sig_atomic_t &flag) : flag_(flag) {}

  void check() const {
    if (flag_)
      throw std::runtime_error("Cancelled");
  }

  void MonitorResidual(int, mfem::real_t, const mfem::Vector &, bool) override { check(); }

private:
  const volatile std::sig_atomic_t &flag_;
};

} // namespace detail

inline job_reader::json solve(const job_reader::Job &job,
                              const volatile std::sig_atomic_t &cancelled, bool matrix_free,
                              const std::filesystem::path &job_path = {}) {
  using job_reader::json;
  using job_reader::ElementType;
  const auto &input = job.input;
  const auto type = job.element_type;
  const std::string family = job_reader::element_family_name(type);
  const auto element_type = type == ElementType::mixed ? json("mixed")
                                                       : input.at("elements").front().at("type");
  const bool cuda = mfem::Device::Allows(mfem::Backend::CUDA);
  const std::string backend = cuda ? "cuda" : "cpu";
  if (job_reader::requires_assembled_cpu(type) && (matrix_free || cuda))
    throw std::runtime_error(job_reader::cpu_only_hybrid_message);
  if (input.contains("contact"))
    throw std::runtime_error("Tet10 linear elasticity does not support contact");
  auto node_ids = result_node_ids(input);
  std::optional<ThermalExpansion> thermal;
  if (input.contains("thermal_expansion")) {
    if (type != ElementType::tet10 || matrix_free || cuda)
      throw std::runtime_error("thermal_expansion requires a linear Tet10 CPU job");
    for (const auto &[region, material] : job.region_materials)
      if (!material.isotropic())
        throw std::runtime_error("thermal_expansion requires isotropic elasticity in region " +
                                 std::to_string(region));
    thermal = ThermalExpansion::read(job, node_ids, job_path);
  }

  const auto settings = input.value("solver", json::object());
  if (!settings.is_object())
    throw std::runtime_error("solver must be an object");
  for (auto it = settings.begin(); it != settings.end(); ++it)
    if (it.key() != "max_linear" && it.key() != "relative_tolerance" &&
        it.key() != "absolute_tolerance" && it.key() != "preconditioner")
      throw std::runtime_error("unsupported " + family + " solver setting: " + it.key());
  const auto preconditioner_name = settings.value("preconditioner", json("jacobi"));
  const bool use_lor = preconditioner_name == "lor";
  if (!use_lor && preconditioner_name != "jacobi")
    throw std::runtime_error("solver.preconditioner must be jacobi or lor");
  if (use_lor && type != ElementType::hex27)
    throw std::runtime_error("solver.preconditioner lor requires a Hex27 job");
  const auto max_iterations = settings.value("max_linear", json(1000));
  const double relative = settings.value("relative_tolerance", 1e-10);
  const double absolute = settings.value("absolute_tolerance", 1e-12);
  if (!job_reader::is_nonnegative_integer(max_iterations) || max_iterations == 0 ||
      max_iterations.get<std::uint64_t>() > std::numeric_limits<int>::max() ||
      !(relative > 0.0 && relative < 1.0) || !std::isfinite(absolute) || absolute < 0.0)
    throw std::runtime_error("invalid " + family + " linear solver settings");

  detail::CancellationMonitor monitor(cancelled);
  monitor.check();
  json seconds = json::object(), stage_backend = json::object();
  auto started = std::chrono::steady_clock::now();
  const auto finish_stage = [&](const char *stage, const std::string &execution) {
#ifdef MFEM_USE_CUDA
    if (cuda && execution != "cpu") {
      const auto status = cudaDeviceSynchronize();
      if (status != cudaSuccess)
        throw std::runtime_error(std::string(stage) + ": " + cudaGetErrorString(status));
    }
#endif
    const auto now = std::chrono::steady_clock::now();
    seconds[stage] = std::chrono::duration<double>(now - started).count();
    stage_backend[stage] = execution;
    started = now;
  };
  std::unique_ptr<mfem::Operator> tangent;
  if (matrix_free) {
    if (type == ElementType::hex27)
      tangent = std::make_unique<VolumeDeviceResidual<27>>(job);
    else if (type == ElementType::hex8)
      tangent = std::make_unique<VolumeDeviceResidual<8>>(job);
    else
      tangent = std::make_unique<DeviceResidual>(job);
  } else {
    tangent = std::make_unique<mfem::SparseMatrix>(assemble_tangent(job));
  }
  const int size = tangent->Height();
  mfem::Vector loads(size);
  loads = 0.0;
  if (input.contains("loads")) {
    const auto &entries = input.at("loads");
    for (std::size_t i = 0; i < entries.size(); ++i) {
      const auto [dof, value] = nodal_value(entries[i], size, "loads[" + std::to_string(i) + "]");
      loads(dof) += value;
      if (!std::isfinite(loads(dof)))
        throw std::runtime_error("combined " + family + " nodal load is out of range");
    }
  }
  const bool has_body_force = input.contains("body_acceleration_mm_per_s2");
  const Point body_force = has_body_force ? add_body_forces(job, loads) : Point{};
  const bool has_surface_load = input.contains("surface_loads");
  const Point surface_force = has_surface_load ? add_surface_forces(job, loads) : Point{};
  Point applied{};
  for (int dof = 0; dof < size; ++dof)
    applied[dof % 3] += loads(dof);
  if (thermal)
    add_thermal_loads(job, *thermal, loads);
  finish_stage("operator_setup", "cpu");

  std::unique_ptr<DeviceConstraints> essential;
  std::unique_ptr<mfem::Operator> constrained;
  mfem::Vector rhs(loads), displacement(size);
  const auto prescribed = prescribed_dofs(job);
  if (prescribed.size() < 6)
    throw std::runtime_error(family + " requires constraints that remove all rigid body modes");
  if (matrix_free) {
    essential = std::make_unique<DeviceConstraints>(job);
    auto system = std::make_unique<mfem::ConstrainedOperator>(tangent.get(), essential->dofs);
    rhs.UseDevice(cuda);
    system->EliminateRHS(essential->values, rhs);
    displacement.UseDevice(cuda);
    displacement = essential->values;
    constrained = std::move(system);
  } else {
    auto system =
        std::make_unique<mfem::SparseMatrix>(static_cast<const mfem::SparseMatrix &>(*tangent));
    displacement = 0.0;
    for (const auto &[dof, value] : prescribed) {
      system->EliminateRowCol(dof, value, rhs);
      displacement(dof) = value;
    }
    constrained = std::move(system);
  }
  finish_stage("constraints", backend);

  std::unique_ptr<mfem::SparseMatrix> lor_matrix;
  if (use_lor) {
    monitor.check();
    lor_matrix = std::make_unique<mfem::SparseMatrix>(hex27::assemble_lor(job));
    finish_stage("lor_assembly", "cpu");
  }

  mfem::Vector diagonal(size);
  if (matrix_free)
    constrained->AssembleDiagonal(diagonal);
  else
    static_cast<const mfem::SparseMatrix &>(*constrained).GetDiag(diagonal);
  const auto *diagonal_host = diagonal.HostRead();
  const auto *rhs_host = rhs.HostRead();
  for (int dof = 0; dof < size; ++dof) {
    if (!std::isfinite(diagonal_host[dof]) || diagonal_host[dof] <= 0.0)
      throw std::runtime_error(family + " has an unused or invalid free DOF at node " +
                               std::to_string(dof / 3));
    if (!std::isfinite(rhs_host[dof]))
      throw std::runtime_error(family + " right-hand side exceeds the numeric range");
  }

  std::unique_ptr<mfem::Solver> preconditioner;
  if (use_lor) {
    preconditioner = std::make_unique<hex27::LorChebyshev>(*lor_matrix);
    if (cuda) {
      lor_matrix->ReadI();
      lor_matrix->ReadJ();
      lor_matrix->ReadData();
    }
  } else if (matrix_free)
    preconditioner = std::make_unique<mfem::OperatorJacobiSmoother>(diagonal, essential->dofs);
  else
    preconditioner =
        std::make_unique<mfem::DSmoother>(static_cast<const mfem::SparseMatrix &>(*constrained));
  mfem::CGSolver solver;
  solver.SetPreconditioner(*preconditioner);
  solver.SetOperator(*constrained);
  // Leave room between CG's preconditioned stopping norm and the physical force check below.
  solver.SetRelTol(0.05 * relative);
  solver.SetAbsTol(0.0);
  solver.SetMaxIter(max_iterations.get<int>());
  solver.SetPrintLevel(-1);
  solver.SetMonitor(monitor);
  solver.iterative_mode = true;
  finish_stage("preconditioner", use_lor && cuda ? "cpu+cuda" : backend);
  monitor.check();
  solver.Mult(rhs, displacement);
  monitor.check();
  if (matrix_free) {
    const auto *ids = essential->dofs.Read();
    const auto *values = essential->values.Read();
    auto *u = displacement.ReadWrite();
    mfem::forall(essential->dofs.Size(),
                 [=] MFEM_HOST_DEVICE(int i) { u[ids[i]] = values[ids[i]]; });
  } else {
    for (const auto &[dof, value] : prescribed)
      displacement(dof) = value;
  }
  finish_stage("linear_solve", backend);

  mfem::Vector imbalance(size);
  imbalance.UseDevice(cuda);
  tangent->Mult(displacement, imbalance);
  imbalance -= loads;
  finish_stage("equilibrium", backend);
  displacement.HostRead();
  imbalance.HostReadWrite();
  imbalance.UseDevice(false);
  rhs.HostReadWrite();
  rhs.UseDevice(false);
  for (int dof = 0; dof < size; ++dof)
    if (!std::isfinite(displacement(dof)) || !std::isfinite(imbalance(dof)))
      throw std::runtime_error("non-finite " + family + " displacement or force");
  json reactions = json::array(), values = json::array();
  Point support{};
  for (const auto &[dof, value] : prescribed) {
    reactions.push_back({{"node", dof / 3}, {"component", dof % 3}, {"value", imbalance(dof)}});
    support[dof % 3] += imbalance(dof);
    imbalance(dof) = 0.0;
  }
  for (int dof = 0; dof < size; dof += 3)
    values.push_back({displacement(dof), displacement(dof + 1), displacement(dof + 2)});
  const double residual = imbalance.Norml2();
  // Measure equilibrium on the original free rows in newtons, including the effect of pinned
  // values.
  for (const auto &[dof, value] : prescribed)
    rhs(dof) = 0.0;
  const double force_tolerance = absolute + relative * rhs.Norml2();
  if (!std::isfinite(residual) || !std::isfinite(force_tolerance) || residual > force_tolerance)
    throw std::runtime_error(
        family + " linear solve did not converge to the requested force tolerance");
  json result{{"schema_version", 2},
              {"status", "converged"},
              {"units", "mm_N_MPa"},
              {"device", backend},
              {"operator_backend", matrix_free ? backend + "_matrix_free" : "cpu_assembled"},
              {"nodes", size / 3},
              {"elements", job.elements.size()},
              {"displacement", values},
              {"reactions", reactions},
              {"support_reaction_N", support},
              {"applied_force_N", applied},
              {"linear_method", "cg"},
              {"linear_preconditioner", preconditioner_name},
              {"linear_iterations", solver.GetNumIterations()},
              {"linear_residual_N", residual},
              {"linear_force_tolerance_N", force_tolerance},
              {"element_type", element_type},
              {"node_ids", std::move(node_ids)}};
  if (type != ElementType::tet10) {
    result["element_connectivity"] = json::array();
    result["element_regions"] = json::array();
    for (const auto &element : job.elements) {
      result["element_connectivity"].push_back(element.nodes);
      result["element_regions"].push_back(element.region);
    }
    if (type == ElementType::mixed) {
      result["element_types"] = json::array();
      for (const auto &element : input.at("elements"))
        result["element_types"].push_back(element.at("type"));
    }
  } else {
    add_stress_results(job, displacement, result, thermal ? &*thermal : nullptr);
  }
  if (thermal)
    result["thermal_expansion"] = std::move(thermal->transfer);
  if (has_body_force)
    result["body_force_N"] = body_force;
  if (has_surface_load)
    result["surface_force_N"] = surface_force;
  monitor.check();
  finish_stage("postprocess", "cpu");
  result["stage_seconds"] = std::move(seconds);
  result["stage_backend"] = std::move(stage_backend);
  return result;
}

} // namespace tet10
