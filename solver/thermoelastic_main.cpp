// SPDX-License-Identifier: MIT
#include "thermoelastic.hpp"
#include "tet10_results.hpp"

#include <fstream>
#include <iostream>

namespace {
using job_reader::json;
using thermoelastic::State;

void require(bool valid, const char *message) {
  if (!valid)
    throw std::runtime_error(message);
}

double real(const json &value) {
  require(value.is_number() && std::isfinite(value.get<double>()), "Expected a finite number");
  return value.get<double>();
}

void verify_backend(const mfem::Vector &output, bool cuda) {
#ifdef MFEM_USE_CUDA
  if (cuda) {
    cudaPointerAttributes attributes{};
    require(cudaDeviceSynchronize() == cudaSuccess && output.GetMemory().DeviceIsValid() &&
                cudaPointerGetAttributes(&attributes, output.Read()) == cudaSuccess &&
                attributes.type == cudaMemoryTypeDevice,
            "Thermoelastic action failed CUDA execution or residency");
  }
#else
  (void)output;
  (void)cuda;
#endif
}

class TangentAction : public mfem::Operator {
public:
  TangentAction(const mfem::SparseMatrix &matrix, bool cuda)
      : mfem::Operator(matrix.Height()), matrix_(matrix), cuda_(cuda) {}

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    matrix_.Mult(x, y);
    if (calls == 0)
      verify_backend(y, cuda_);
    ++calls;
  }

  mutable int calls = 0;

private:
  const mfem::SparseMatrix &matrix_;
  bool cuda_;
};

json solve(const job_reader::Job &job, const std::string &backend) {
  const auto &input = job.input;
  require(job.element_type == job_reader::ElementType::tet10,
          "Coupled thermoelasticity requires a v2 Tet10 model");
  for (const char *field : {"analysis", "contact", "thermal_contact", "thermal_expansion",
                            "load_steps", "body_acceleration_mm_per_s2", "surface_loads", "solver"})
    if (input.contains(field))
      throw std::runtime_error(std::string("Unsupported coupled thermoelastic field: ") + field);

  const auto &settings = input.at("thermoelastic");
  const double dt = real(settings.at("time_step_s")), reference = real(settings.at("reference_K"));
  const double coefficient = real(settings.at("coefficient_per_K"));
  const double conductivity = real(settings.at("conductivity_W_per_mm_K"));
  const double capacity = real(settings.at("capacity_J_per_mm3_K"));
  require(dt > 0. && reference > 0. && conductivity > 0. && capacity > 0.,
          "Coupled thermoelastic time step, absolute reference, conductivity and capacity must be "
          "positive");
  require(std::isfinite(reference / dt), "Coupled thermoelastic time scale is out of range");
  const auto &schedule = settings.at("steps");
  require(schedule.is_array() && !schedule.empty() && std::isfinite(dt * schedule.size()),
          "Coupled thermoelasticity requires a finite nonempty step history");

  const auto ids = tet10::result_node_ids(input);
  const int n = ids.size();
  const int nu = tet10::dof_count(job);
  require(n <= std::numeric_limits<int>::max() / 4, "Coupled thermoelastic system is too large");
  const auto fixed = tet10::prescribed_dofs(job);
  require(fixed.size() >= 6, "Coupled thermoelasticity requires mechanical rigid-body constraints");
  for (const auto &[dof, value] : fixed)
    require(value == 0.,
            "Coupled thermoelasticity supports only homogeneous displacement constraints");

  State base(n);
  const auto force_rows = input.value("loads", json::array());
  const auto heat_rows = settings.value("heat_loads_W", json::array());
  require(force_rows.is_array() && heat_rows.is_array(), "Coupled load tables must be arrays");
  for (const auto &entry : force_rows) {
    const auto [dof, value] = tet10::nodal_value(entry, nu, "loads");
    base.u[dof] += value;
  }
  for (const auto &entry : heat_rows) {
    const auto row = job_reader::node_reference(entry.at("node"), n, "heat_loads_W");
    base.theta[row] += real(entry.at("value"));
  }
  require(base.u.CheckFinite() == 0 && base.theta.CheckFinite() == 0,
          "Coupled load table is out of range");

  const thermoelastic::Blocks blocks(job, coefficient, conductivity, capacity, reference, dt);
  auto matrix = blocks.tangent();
  mfem::Vector rhs(n + nu), x(n + nu), diagonal(n + nu);
  rhs = 0.;
  x = 0.;
  for (const auto &[dof, value] : fixed)
    matrix.EliminateRowCol(dof, value, rhs);
  matrix.Finalize(0);
  matrix.GetDiag(diagonal);
  require(matrix.CheckFinite() == 0, "Coupled tangent is out of range");
  const auto *host_diagonal = diagonal.HostRead();
  for (int i = 0; i < diagonal.Size(); ++i)
    require(std::isfinite(host_diagonal[i]) && host_diagonal[i] > 0., "Invalid coupled tangent diagonal");

  const bool cuda = backend == "cuda";
  TangentAction action(matrix, cuda);
  const mfem::Array<int> unconstrained;
  mfem::OperatorJacobiSmoother jacobi(diagonal, unconstrained);
  mfem::GMRESSolver solver;
  solver.SetPreconditioner(jacobi);
  solver.SetOperator(action);
  solver.SetKDim(std::min(80, n + nu));
  solver.SetMaxIter(1000);
  solver.SetRelTol(1e-12);
  solver.SetAbsTol(0.);
  solver.SetPrintLevel(-1);
  solver.iterative_mode = true;
  x.UseDevice(cuda);

  const State origin(n);
  State old(n);
  double old_energy = 0.;
  int residual_count = 0;
  json frames = json::array();
  for (const auto &step : schedule) {
    State loads(base);
    loads.u *= real(step.at("mechanical_factor"));
    loads.theta *= real(step.at("heat_factor"));
    require(loads.u.CheckFinite() == 0 && loads.theta.CheckFinite() == 0,
            "Scaled coupled loads are out of range");
    const auto at_origin = blocks.residual(origin, old, loads, cuda);
    verify_backend(at_origin.u, cuda);
    verify_backend(at_origin.theta, cuda);
    const double *u_rhs = at_origin.u.HostRead(), *t_rhs = at_origin.theta.HostRead();
    auto *b = rhs.HostWrite();
    for (int i = 0; i < nu; ++i)
      b[i] = -u_rhs[i];
    for (int i = 0; i < n; ++i)
      b[nu + i] = -t_rhs[i];
    for (const auto &[dof, value] : fixed)
      b[dof] = value;
    require(rhs.CheckFinite() == 0, "Coupled right-hand side is out of range");
    solver.Mult(rhs, x);
    require(solver.GetConverged() && x.CheckFinite() == 0, "Coupled GMRES failed to converge");
    const auto *values = x.HostRead();
    State state(n);
    std::copy_n(values, nu, state.u.HostWrite());
    std::copy_n(values + nu, n, state.theta.HostWrite());
    for (const auto &[dof, value] : fixed)
      state.u[dof] = value;
    state.u.UseDevice(cuda);
    state.theta.UseDevice(cuda);
    auto residual = blocks.residual(state, old, loads, cuda);
    verify_backend(residual.u, cuda);
    verify_backend(residual.theta, cuda);
    residual_count += 2;

    json reactions = json::array();
    residual.u.HostReadWrite();
    for (const auto &[dof, value] : fixed) {
      reactions.push_back({{"node", dof / 3}, {"component", dof % 3}, {"value", residual.u[dof]}});
      residual.u[dof] = 0.;
    }
    const double force = residual.u.Normlinf(), heat = residual.theta.Normlinf();
    require(std::isfinite(force) && force < 1e-8 + 1e-10 * loads.u.Normlinf() &&
                std::isfinite(heat) && heat < 1e-11 + 1e-10 * loads.theta.Normlinf(),
            "Coupled force or heat equation failed the residual check");

    State delta(state);
    delta.u -= old.u;
    delta.theta -= old.theta;
    const auto energy = blocks.energy(state);
    const double be_loss = blocks.energy(delta).stored_J();
    const double work = thermoelastic::joule_per_N_mm * (loads.u * delta.u);
    const double heat_work = dt / reference * (loads.theta * state.theta);
    const double balance =
        energy.stored_J() - old_energy + energy.conductive_loss_J + be_loss - work - heat_work;
    require(std::isfinite(balance), "Coupled availability balance is not finite");
    old_energy = energy.stored_J();
    old = state;

    const double *u = state.u.HostRead(), *theta = state.theta.HostRead();
    json displacement = json::array(), temperature = json::array();
    for (int i = 0; i < n; ++i) {
      displacement.push_back({u[3 * i], u[3 * i + 1], u[3 * i + 2]});
      const double absolute = reference + theta[i];
      require(std::isfinite(absolute) && absolute > 0., "Invalid coupled absolute temperature");
      temperature.push_back(absolute);
    }
    frames.push_back({{"time_s", dt * (frames.size() + 1)},
                      {"displacement_mm", std::move(displacement)},
                      {"temperature_K", std::move(temperature)},
                      {"reactions", std::move(reactions)},
                      {"force_residual_N", force},
                      {"heat_residual_W", heat},
                      {"iterations", solver.GetNumIterations()},
                      {"elastic_availability_J", energy.elastic_J},
                      {"thermal_availability_J", energy.thermal_J},
                      {"conductive_loss_J", energy.conductive_loss_J},
                      {"backward_euler_loss_J", be_loss},
                      {"mechanical_work_J", work},
                      {"heat_availability_input_J", heat_work},
                      {"availability_balance_J", balance}});
  }
  return {{"schema", "mfem_thermoelastic_result_v1"},
          {"node_ids", ids},
          {"backend", backend},
          {"stage_backend",
           {{"assembly_constraints", "cpu"},
            {"history_output", "cpu"},
            {"block_residual", backend},
            {"block_tangent", backend},
            {"linear_solve", cuda ? "cpu+cuda" : "cpu"},
            {"energy", cuda ? "cpu+cuda" : "cpu"}}},
          {"tangent_actions", action.calls},
          {"residual_evaluations", residual_count},
          {"frames", std::move(frames)}};
}
} // namespace

int main(int argc, char **argv) {
  try {
    require(argc == 4, "Usage: mfem-thermoelastic cpu|cuda JOB.json RESULT.json");
    const std::string backend = argv[1];
    require(backend == "cpu" || backend == "cuda", "Expected cpu or cuda backend");
    if (backend == "cuda") {
#ifdef MFEM_USE_CUDA
      int devices = 0;
      const auto status = cudaGetDeviceCount(&devices);
      if (status != cudaSuccess || devices < 1) {
        std::cerr << "cudaGetDeviceCount: " << cudaGetErrorName(status)
                  << ", visible devices=" << devices << '\n';
        return 2;
      }
#else
      throw std::runtime_error("Built without CUDA");
#endif
    }
    mfem::Device device(backend.c_str());
    require(backend == "cpu" || mfem::Device::Allows(mfem::Backend::CUDA),
            "Native CUDA backend was not enabled");
    std::ifstream input(argv[2]);
    require(bool(input), "Cannot open coupled thermoelastic job");
    const auto result = solve(job_reader::read(input), backend);
    std::ofstream output(argv[3]);
    require(bool(output << result.dump(2) << '\n' << std::flush), "Cannot write coupled result");
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "MFEM thermoelastic: " << e.what() << '\n';
    return 1;
  }
}
