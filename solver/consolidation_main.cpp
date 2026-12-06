// SPDX-License-Identifier: MIT
#include "tet10_results.hpp"

#include <fstream>
#include <iostream>

namespace {
using job_reader::json;

void require(bool valid, const char *message) {
  if (!valid)
    throw std::runtime_error(message);
}

double real(const json &v) {
  require(v.is_number() && std::isfinite(v.get<double>()), "Expected finite consolidation data");
  return v.get<double>();
}

void verify_backend(const mfem::Vector &output, bool cuda) {
#ifdef MFEM_USE_CUDA
  if (cuda) {
    cudaPointerAttributes attributes{};
    require(cudaDeviceSynchronize() == cudaSuccess && output.GetMemory().DeviceIsValid() &&
                cudaPointerGetAttributes(&attributes, output.Read()) == cudaSuccess &&
                attributes.type == cudaMemoryTypeDevice,
            "Consolidation action failed CUDA execution or residency");
  }
#else
  (void)output;
  (void)cuda;
#endif
}

struct Blocks {
  // Multiply the fluid balance by -dt to retain symmetry with the
  // compressive-positive pressure coupling in the mechanical equation.
  mfem::SparseMatrix tangent, history;

  Blocks(const job_reader::Job &job, const std::vector<int> &p_row, int np, double alpha,
         double storage, double mobility, double dt)
      : tangent(tet10::dof_count(job) + np), history(np, tangent.Height()) {
    const auto stiffness = tet10::assemble_tangent(job);
    const int nu = stiffness.Height();
    const auto *offset = stiffness.HostReadI(), *column = stiffness.HostReadJ();
    const auto *entry = stiffness.HostReadData();
    for (int i = 0; i < nu; ++i)
      for (int j = offset[i]; j < offset[i + 1]; ++j)
        tangent.Add(i, column[j], entry[j]);

    const auto &rule = tet10::volume_rule();
    for (const auto &cell : job.elements) {
      require(job.region_materials.at(cell.region.get<int>()).isotropic() != nullptr,
              "Consolidation requires linear isotropic elasticity");
      const auto geometry = tet10::element_coordinates(job, cell);
      const auto rows = cell.nodes.get<std::array<int, 10>>();
      for (int q = 0; q < rule.GetNPoints(); ++q) {
        const auto &point = rule.IntPoint(q);
        const auto jacobian = tet10::evaluate_jacobian(geometry, {point.x, point.y, point.z});
        const double det = tet10::determinant(jacobian);
        const auto [grad_u, weight] = tet10::detail::elastic_point(geometry, point);
        constexpr std::array<tet10::Point, 4> grad_ref{
            {{-1., -1., -1.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};
        const auto grad_p = tet10::detail::physical_gradients(grad_ref, jacobian, det);
        const double shape[] = {1. - point.x - point.y - point.z, point.x, point.y, point.z};
        for (int a = 0; a < 4; ++a) {
          const int pa = p_row[rows[a]];
          for (int b = 0; b < 10; ++b)
            for (int d = 0; d < 3; ++d) {
              const int u = 3 * rows[b] + d;
              const double coupling = -alpha * weight * shape[a] * grad_u[b][d];
              history.Add(pa, u, coupling);
              tangent.Add(nu + pa, u, coupling);
              tangent.Add(u, nu + pa, coupling);
            }
          for (int b = 0; b < 4; ++b) {
            const int pb = p_row[rows[b]];
            const double mass = -storage * weight * (shape[a] * shape[b]);
            const double flow =
                -dt * mobility * weight *
                std::inner_product(grad_p[a].begin(), grad_p[a].end(), grad_p[b].begin(), 0.);
            history.Add(pa, nu + pb, mass);
            tangent.Add(nu + pa, nu + pb, mass + flow);
          }
        }
      }
    }
    tangent.Finalize(0);
    history.Finalize();
    require(tangent.CheckFinite() == 0 && history.CheckFinite() == 0,
            "Consolidation blocks are out of range");
  }
};

struct LinearSolve {
  mfem::Array<int> essential;
  mfem::SparseMatrix matrix;
  mfem::Vector shift;
  std::optional<mfem::OperatorJacobiSmoother> preconditioner;
  mfem::MINRESSolver solver;

  LinearSolve(const mfem::SparseMatrix &original, const std::map<int, double> &fixed)
      : matrix(original), shift(original.Height()) {
    shift = 0.;
    for (const auto &[dof, value] : fixed)
      matrix.EliminateRowCol(dof, value, shift);
    mfem::Vector diagonal(matrix.Height());
    matrix.GetDiag(diagonal);
    auto *data = diagonal.HostReadWrite();
    for (int i = 0; i < diagonal.Size(); ++i) {
      data[i] = std::abs(data[i]);
      require(std::isfinite(data[i]) && data[i] > 0., "Invalid consolidation diagonal");
    }
    preconditioner.emplace(diagonal, essential);
    solver.SetPreconditioner(*preconditioner);
    solver.SetOperator(matrix);
    solver.SetMaxIter(2000);
    // Small fluid-row residuals can still produce appreciable pressure errors
    // when the storage and permeability terms are weak.
    solver.SetRelTol(1e-14);
    solver.SetAbsTol(1e-17);
    solver.SetPrintLevel(-1);
    solver.iterative_mode = true;
  }

  void solve(const mfem::Vector &unconstrained, const std::map<int, double> &fixed,
             mfem::Vector &state, bool cuda) {
    mfem::Vector rhs(unconstrained), action(state.Size());
    rhs += shift;
    auto *values = rhs.HostReadWrite();
    for (const auto &[dof, value] : fixed)
      values[dof] = value;
    state.UseDevice(cuda);
    matrix.Mult(state, action);
    verify_backend(action, cuda);
    solver.Mult(rhs, state);
    require(solver.GetConverged() && state.CheckFinite() == 0,
            "Consolidation MINRES failed to converge");
    state.HostReadWrite();
    for (const auto &[dof, value] : fixed)
      state[dof] = value;
  }
};

json solve(const job_reader::Job &job, bool cuda) {
  require(job.element_type == job_reader::ElementType::tet10,
          "Consolidation requires a v2 Tet10 model");
  const auto &input = job.input;
  for (const char *field : {"analysis", "contact", "load_steps", "solver",
                            "body_acceleration_mm_per_s2", "surface_loads", "thermal_expansion"})
    if (input.contains(field))
      throw std::invalid_argument(std::string("Unsupported consolidation field: ") + field);

  const auto &properties = input.at("consolidation");
  const double alpha = real(properties.at("biot_coefficient"));
  const double storage = real(properties.at("storage_per_MPa"));
  const double mobility = real(properties.at("mobility_mm2_per_MPa_s"));
  const double dt = real(properties.at("time_step_s"));
  const double initial = real(properties.at("initial_pressure_MPa"));
  const auto &steps = properties.at("increments");
  require(job_reader::is_region_id(steps), "Consolidation increments must be a positive integer");
  const int count = steps.get<int>();
  require(alpha > 0. && alpha <= 1. && storage >= 0. && mobility > 0. && dt > 0. &&
              std::isfinite(count * dt) && std::isfinite(dt * mobility),
          "Invalid Biot coefficient, storage, mobility or time step");

  const int nu = tet10::dof_count(job);
  const auto ids = tet10::result_node_ids(input);
  std::set<int> corners;
  for (const auto &cell : job.elements)
    for (int a = 0; a < 4; ++a)
      corners.insert(cell.nodes[a].get<int>());
  require(corners.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max() - nu),
          "Consolidation system is too large");
  const int np = corners.size(), size = nu + np;
  std::vector<int> p_row(nu / 3, -1);
  auto pressure_ids = json::array();
  int index = 0;
  for (int row : corners) {
    p_row[row] = index++;
    pressure_ids.push_back(ids[row]);
  }

  const auto fixed_u = tet10::prescribed_dofs(job);
  require(fixed_u.size() >= 6, "Consolidation requires mechanical rigid-body constraints");
  for (const auto &[dof, value] : fixed_u)
    require(value == 0., "Consolidation supports homogeneous displacement constraints");
  auto fixed = fixed_u, fixed_initial = fixed_u;
  for (int i = nu; i < size; ++i)
    fixed_initial.emplace(i, initial);
  const auto &drained = properties.at("drained_rows");
  require(drained.is_array() && !drained.empty(), "Consolidation requires drained pressure rows");
  for (const auto &entry : drained) {
    const auto row = job_reader::node_reference(entry, p_row.size(), "drained_rows");
    require(p_row[row] >= 0 && fixed.emplace(nu + p_row[row], 0.).second,
            "Drain rows must be distinct P1 corner rows");
  }

  mfem::Vector loads(size), rhs(size), state(size), residual(size), old_content(np), content(np);
  loads = 0.;
  state = 0.;
  const auto forces = input.value("loads", json::array());
  require(forces.is_array(), "Consolidation loads must be an array");
  for (const auto &entry : forces) {
    const auto [dof, value] = tet10::nodal_value(entry, nu, "loads");
    loads[dof] += value;
  }
  require(loads.CheckFinite() == 0, "Consolidation loads are out of range");
  const Blocks blocks(job, p_row, np, alpha, storage, mobility, dt);
  LinearSolve initialization(blocks.tangent, fixed_initial), advance(blocks.tangent, fixed);
  initialization.solve(loads, fixed_initial, state, cuda);
  blocks.history.Mult(state, old_content);
  verify_backend(old_content, cuda);
  const double initial_content = -old_content.Sum();

  json frames = json::array();
  double cumulative = 0.;
  for (std::int64_t step = 0; step <= count; ++step) {
    rhs = loads;
    if (step > 0) {
      std::copy_n(old_content.HostRead(), np, rhs.HostReadWrite() + nu);
      advance.solve(rhs, fixed, state, cuda);
    }
    blocks.tangent.Mult(state, residual);
    verify_backend(residual, cuda);
    residual -= rhs;
    const auto *r = residual.HostRead();
    double force_error = 0., fluid_error = 0., drainage = 0.;
    for (int i = 0; i < nu; ++i)
      if (fixed_u.count(i) == 0)
        force_error = std::max(force_error, std::abs(r[i]));
    if (step > 0)
      for (int i = nu; i < size; ++i) {
        if (fixed.count(i))
          drainage += r[i];
        else
          fluid_error = std::max(fluid_error, std::abs(r[i]));
      }
    require(residual.CheckFinite() == 0 && force_error <= 1e-9 + 1e-10 * loads.Normlinf() &&
                fluid_error <= 1e-10,
            "Consolidation free force or fluid balance failed");
    blocks.history.Mult(state, content);
    verify_backend(content, cuda);
    cumulative += drainage;
    const double total_content = -content.Sum();
    const double balance = total_content - initial_content + cumulative;
    require(std::isfinite(balance) && std::abs(balance) <= 1e-10 * (1. + std::abs(cumulative)),
            "Consolidation cumulative fluid balance failed");
    old_content = content;

    const auto *values = state.HostRead();
    json displacement = json::array();
    for (int i = 0; i < nu; i += 3)
      displacement.push_back({values[i], values[i + 1], values[i + 2]});
    frames.push_back({{"time_s", step * dt},
                      {"displacement_mm", std::move(displacement)},
                      {"pressure_MPa", std::vector<double>(values + nu, values + size)},
                      {"drained_increment_mm3", drainage},
                      {"drained_total_mm3", cumulative},
                      {"fluid_balance_mm3", balance},
                      {"force_residual_N", force_error},
                      {"fluid_residual_mm3", fluid_error},
                      {"iterations", step ? advance.solver.GetNumIterations()
                                          : initialization.solver.GetNumIterations()}});
  }
  const char *backend = cuda ? "cuda" : "cpu";
  return {{"schema", "mfem_consolidation_result_v1"},
          {"backend", backend},
          {"node_ids", ids},
          {"pressure_node_ids", pressure_ids},
          {"stage_backend",
           {{"assembly_and_constraints", "cpu"},
            {"state_and_output", "cpu"},
            {"block_action", backend},
            {"history_action", backend},
            {"linear_solve", cuda ? "cpu+cuda" : "cpu"}}},
          {"frames", std::move(frames)}};
}
} // namespace

int main(int argc, char **argv) {
  try {
    if (argc == 2 && std::string_view(argv[1]) == "--capabilities") {
      json stages = json::object();
#ifdef MFEM_USE_CUDA
      stages = {{"block_action", "cuda"}, {"history_action", "cuda"}, {"linear_solve", "cpu+cuda"}};
#endif
      std::cout << json{{"cuda_build_stages", std::move(stages)},
                        {"host_stages", {"assembly_and_constraints", "state_and_output"}}}
                       .dump(2)
                << '\n';
      return 0;
    }
    require(argc == 4, "Usage: mfem-consolidation cpu|cuda JOB.json RESULT.json");
    const std::string backend = argv[1];
    require(backend == "cpu" || backend == "cuda", "Expected cpu or cuda consolidation backend");
    const bool cuda = backend == "cuda";
    if (cuda) {
#ifdef MFEM_USE_CUDA
      int count = 0;
      const auto status = cudaGetDeviceCount(&count);
      if (status != cudaSuccess || count < 1) {
        std::cerr << "cudaGetDeviceCount: " << cudaGetErrorName(status)
                  << ", visible devices=" << count << '\n';
        return 2;
      }
#else
      throw std::runtime_error("Consolidation built without CUDA");
#endif
    }
    mfem::Device device(backend.c_str());
    require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA),
            "Native CUDA backend was not enabled");
    std::ifstream input(argv[2]);
    require(bool(input), "Cannot open consolidation job");
    const auto result = solve(job_reader::read(input), cuda);
    std::ofstream output(argv[3]);
    require(bool(output << result.dump(2) << '\n'
                        << std::flush),
            "Cannot write consolidation result");
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "MFEM consolidation: " << e.what() << '\n';
    return 1;
  }
}
