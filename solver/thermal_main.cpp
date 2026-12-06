// SPDX-License-Identifier: MIT
#include "job_reader.hpp"
#include "joule_heating.hpp"
#include "thermal_contact.hpp"
#include "thermal_tet10.hpp"
#include "thermal_tri6.hpp"

#include <nlohmann/json.hpp>

#include <fstream>
#include <iostream>
#include <set>

namespace {
using nlohmann::json;

bool nonnegative(double value) { return std::isfinite(value) && value >= 0.; }

json solve(const json &job) {
  if (job.at("schema") != "mfem_thermal_step_v1")
    throw std::invalid_argument("Unsupported thermal job schema");
  const auto points = job.at("nodes_mm").get<std::vector<tet10::Point>>();
  const auto node_ids = job.at("node_ids").get<std::vector<int>>();
  if (points.empty() || points.size() > std::numeric_limits<int>::max() ||
      node_ids.size() != points.size() ||
      std::set<int>(node_ids.begin(), node_ids.end()).size() != points.size())
    throw std::invalid_argument("Invalid thermal result node mapping");
  const int size = static_cast<int>(points.size());

  const double k = job.at("conductivity_W_per_mm_K"), c = job.at("capacity_J_per_mm3_K");
  const double hot = job.at("prescribed_K"), ambient = job.at("ambient_K"), initial = job.at("initial_K");
  const double h = job.at("convection_W_per_mm2_K"), dt = job.at("time_step_s");
  if (!job_reader::is_region_id(job.at("increments")))
    throw std::invalid_argument("Thermal increment count must be a positive integer");
  const int steps = job.at("increments");
  const auto interfaces = job.value("thermal_contact", json::array());
  if (!interfaces.is_array())
    throw std::invalid_argument("thermal_contact must be an array of interfaces");
  const auto &convection_faces = job.at("convection_tri6");
  if (!convection_faces.is_array() || (interfaces.empty() && convection_faces.empty()))
    throw std::invalid_argument("convection_tri6: expected an array with faces for a convection-only step");
  if (!nonnegative(hot) || !nonnegative(ambient) || !nonnegative(initial) ||
      !nonnegative(h) || (!convection_faces.empty() && h == 0.) || !nonnegative(dt) ||
      !std::isfinite(dt * steps) || (dt == 0. && steps != 1))
    throw std::invalid_argument("Invalid thermal step: use one steady increment or a positive time step");

  mfem::SparseMatrix system(size), capacity(size);
  mfem::Vector load(size);
  load = 0.;
  if (!job.at("tet10").is_array() || job.at("tet10").empty())
    throw std::invalid_argument("tet10: expected a nonempty array");
  const auto &prescribed_rows = job.at("prescribed_rows");
  if (!prescribed_rows.is_array() || (prescribed_rows.empty() && interfaces.empty()))
    throw std::invalid_argument("prescribed_rows: expected an array with nodes for a convection-only step");

  // Check the same exterior face ownership and outward midside order as
  // the solid Tet10 reader, with a single thermal material.
  job_reader::Job geometry{job_reader::ElementType::tet10,
                           {{"nodes", job.at("nodes_mm")}}, {}, json::array(), {}};
  for (const auto &row : job.at("tet10"))
    geometry.elements.push_back({row, 1, job_reader::ElementType::tet10});
  for (const auto &row : convection_faces)
    geometry.boundary_faces.push_back({{"nodes", row}, {"tag", 1}});
  for (const auto &entry : interfaces)
    for (const char *face : {"first_tri6", "second_tri6"})
      geometry.boundary_faces.push_back({{"nodes", entry.at(face)}, {"tag", 2}});
  job_reader::validate_tet10(geometry);
  std::vector<thermal::ContactInterface> contact;
  std::set<std::array<std::array<std::size_t, 3>, 2>> face_pairs;
  for (const auto &entry : interfaces) {
    std::array key{job_reader::face_corners(entry.at("first_tri6").get<job_reader::Tri6>()),
                   job_reader::face_corners(entry.at("second_tri6").get<job_reader::Tri6>())};
    std::sort(key.begin(), key.end());
    if (!face_pairs.insert(key).second)
      throw std::invalid_argument("Duplicate thermal contact face pair");
    contact.push_back(thermal::read_contact_interface(entry, points, steps, dt));
  }

  std::set<std::size_t> used;
  std::vector<int> component(size);
  std::iota(component.begin(), component.end(), 0);
  const auto root = [&component](int node) {
    while (node != component[node]) {
      component[node] = component[component[node]];
      node = component[node];
    }
    return node;
  };
  for (const auto &cell : geometry.elements) {
    const auto cells = cell.nodes.get<std::array<int, 10>>();
    used.insert(cells.begin(), cells.end());
    for (int i : cells)
      component[root(i)] = root(cells.front());
    tet10::Nodes nodes;
    for (int i = 0; i < 10; ++i)
      nodes[i] = points[cells[i]];
    const auto terms = thermal::conduction_capacity(nodes, k, c);
    for (int i = 0; i < 10; ++i)
      for (int j = 0; j < 10; ++j) {
        double value = terms.conduction_W_per_K(i, j);
        if (dt > 0.) {
          const double scaled = terms.capacity_J_per_K(i, j) / dt;
          value += scaled;
          capacity.Add(cells[i], cells[j], scaled);
        }
        system.Add(cells[i], cells[j], value);
      }
  }
  if (used.size() != points.size())
    throw std::invalid_argument("Thermal job contains unused nodes");

  json electrical;
  if (job.contains("electrical"))
    electrical = electrothermal::deposit(job.at("electrical"), points, geometry.elements, root, load);

  const thermal::FaceBoundary convection{0., h, ambient};
  std::set<std::array<std::size_t, 3>> cooled;
  std::set<int> anchor_nodes;
  for (const auto &row : convection_faces) {
    if (!cooled.insert(job_reader::face_corners(row.get<job_reader::Tri6>())).second)
      throw std::invalid_argument("Duplicate convection face");
    const auto face = row.get<std::array<int, 6>>();
    anchor_nodes.insert(face.front());
    tri6::Nodes nodes;
    for (int i = 0; i < 6; ++i)
      nodes[i] = points[face[i]];
    const auto terms = thermal::boundary_terms(nodes, {}, convection);
    for (int i = 0; i < 6; ++i) {
      load[face[i]] -= terms.residual_W[i];
      for (int j = 0; j < 6; ++j)
        system.Add(face[i], face[j], terms.tangent_W_per_K(i, j));
    }
  }

  std::set<int> fixed;
  for (const auto &row : prescribed_rows)
    fixed.insert(job_reader::node_reference(row, size, "prescribed_rows"));
  anchor_nodes.insert(fixed.begin(), fixed.end());
  const auto prepare = [&](int step, mfem::SparseMatrix &matrix, mfem::Vector &forcing) {
    for (const auto &pair : contact) {
      const bool conducting = pair.add_to(step, matrix, forcing);
      if (dt == 0. && conducting)
        component[root(pair.rows[0])] = root(pair.rows[6]);
    }
    if (dt == 0.) {
      std::set<int> anchored;
      for (int i : anchor_nodes)
        anchored.insert(root(i));
      for (int i = 0; i < size; ++i)
        if (anchored.count(root(i)) == 0)
          throw std::invalid_argument("Steady thermal component has no prescribed temperature or convection");
    }
    for (int i : fixed)
      matrix.EliminateRowCol(i, hot, forcing);
    matrix.Finalize();
    if (matrix.CheckFinite() != 0 || forcing.CheckFinite() != 0)
      throw std::invalid_argument("Thermal step coefficients are out of range");
  };

  capacity.Finalize();
  if (capacity.CheckFinite() != 0)
    throw std::invalid_argument("Thermal step coefficients are out of range");

  std::optional<mfem::SparseMatrix> contact_system;
  mfem::GSSmoother smoother;
  mfem::CGSolver solver;
  solver.SetPreconditioner(smoother);
  if (contact.empty()) {
    prepare(0, system, load);
    solver.SetOperator(system);
  }
  solver.SetRelTol(1e-12);
  solver.SetAbsTol(1e-14);
  solver.SetMaxIter(1000);
  solver.SetPrintLevel(0);
  solver.iterative_mode = true;
  mfem::Vector previous(size), current(size), rhs(size), history(size);
  previous = initial;
  for (int i : fixed)
    previous[i] = hot;

  json frames = json::array();
  for (int step = 0; step < steps; ++step) {
    rhs = load;
    if (!contact.empty()) {
      contact_system.emplace(system);
      prepare(step, *contact_system, rhs);
      solver.SetOperator(*contact_system);
    }
    if (dt > 0.) {
      capacity.Mult(previous, history);
      for (int i : fixed)
        history[i] = 0.;
      rhs += history;
    }
    current = previous;
    solver.Mult(rhs, current);
    if (!solver.GetConverged() || current.CheckFinite() != 0)
      throw std::runtime_error("CPU thermal step failed to converge");
    for (int i : fixed)
      current[i] = hot;
    frames.push_back({{"time_s", dt * (step + 1)},
                      {"temperature_K", std::vector<double>(current.GetData(), current.GetData() + size)}});
    if (!contact.empty()) {
      auto &flows = frames.back()["thermal_contact"] = json::array();
      for (const auto &pair : contact)
        flows.push_back(pair.heat_flow(step, current));
    }
    previous = current;
  }
  json result{{"schema", "mfem_thermal_result_v1"}, {"backend", "cpu"}, {"node_ids", node_ids},
              {"nodes_mm", points}, {"frames", std::move(frames)}};
  if (!electrical.is_null())
    result["electrical"] = std::move(electrical);
  return result;
}
} // namespace

int main(int argc, char **argv) {
  try {
    if (argc != 3)
      throw std::invalid_argument("Usage: mfem-thermal JOB.json RESULT.json");
    std::ifstream input(argv[1]);
    if (!input)
      throw std::runtime_error("Cannot open thermal job");
    const auto result = solve(json::parse(input));
    std::ofstream output(argv[2]);
    if (!(output << result.dump(2) << '\n' << std::flush))
      throw std::runtime_error("Cannot write thermal result");
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "MFEM thermal: " << e.what() << '\n';
    return 1;
  }
}
