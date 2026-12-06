// SPDX-License-Identifier: MIT
#include "contact_curved_penalty.hpp"
#include "load_steps.hpp"
#include "tet10_geometry.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>

namespace {
void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}
} // namespace

int main(int argc, char **argv) try {
  require(argc == 2, "usage: check_curved_tet10_gate_geometry fixture.json");
  std::ifstream file(argv[1]);
  auto input = job_reader::json::parse(file);
  const auto friction = input["contact"]["pairs"][0].erase("friction");
  require(friction == 1, "expected a Coulomb pair in the gate fixture");
  const auto job = job_reader::read(input);
  require(job.element_type == job_reader::ElementType::tet10 && job.region_materials.size() == 2,
          "expected two Tet10 material regions");
  const auto reference = input.at("nodes").get<std::vector<contact_search::Position>>();
  const auto schedule = load_steps::schedule(input, job_reader::json::object());
  std::vector<contact_search::Position> prescribed(reference.size());
  for (const auto &row : input.at("dirichlet"))
    prescribed[row.at("node").get<std::size_t>()][row.at("component").get<int>()] = row.at("value").get<double>();
  // Give the free slave x DOF the rigid-body motion in this geometry-only probe.
  prescribed.at(17)[0] = prescribed.at(16)[0];
  std::vector<double> factors{0};
  for (std::size_t i = 0; i < schedule.size(); ++i)
    if (i + 1 == schedule.size() || schedule[i].load_step != schedule[i + 1].load_step)
      factors.push_back(schedule[i].factor);
  require(schedule.size() == 13 && factors == std::vector<double>{0, 0.55, 1, 0.55, 0, 0.75},
          "unexpected gate schedule");
  double previous_closed_force = 0;
  std::cout << std::setprecision(10) << "factor active_points slave_z_N normal_penalty_N_mm imbalance_N\n";
  for (const auto factor : factors) {
    auto positions = reference;
    for (std::size_t i = 0; i < positions.size(); ++i)
      for (int d = 0; d < 3; ++d)
        positions[i][d] += factor * prescribed[i][d];
    for (const auto &element : job.elements) {
      tet10::Nodes points;
      for (std::size_t i = 0; i < points.size(); ++i)
        points[i] = positions[element.nodes[i].get<std::size_t>()];
      tet10::validate_geometry(points);
    }
    const auto normal = contact_search::refresh_curved_contact(*job.surface_contact, positions);
    const auto residual = contact_search::assemble_curved_penalty_residual(*job.surface_contact, positions);
    contact_search::Position net{};
    double slave_force = 0;
    for (std::size_t i = 0; i < residual.size(); ++i) {
      for (int d = 0; d < 3; ++d)
        net[d] += residual[i][d];
      if (i >= 10)
        slave_force -= residual[i][2];
    }
    double energy = 0;
    for (const auto &sample : normal.active)
      energy += 0.5 * sample.penalty * sample.effective_gap() * sample.effective_gap() * sample.area_weight;
    const auto imbalance = std::hypot(net[0], net[1], net[2]);
    require(imbalance <= 1e-10, "normal contact does not balance");
    if (factor == 0) {
      require(normal.active.empty() && slave_force == 0 && energy == 0, "expected an open interface");
    } else {
      require(!normal.active.empty() && slave_force > 0 && energy > 0, "expected a closed interface");
      if (factor == 0.55) {
        require(previous_closed_force == 0 || slave_force == previous_closed_force, "normal pose did not repeat");
        previous_closed_force = slave_force;
      }
    }
    std::cout << factor << ' ' << normal.active.size() << ' ' << slave_force << ' ' << energy << ' ' << imbalance << '\n';
  }
  std::cout << "PASS curved Tet10 gate geometry and prescribed normal-contact poses\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
