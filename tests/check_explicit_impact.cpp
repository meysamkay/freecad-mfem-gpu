// SPDX-License-Identifier: MIT
#include "explicit_contact_dynamics.hpp"
#include "explicit_step_limit.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <nlohmann/json.hpp>

namespace {
constexpr int elements = 20, bar_nodes = elements + 1, nodes = 2 * bar_nodes;
constexpr double length = 20, rho = 1e-6, E = 1000, area = 10, gap = .1, speed = 120;
constexpr double h = length / elements, spring = E * area / h, penalty = 10000;
constexpr double bar_mass = rho * area * length, momentum = bar_mass * speed, energy = .5 * bar_mass * speed * speed;
constexpr int left_tip = 3 * (bar_nodes - 1), right_tip = 3 * bar_nodes;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

void connect(mfem::SparseMatrix &K, int left, int right, double k) {
  K.Add(left, left, k);
  K.Add(right, right, k);
  K.Add(left, right, -k);
  K.Add(right, left, -k);
}

mfem::SparseMatrix stiffness(bool closed) {
  mfem::SparseMatrix K(3 * nodes);
  for (int first : {0, 3 * bar_nodes})
    for (int e = 0; e < elements; ++e)
      connect(K, first + 3 * e, first + 3 * (e + 1), spring);
  if (closed)
    connect(K, left_tip, right_tip, penalty);
  K.Finalize();
  return K;
}

struct Impact {
  double energy_error, momentum_error, penetration, transfer;
};

Impact run(double dt, const mfem::SparseMatrix &K, const mfem::Vector &mass, nlohmann::json &history) {
  using namespace contact_search;
  const InterfaceLink link{{bar_nodes, bar_nodes - 1, 0, 0}, {1, -1, 0, 0},
                           make_friction_frame({0, 1, 0}, {0, 0, 1}), gap};
  const transient::ExplicitContactDynamics solver(K, mass, {link}, penalty, dt);
  mfem::Vector initial(3 * nodes), velocity(3 * nodes);
  initial = 0.;
  velocity = 0.;
  for (int i = 0; i < bar_nodes; ++i)
    velocity[3 * i] = speed;
  auto state = solver.initialize(initial, velocity);
  bool closed = false, reopened = false;
  Impact result{};
  double left_at_end = 0., right_at_end = 0., maximum_internal = 0., maximum_contact = 0., final_gap = gap;
  double previous_force = 0., impulse = 0.;
  for (int step = 0; step <= int(.0028 / dt); ++step) {
    if (step != 0)
      solver.advance(state);
    const auto e = solver.energy(state);
    const double total = e.kinetic_N_mm + e.internal_N_mm + e.contact_N_mm;
    result.energy_error = std::max(result.energy_error, std::abs(total - energy));
    result.momentum_error = std::max({result.momentum_error, std::abs(e.momentum_N_s[0] - momentum),
                                     std::abs(e.momentum_N_s[1]), std::abs(e.momentum_N_s[2])});
    result.penetration = std::max(result.penetration, e.max_penetration_mm);
    maximum_internal = std::max(maximum_internal, e.internal_N_mm);
    maximum_contact = std::max(maximum_contact, e.contact_N_mm);
    const auto *u = state.displacement.HostRead();
    final_gap = gap + u[right_tip] - u[left_tip];
    const double overlap = std::max(0., -final_gap);
    const double contact_force = penalty * overlap;
    if (step != 0)
      impulse += .5 * dt * (previous_force + contact_force);
    previous_force = contact_force;
    require(std::abs(e.contact_N_mm - .5 * penalty * overlap * overlap) <= 1e-12,
            "Reported contact energy differs from the penalty law");
    closed = closed || e.contact_N_mm > 0.;
    reopened = reopened || (closed && e.contact_N_mm == 0.);
    history.push_back({{"time_s", step * dt}, {"kinetic_N_mm", e.kinetic_N_mm},
                       {"internal_N_mm", e.internal_N_mm}, {"contact_N_mm", e.contact_N_mm},
                       {"momentum_N_s", e.momentum_N_s}, {"gap_mm", final_gap},
                       {"left_tip_mm", u[left_tip]}, {"right_tip_mm", u[right_tip]}});
  }
  require(closed && reopened && final_gap > 0 && maximum_internal > .1 * energy && maximum_contact > 0.,
          "Deformable impact did not store internal and contact energy and then separate");
  // After separation, internal forces sum to zero in each bar. The body
  // momenta at the half and integer time levels are therefore identical.
  const auto *half = state.half_velocity.HostRead();
  for (int i = 0; i < bar_nodes; ++i) {
    left_at_end += mass[i] * half[3 * i];
    right_at_end += mass[i + bar_nodes] * half[3 * (i + bar_nodes)];
  }
  result.transfer = right_at_end;
  require(result.transfer >= .9 * momentum && std::abs(left_at_end + right_at_end - momentum) <= 1e-12 &&
          std::abs(right_at_end - impulse) <= 1e-12 && std::abs(left_at_end - (momentum - impulse)) <= 1e-12,
          "Impact failed to transfer momentum between the free bars");
  std::cout << "dt " << dt << " s, max penetration " << result.penetration << " mm, max internal energy "
            << maximum_internal << " N mm, max contact energy " << maximum_contact << " N mm\n"
            << "Initial energy " << energy << " N mm, peak energy error " << result.energy_error
            << " N mm, peak momentum error " << result.momentum_error << " N s, final momentum left " << left_at_end
            << " N s, right " << right_at_end << " N s, contact impulse " << impulse
            << " N s, final gap " << final_gap << " mm\n";
  return result;
}
} // namespace

int main(int argc, char **argv) try {
  require(argc == 2, "usage: check_explicit_impact output-history.json");
  std::cout << std::setprecision(12);
  const auto K = stiffness(false), closed = stiffness(true);
  mfem::Vector mass(nodes), diagonal(3 * nodes);
  for (int i = 0; i < nodes; ++i) {
    const int local = i % bar_nodes;
    mass[i] = rho * area * h * (local == 0 || local == elements ? .5 : 1.);
    for (int d = 0; d < 3; ++d)
      diagonal[3 * i + d] = mass[i];
  }
  const double dt = .2 * transient::LumpedStepEstimate(closed).estimate(diagonal, .9).safe_step_s;
  auto coarse_history = nlohmann::json::array(), fine_history = nlohmann::json::array();
  const auto coarse = run(dt, K, mass, coarse_history), fine = run(dt / 2, K, mass, fine_history);
  require(fine.energy_error <= .002 * energy && fine.energy_error < coarse.energy_error &&
          fine.momentum_error <= 1e-12 && coarse.momentum_error <= 1e-12 &&
          std::abs(fine.transfer - coarse.transfer) <= 1e-3 * momentum, "Impact momentum or refined energy budget failed");
  std::ofstream output(argv[1]);
  require(bool(output << fine_history.dump() << '\n' << std::flush), "Could not write the impact energy history");
  std::cout << "PASS deformable impact momentum and kinetic/internal/contact energy\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
