// SPDX-License-Identifier: MIT
#include "contact_penalty.hpp"

#include <iostream>

namespace {
using contact_search::Position;
using Positions = std::vector<Position>;
constexpr double penalty = 2000, tolerance = 1e-10;

void check(double error, const char *message) {
  if (!(std::abs(error) <= tolerance))
    throw std::runtime_error(message);
}

void closed_patch(const Positions &positions, const Positions &residual,
                  const Position &penetration, double area) {
  double master_reaction = 0, slave_force = 0;
  Position force{}, moment{};
  for (std::size_t i = 0; i < positions.size(); ++i) {
    const auto &p = positions[i];
    const auto &r = residual[i];
    check(r[0], "unexpected x traction");
    check(r[1], "unexpected y traction");
    for (int d = 0; d < 3; ++d) {
      force[d] -= r[d];
      const int a = (d + 1) % 3, b = (d + 2) % 3;
      moment[d] -= p[a] * r[b] - p[b] * r[a];
    }
    if (i < 4)
      master_reaction += r[2];
    else if (i < 7)
      slave_force -= r[2];
  }
  for (int d = 0; d < 3; ++d) {
    check(force[d], "action and reaction do not balance");
    check(moment[d], "contact forces produce a net moment");
    check(residual[7][d], "unrelated node received a residual");
  }
  const double sum = penetration[0] + penetration[1] + penetration[2];
  for (int a = 0; a < 3; ++a)
    check(-residual[4 + a][2] - penalty * area * (sum + penetration[a]) / 12,
          "incorrect consistent slave nodal load");
  const double expected = penalty * area * sum / 3;
  check(master_reaction - expected, "incorrect rigid master reaction");
  check(slave_force - expected, "incorrect deformable slave force");
  if (!(residual[1][2] > 0 && residual[3][2] > 0))
    throw std::runtime_error("expected force on both master facets");
  std::cout << "  slave physical force z " << slave_force << " N, master " << -master_reaction
            << " N, net force norm " << std::hypot(force[0], force[1], force[2])
            << " N, net moment norm " << std::hypot(moment[0], moment[1], moment[2]) << " N mm\n";
}

void unloaded(const job_reader::SurfaceContact &contact, const Positions &positions) {
  if (contact_search::broad_phase(contact, positions).at(0).empty())
    throw std::runtime_error("expected an overlapping search box in the unloaded pose");
  const auto residual = contact_search::assemble_linear_penalty_residual(contact, positions);
  for (const auto &r : residual)
    for (const double value : r)
      if (value != 0)
        throw std::runtime_error("unloaded pose produced contact force");
}
} // namespace

int main() try {
  using contact_search::assemble_linear_penalty_residual;
  const job_reader::SurfaceContact contact{
      {{"slave", {{0, 0, {4, 5, 6}}}}, {"rigid master", {{1, 0, {0, 1, 2}}, {2, 0, {0, 2, 3}}}}},
      {{"pair", 0, 1, penalty, 0.5}}};
  Positions positions{{0, 0, 0}, {2, 0, 0}, {2, 2, 0}, {0, 2, 0},
                      {0.5, 0.5, 0.1}, {0.5, 1.5, 0.1}, {1.5, 0.5, 0.1}, {3, 3, 3}};
  unloaded(contact, positions);
  for (int a = 0; a < 4; ++a) {
    positions[a][0] += 0.125;
    positions[a][1] += 0.125;
    positions[a][2] += 0.3;
  }
  for (int a = 4; a < 7; ++a) {
    positions[a][0] += 0.125;
    positions[a][1] += 0.125;
    positions[a][2] = 0.2;
  }
  std::cout << "  closed flat patch with a quadrature point on the master seam\n";
  closed_patch(positions, assemble_linear_penalty_residual(contact, positions), {0.1, 0.1, 0.1}, 0.5);

  const Position penetration{0.05, 0.1, 0.15};
  for (int a = 0; a < 3; ++a) {
    positions[4 + a][0] += 0.15;
    positions[4 + a][1] += 0.05;
    positions[4 + a][2] = 0.3 - penetration[a];
  }
  std::cout << "  deformed slave after lateral motion\n";
  closed_patch(positions, assemble_linear_penalty_residual(contact, positions), penetration,
               0.5 * std::sqrt(1 + 0.05 * 0.05 + 0.1 * 0.1));

  auto slid_out = positions;
  for (int a = 4; a < 7; ++a) {
    slid_out[a][0] += 1.6;
    positions[a][2] += 0.2;
  }
  unloaded(contact, slid_out);
  unloaded(contact, positions);
  std::cout << "  initial opening, sliding beyond master edge and reopening: zero nodal force\n"
            << "PASS moving Tri3 contact penalty residual and action/reaction\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
