// SPDX-License-Identifier: MIT
#include "contact_curved_penalty.hpp"

#include <iostream>

namespace {
using contact_search::Position;
using Positions = std::vector<Position>;
constexpr double tolerance = 1e-9;

const job_reader::SurfaceContact contact{
    {{"slave", {{0, 0, {9, 10, 11, 12, 13, 14}}}},
     {"master", {{1, 0, {0, 1, 2, 4, 5, 6}}, {2, 0, {1, 0, 3, 4, 7, 8}}}}},
    {{"interface", 0, 1, 2000, 0.3}}};

Positions geometry(double x, double master_bend, double slave_bend, double offset) {
  // Two master faces share the edge x=1. Both surfaces are curved in y.
  Positions p{{1, 0, 0}, {1, 2, 0}, {0, 1, 0}, {2, 1, 0}, {1, 1, 0},
              {0.5, 1.5, 0}, {0.5, 0.5, 0}, {1.5, 0.5, 0}, {1.5, 1.5, 0},
              {x, 0.9, 0}, {x, 1.1, 0}, {x + 0.2, 1, 0},
              {x, 1, 0}, {x + 0.1, 1.05, 0}, {x + 0.1, 0.95, 0}};
  for (std::size_t i = 0; i < p.size(); ++i) {
    const double y = p[i][1];
    p[i][2] = i < 9 ? master_bend * y * y : slave_bend * y * y + offset;
  }
  return p;
}

double norm(const Position &p) { return std::hypot(p[0], p[1], p[2]); }

Position rotate(const Position &p) {
  const double x = 0.6 * p[0] - 0.8 * p[2], z = 0.8 * p[0] + 0.6 * p[2];
  return {x, 0.8 * p[1] - 0.6 * z, 0.6 * p[1] + 0.8 * z};
}

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

Position check_pose(const char *label, const Positions &positions, bool left_loaded, bool right_loaded) {
  using contact_search::assemble_curved_penalty_residual;
  const auto residual = assemble_curved_penalty_residual(contact, positions);
  auto moved = positions;
  for (auto &p : moved) {
    p = rotate(p);
    p[0] += 3.25;
    p[1] -= 2.5;
    p[2] += 1.75;
  }
  const auto transformed = assemble_curved_penalty_residual(contact, moved);
  Position net{}, moment{}, slave_force{};
  double motion_error = 0;
  for (std::size_t i = 0; i < residual.size(); ++i) {
    const auto expected = rotate(residual[i]);
    const auto lever = tri6::cross(positions[i], residual[i]);
    Position difference{};
    for (int d = 0; d < 3; ++d) {
      difference[d] = expected[d] - transformed[i][d];
      net[d] += residual[i][d];
      moment[d] += lever[d];
      if (i >= 9)
        slave_force[d] -= residual[i][d];
    }
    motion_error = std::max(motion_error, norm(difference));
  }
  require(motion_error <= tolerance, "nodal residual did not rotate with the assembly");
  require(norm(net) <= tolerance && norm(moment) <= tolerance, "force or moment does not balance");
  const double left = norm(residual[2]) + norm(residual[5]) + norm(residual[6]);
  const double right = norm(residual[3]) + norm(residual[7]) + norm(residual[8]);
  require((left_loaded ? left > 0.01 : left == 0) && (right_loaded ? right > 0.01 : right == 0),
          "master load did not transfer across the shared edge");
  require(slave_force[2] > 0.5, "expected a positive compressive force on the slave");
  std::cout << label << " slave force norm " << norm(slave_force) << " N, exclusive master nodal norms "
            << left << ' ' << right << " N, net force " << norm(net) << " N, net moment "
            << norm(moment) << " N mm, rigid-motion error " << motion_error << " N\n";
  return slave_force;
}
} // namespace

int main() try {
  const auto left = check_pose("left facet", geometry(0.45, 0.10, 0.06, -0.025), true, false);
  const auto seam = check_pose("straddling seam", geometry(0.90, 0.10, 0.06, -0.025), true, true);
  const auto right = check_pose("right facet", geometry(1.32, 0.10, 0.06, -0.025), false, true);
  for (const auto &pose : {seam, right}) {
    Position difference{};
    for (int d = 0; d < 3; ++d)
      difference[d] = pose[d] - left[d];
    require(norm(difference) <= tolerance, "force changed when sliding along the same curved profile");
  }
  const auto deformed = check_pose("both surfaces deformed", geometry(1.32, 0.14, 0.11, -0.025), false, true);
  require(std::abs(norm(deformed) - norm(right)) > 0.1, "expected a changed force after deformation");

  const auto opened = geometry(1.32, 0.14, 0.11, 0.12);
  require(!contact_search::broad_phase(contact, opened).at(0).empty(), "open pose left the search region");
  for (const auto &r : contact_search::assemble_curved_penalty_residual(contact, opened))
    require(norm(r) == 0, "opened surfaces retained contact force");
  std::cout << "reopening: zero nodal force\nPASS curved penalty residual sliding and rigid-motion invariance\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
