// SPDX-License-Identifier: MIT
#include "contact_friction_transport.hpp"

#include <algorithm>
#include <iostream>

namespace {
using namespace contact_search;
using Spatial = SpatialTangentialVector;
constexpr double tolerance = 1e-13, pressure = 8, coefficient = 0.5, stiffness = 512;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

double error(const Spatial &a, const Spatial &b) {
  return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

Spatial spin(const Spatial &p) { return {0.6 * p[0] - 0.8 * p[1], 0.8 * p[0] + 0.6 * p[1], p[2]}; }

Spatial rotate(const Spatial &p) {
  const auto q = spin(p);
  return {0.8 * q[0] + 0.6 * q[2], q[1], -0.6 * q[0] + 0.8 * q[2]};
}

using Rotation = Spatial (*)(const Spatial &);

FrictionFrame rotated(const FrictionFrame &frame, Rotation rotation) {
  return make_friction_frame(rotation(frame.u), rotation(frame.v));
}

void check_invariant_history(const TangentialHistory &before, const TangentialHistory &after) {
  const double a = std::hypot(before.elastic_slip_mm[0], before.elastic_slip_mm[1]);
  const double b = std::hypot(after.elastic_slip_mm[0], after.elastic_slip_mm[1]);
  require(std::abs(a - b) <= tolerance && before.accumulated_slip_mm == after.accumulated_slip_mm,
          "transport changed the slip magnitude or accumulated slip");
}

double rigid(const FrictionFrame &frame, const TangentialHistory &initial, Rotation rotation) {
  const auto source = rotated(frame, rotation);
  // Use a different local chart for the same rotated surface normal.
  const auto destination = make_friction_frame(source.v, {-source.u[0], -source.u[1], -source.u[2]});
  const auto carried = transport_tangential_history(initial, source, destination);
  check_invariant_history(initial, carried);
  double max_error = 0;
  for (const auto increment : {TangentialVector{0, 0}, {0.004, 0.001}}) {
    const auto base = update_coulomb(initial, increment, pressure, coefficient, stiffness);
    const auto moved_increment = rotation(friction_to_global(frame, increment));
    const auto moved = update_coulomb(carried, friction_to_local(destination, moved_increment),
                                      pressure, coefficient, stiffness);
    require(moved.status == base.status, "rigid rotation changed the Coulomb branch");
    const auto traction = friction_to_global(destination, moved.slave_traction_MPa);
    const auto expected = rotation(friction_to_global(frame, base.slave_traction_MPa));
    max_error = std::max(max_error, error(traction, expected));
    require(error(friction_to_global(destination, moved.plastic_increment_mm),
                  rotation(friction_to_global(frame, base.plastic_increment_mm))) <= tolerance,
            "plastic slip increment is not objective");
    require(std::abs(moved.history.accumulated_slip_mm - base.history.accumulated_slip_mm) <= tolerance,
            "rigid rotation changed accumulated sliding");
  }
  require(max_error <= tolerance, "traction is not objective under rigid rotation");
  return max_error;
}

double facet_change(const FrictionFrame &frame, const TangentialHistory &initial) {
  const auto destination = make_friction_frame({0, 1, 0}, {0, 0, 1});
  const auto next = transport_tangential_history(initial, frame, destination);
  check_invariant_history(initial, next);
  const Spatial expected{0, initial.elastic_slip_mm[1], -initial.elastic_slip_mm[0]};
  require(error(friction_to_global(destination, next.elastic_slip_mm), expected) <= tolerance,
          "facet change projected away elastic slip instead of rotating it");
  const auto moved_frame = rotated(destination, rotate);
  const auto moved = transport_tangential_history(initial, rotated(frame, rotate), moved_frame);
  check_invariant_history(initial, moved);
  const auto update = update_coulomb(moved, {}, pressure, coefficient, stiffness);
  const auto target = rotate({0, -stiffness * initial.elastic_slip_mm[1],
                              stiffness * initial.elastic_slip_mm[0]});
  const double traction_error = error(friction_to_global(moved_frame, update.slave_traction_MPa), target);
  require(traction_error <= tolerance, "facet transport does not commute with rigid rotation");
  return traction_error;
}

void check_opposed_normals(const FrictionFrame &frame, const TangentialHistory &initial) {
  const auto opposed = make_friction_frame({1, 0, 0}, {0, -1, 0});
  try {
    transport_tangential_history(initial, frame, opposed);
  } catch (const std::runtime_error &failure) {
    require(std::string(failure.what()).find("opposed facet normals") != std::string::npos,
            "opposed normals produced the wrong diagnostic");
    return;
  }
  throw std::runtime_error("opposed normals have no unique shortest transport");
}
} // namespace

int main() try {
  const auto frame = make_friction_frame({1, 0, 0}, {0, 1, 0});
  const TangentialHistory initial{{0.003, 0.004}, 0.02};
  std::cout << "in-plane spin max traction error " << rigid(frame, initial, spin) << " MPa\n";
  std::cout << "general rigid rotation max traction error " << rigid(frame, initial, rotate) << " MPa\n";
  std::cout << "rotated facet crossing traction error " << facet_change(frame, initial) << " MPa\n";
  check_opposed_normals(frame, initial);
  std::cout << "PASS objective tangential history and facet transport\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
