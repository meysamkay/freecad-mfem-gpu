// SPDX-License-Identifier: MIT
#include "tet10_follower_pressure.hpp"
#include "tet10_surface_load.hpp"

#include <fstream>
#include <iostream>

namespace {
// Rotate 90 degrees about the y axis in global coordinates.
tri6::Vector rotate(const tri6::Vector &point) { return {point[2], point[1], -point[0]}; }

double relative_error(mfem::Vector actual, const mfem::Vector &expected) {
  actual -= expected;
  return actual.Norml2() / expected.Norml2();
}
} // namespace

int main(int argc, char **argv) {
  if (argc != 2)
    throw std::runtime_error("usage: check_tet10_follower_pressure curved_tet10_v2.json");
  std::ifstream file(argv[1]);
  auto input = job_reader::read(file).input;
  constexpr int tag = 11;
  constexpr double pressure = 2.0;
  input["surface_loads"] = {{{"tag", tag}, {"pressure_MPa", pressure}}};
  // A duplicate listing must contribute once even when its Tri6 slots cycle.
  input["boundary_faces"].push_back(
      {{"type", "tri6"}, {"tag", tag}, {"nodes", {2, 1, 0, 7, 4, 5}}});
  const auto job = job_reader::read(std::move(input));
  const int size = tet10::dof_count(job);
  mfem::Vector zero(size), u(size), rotated_u(size), direction(size), dead_force(size);
  zero = dead_force = 0.0;
  constexpr tri6::Vector translation{0.2, -0.3, 0.7};
  for (int n = 0; n < size; n += 3) {
    const auto x = job.input.at("nodes").at(n / 3).get<tri6::Vector>();
    auto current = x;
    for (int d = 0; d < 3; ++d) {
      u(n + d) = 0.09 * x[d] + 0.025 * std::sin(0.7 * (n + d));
      current[d] += u(n + d);
      direction(n + d) = std::cos(1.3 * (n + d) + 0.2);
    }
    const auto rotated = rotate(current);
    for (int d = 0; d < 3; ++d)
      rotated_u(n + d) = rotated[d] + translation[d] - x[d];
  }

  using tet10::assemble_follower_pressure;
  const auto reference = assemble_follower_pressure(job, zero, tag, pressure, false);
  tet10::add_surface_forces(job, dead_force);
  const double reference_error = relative_error(reference.force, dead_force);
  const auto deformed = assemble_follower_pressure(job, u, tag, pressure, true);
  const auto rotated = assemble_follower_pressure(job, rotated_u, tag, pressure, false);
  mfem::Vector expected_rotated(size);
  for (int n = 0; n < size; n += 3) {
    const auto value = rotate({deformed.force(n), deformed.force(n + 1), deformed.force(n + 2)});
    for (int d = 0; d < 3; ++d)
      expected_rotated(n + d) = value[d];
  }
  const double rotation_error = relative_error(rotated.force, expected_rotated);

  mfem::Vector action(size), transpose_action(size);
  deformed.tangent->Mult(direction, action);
  deformed.tangent->MultTranspose(direction, transpose_action);
  const double asymmetry = relative_error(transpose_action, action);
  constexpr double h = 1e-5;
  mfem::Vector plus(u), minus(u);
  plus.Add(h, direction);
  minus.Add(-h, direction);
  auto derivative = assemble_follower_pressure(job, plus, tag, pressure, false).force;
  derivative -= assemble_follower_pressure(job, minus, tag, pressure, false).force;
  derivative /= 2 * h;
  const double derivative_error = relative_error(derivative, action);

  constexpr double force_tolerance = 1e-12, derivative_tolerance = 1e-9;
  const bool pass = reference_error <= force_tolerance && rotation_error <= force_tolerance &&
                    derivative_error <= derivative_tolerance && asymmetry > 1e-2;
  std::cout << (pass ? "PASS" : "FAIL") << " curved Tet10 follower pressure\n"
            << "  zero-displacement pressure relative L2: " << reference_error
            << " (tol " << force_tolerance << ")\n"
            << "  rotated nodal force relative L2: " << rotation_error
            << " (tol " << force_tolerance << ")\n"
            << "  tangent finite-difference relative L2 at " << h << " mm: " << derivative_error
            << " (tol " << derivative_tolerance << ")\n"
            << "  relative difference from transpose action: " << asymmetry << '\n';
  return pass ? 0 : 1;
}
