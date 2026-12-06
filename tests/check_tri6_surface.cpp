// SPDX-License-Identifier: MIT
#include "job_reader.hpp"
#include "tri6_surface.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

using tri6::Nodes;
using tri6::Vector;

static double vector_error(const Vector &value, const Vector &reference) {
  return std::hypot(value[0] - reference[0], value[1] - reference[1], value[2] - reference[2]);
}

static Vector resultant(const std::array<Vector, 6> &forces) {
  Vector total{};
  for (const auto &force : forces)
    for (int d = 0; d < 3; ++d)
      total[d] += force[d];
  return total;
}

static double reference_curved_area(int intervals) {
  // For X=(v,u,-uv/2), integrate sqrt(1+(u²+v²)/4) in v analytically.
  // Use composite Simpson quadrature on the remaining smooth one-dimensional integral.
  double sum = 0.0;
  for (int i = 0; i <= intervals; ++i) {
    const double u = double(i) / intervals, limit = 1.0 - u;
    const double base = 1.0 + u * u / 4.0;
    const double inner = 0.5 * limit * std::sqrt(base + limit * limit / 4.0) +
                         base * std::asinh(limit / (2.0 * std::sqrt(base)));
    const int weight = (i == 0 || i == intervals) ? 1 : (i % 2 == 0 ? 2 : 4);
    sum += weight * inner;
  }
  return sum / (3.0 * intervals);
}

int main(int argc, char **argv) {
  if (argc != 2)
    throw std::runtime_error("usage: check_tri6_surface curved_tet10_v2.json");
  std::ifstream input(argv[1]);
  const auto job = job_reader::read(input);
  const auto &indices = job.boundary_faces.at(0).at("nodes");
  Nodes curved;
  for (int i = 0; i < 6; ++i)
    curved[i] = job.input.at("nodes").at(indices[i].get<std::size_t>()).get<Vector>();
  auto planar = curved;
  planar[4][2] = 0.0;

  constexpr Vector traction{2, -3, 4};
  const auto planar_forces = tri6::integrate_constant_traction(planar, traction);
  double planar_error = vector_error(resultant(planar_forces), {1, -1.5, 2});
  for (int i = 0; i < 6; ++i) {
    const Vector expected = i < 3 ? Vector{} : Vector{2.0 / 6.0, -3.0 / 6.0, 4.0 / 6.0};
    planar_error = std::max(planar_error, vector_error(planar_forces[i], expected));
  }
  double orientation_error =
      vector_error(tri6::evaluate_surface(planar, 0.25, 0.5).area_vector, {0, 0, -1});
  const auto area_vector = tri6::evaluate_surface(curved, 0.25, 0.5).area_vector;
  orientation_error = std::max(orientation_error, vector_error(area_vector, {-0.125, -0.25, -1}));
  const Nodes reversed{curved[0], curved[2], curved[1], curved[5], curved[4], curved[3]};
  orientation_error = std::max(
      orientation_error,
      vector_error(tri6::evaluate_surface(reversed, 0.5, 0.25).area_vector, {0.125, 0.25, 1}));

  Vector integrated_normal{};
  const auto &rule = tri6::surface_rule();
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto &p = rule.IntPoint(q);
    const auto normal = tri6::evaluate_surface(curved, p.x, p.y).area_vector;
    for (int d = 0; d < 3; ++d)
      integrated_normal[d] += p.weight * normal[d];
  }
  orientation_error = std::max(orientation_error,
                               vector_error(integrated_normal, {-1.0 / 12.0, -1.0 / 12.0, -0.5}));

  const auto curved_forces = tri6::integrate_constant_traction(curved, traction);
  const double area = reference_curved_area(2048);
  const double reference_change = std::abs(area - reference_curved_area(1024));
  const double curved_error =
      vector_error(resultant(curved_forces), {2 * area, -3 * area, 4 * area});
  const Nodes rotated{curved[1], curved[2], curved[0], curved[4], curved[5], curved[3]};
  const auto rotated_forces = tri6::integrate_constant_traction(rotated, traction);
  constexpr int rotation[] = {1, 2, 0, 4, 5, 3};
  double rotation_error = 0.0;
  for (int i = 0; i < 6; ++i)
    rotation_error =
        std::max(rotation_error, vector_error(rotated_forces[i], curved_forces[rotation[i]]));

  const bool pass = planar_error <= 1e-14 && orientation_error <= 1e-14 &&
                    reference_change <= 1e-13 && curved_error <= 1e-10 && rotation_error <= 1e-14;
  std::cout << (pass ? "PASS" : "FAIL") << " Tri6 surface checks (Euclidean errors)\n"
            << "  planar traction: " << planar_error << " N (tol 1e-14)\n"
            << "  oriented area vectors: " << orientation_error << " mm^2 (tol 1e-14)\n"
            << "  curved traction resultant: " << curved_error << " N (tol 1e-10)\n"
            << "  reference area refinement: " << reference_change << " mm^2 (tol 1e-13)\n"
            << "  cyclic nodal force permutation: " << rotation_error << " N (tol 1e-14)\n";
  return pass ? 0 : 1;
}
