// SPDX-License-Identifier: MIT
#include "contact_tri6.hpp"
#include "job_reader.hpp"

#include <fstream>
#include <iostream>
#include <numeric>

namespace {
using tri6::Nodes;
using tri6::Vector;

Vector point(double u, double v) { return {v, u, -u * v / 2}; }

Vector normal(double u, double v) {
  const double scale = std::hypot(u / 2, v / 2, 1.0);
  return {-u / (2 * scale), -v / (2 * scale), -1 / scale};
}

Vector along(const Vector &origin, const Vector &direction, double distance) {
  return {origin[0] + distance * direction[0], origin[1] + distance * direction[1],
          origin[2] + distance * direction[2]};
}

Vector rotate(const Vector &p) { return {0.6 * p[0] - 0.8 * p[2], p[1], 0.8 * p[0] + 0.6 * p[2]}; }

Vector rigid_transform(const Vector &p) { return along(rotate(p), {5.25, -3.0, 2.5}, 1.0); }

double error(const Vector &a, const Vector &b) {
  return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

struct Errors {
  double uv = 0, point = 0, normal = 0, gap = 0, distance = 0;

  void compare(const contact_search::Tri6Projection &actual, double u, double v,
               const Vector &x, const Vector &n, double g, double d) {
    uv = std::max(uv, std::hypot(actual.surface.uv[0] - u, actual.surface.uv[1] - v));
    point = std::max(point, error(actual.surface.point, x));
    normal = std::max(normal, error(actual.surface.normal, n));
    gap = std::max(gap, std::abs(actual.gap_mm - g));
    distance = std::max(distance, std::abs(actual.distance_mm - d));
  }
};

Errors compare_projections(const Nodes &nodes) {
  using contact_search::closest_point_curved;
  Nodes moved;
  std::transform(nodes.begin(), nodes.end(), moved.begin(), rigid_transform);
  const Nodes reversed{nodes[0], nodes[2], nodes[1], nodes[5], nodes[4], nodes[3]};
  Errors errors;
  for (const auto [u, v, gap] :
       {std::array<double, 3>{0.25, 0.5, 0.12}, {0.37, 0.09, -0.04}, {0.002, 0.3, 0.05}}) {
    const auto x = point(u, v), n = normal(u, v);
    const auto query = along(x, n, gap);
    errors.compare(closest_point_curved(nodes, query), u, v, x, n, gap, std::abs(gap));
    errors.compare(closest_point_curved(moved, rigid_transform(query)), u, v, rigid_transform(x),
                   rotate(n), gap, std::abs(gap));
    errors.compare(closest_point_curved(reversed, query), v, u, x, {-n[0], -n[1], -n[2]}, -gap,
                   std::abs(gap));
  }

  // At u+v=1, step outward within the tangent plane and along the normal.
  constexpr double u = 0.35, v = 0.65, tangent_offset = 0.08, gap = -0.05;
  const auto x = point(u, v), n = normal(u, v);
  const Vector edge_tangent{1, -1, (v - u) / 2};
  auto outward = tri6::cross(edge_tangent, n);
  const double norm = std::hypot(outward[0], outward[1], outward[2]);
  for (auto &value : outward)
    value /= norm;
  const auto edge_query = along(along(x, outward, tangent_offset), n, gap);
  const double distance = std::hypot(tangent_offset, gap);
  errors.compare(closest_point_curved(nodes, edge_query), u, v, x, n, gap, distance);
  errors.compare(closest_point_curved(moved, rigid_transform(edge_query)), u, v, rigid_transform(x),
                 rotate(n), gap, distance);

  const Vector vertex_query{-0.1, -0.15, -0.025};
  errors.compare(closest_point_curved(nodes, vertex_query), 0, 0, point(0, 0), normal(0, 0), 0.025,
                 std::hypot(vertex_query[0], vertex_query[1], vertex_query[2]));
  return errors;
}

double reference_area() {
  // Integrate sqrt(1 + (u²+v²)/4) analytically in v, then apply Simpson in u.
  constexpr int intervals = 2048;
  double sum = 0;
  for (int i = 0; i <= intervals; ++i) {
    const double u = static_cast<double>(i) / intervals, v = 1 - u, base = 1 + u * u / 4;
    const double value = v * std::sqrt(base + v * v / 4) / 2 +
                         base * std::asinh(v / (2 * std::sqrt(base)));
    sum += (i == 0 || i == intervals ? 1 : (i % 2 == 0 ? 2 : 4)) * value;
  }
  return sum / (3 * intervals);
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2)
    throw std::runtime_error("usage: check_contact_tri6 curved_tet10_v2.json");
  std::ifstream input(argv[1]);
  const auto job = job_reader::read(input);
  const auto face = job.boundary_faces.at(0).at("nodes").get<job_reader::Tri6>();
  Nodes nodes;
  for (int a = 0; a < 6; ++a)
    nodes[a] = job.input.at("nodes").at(face[a]).get<Vector>();

  const auto errors = compare_projections(nodes);
  double area = 0, sample_error = 0, quadrature_normal_error = 0, shape_error = 0;
  Vector oriented_area{};
  for (const auto &entry : contact_search::curved_surface_quadrature(nodes)) {
    const auto &[u, v] = entry.surface.uv;
    const auto &shape = entry.surface.shape;
    sample_error = std::max(sample_error, error(entry.surface.point, point(u, v)));
    quadrature_normal_error = std::max(quadrature_normal_error,
                                       error(entry.surface.normal, normal(u, v)));
    shape_error = std::max(shape_error, std::abs(std::accumulate(shape.begin(), shape.end(), 0.0) - 1));
    area += entry.area_weight_mm2;
    oriented_area = along(oriented_area, entry.surface.normal, entry.area_weight_mm2);
  }
  const double area_error = std::abs(area - reference_area());
  const double oriented_error = error(oriented_area, {-1.0 / 12, -1.0 / 12, -0.5});
  constexpr double tol = 1e-10;
  const bool pass = std::max({errors.uv, errors.point, errors.normal, errors.gap, errors.distance,
                              sample_error, quadrature_normal_error, shape_error,
                              area_error, oriented_error}) <= tol;
  std::cout << (pass ? "PASS" : "FAIL") << " curved Tri6 projection and contact quadrature\n"
            << "  projection parameter, point [mm] and normal errors: " << errors.uv << ", "
            << errors.point << ", " << errors.normal << '\n'
            << "  signed gap and distance errors [mm]: " << errors.gap << ", " << errors.distance << '\n'
            << "  quadrature point [mm], normal and shape sum errors: " << sample_error << ", "
            << quadrature_normal_error << ", " << shape_error << '\n'
            << "  scalar and oriented area errors [mm^2]: " << area_error << ", " << oriented_error << '\n';
  return pass ? 0 : 1;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
