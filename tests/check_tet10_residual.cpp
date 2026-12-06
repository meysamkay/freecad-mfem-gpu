// SPDX-License-Identifier: MIT
#include "job_reader.hpp"
#include "tet10_elasticity.hpp"
#include "tri6_surface.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>

static tet10::ElementVector boundary_forces(const tet10::Nodes &nodes) {
  // Independent Hooke-law stress for the imposed affine displacement, in MPa.
  constexpr double sigma[3][3] = {{212.5 / 13, 75.0 / 13, 50.0 / 13},
                                  {75.0 / 13, 82.5 / 13, 150.0 / 13},
                                  {50.0 / 13, 150.0 / 13, 192.5 / 13}};
  constexpr int face_slots[4][6] = {
      {1, 2, 3, 7, 9, 8}, {0, 3, 2, 6, 9, 5}, {0, 1, 3, 4, 8, 6}, {0, 2, 1, 5, 7, 4}};
  tet10::ElementVector forces{};
  const auto &rule = tri6::surface_rule();
  for (const auto &slots : face_slots) {
    tri6::Nodes face;
    for (int i = 0; i < 6; ++i)
      face[i] = nodes[slots[i]];
    for (int q = 0; q < rule.GetNPoints(); ++q) {
      const auto &point = rule.IntPoint(q);
      const auto surface = tri6::evaluate_surface(face, point.x, point.y);
      // Constant stress has zero divergence, so the same weak force is the oriented σn load.
      for (int c = 0; c < 3; ++c) {
        double traction = 0.0;
        for (int d = 0; d < 3; ++d)
          traction += sigma[c][d] * surface.area_vector[d];
        for (int i = 0; i < 6; ++i)
          forces[slots[i]][c] += point.weight * surface.shape[i] * traction;
      }
    }
  }
  return forces;
}

static double max_component_error(double previous, double difference) {
  return std::isfinite(difference) ? std::max(previous, std::abs(difference))
                                   : std::numeric_limits<double>::infinity();
}

int main(int argc, char **argv) {
  if (argc != 2)
    throw std::runtime_error("usage: check_tet10_residual curved_tet10_v2.json");
  std::ifstream file(argv[1]);
  const auto job = job_reader::read(file);
  const auto &element = job.elements.at(0);
  tet10::Nodes nodes;
  tet10::ElementVector affine, rigid;
  for (int i = 0; i < 10; ++i) {
    nodes[i] = job.input.at("nodes").at(element.nodes[i].get<std::size_t>()).get<tet10::Point>();
    const auto &[x, y, z] = nodes[i];
    affine[i] = {0.1 + 0.01 * x + 0.02 * y - 0.015 * z, -0.2 - 0.005 * x - 0.003 * y + 0.035 * z,
                 0.3 + 0.025 * x - 0.005 * y + 0.008 * z};
    rigid[i] = {0.125 + 0.02 * y, -0.25 - 0.02 * x + 0.03 * z, 0.4 - 0.03 * y};
  }
  tet10::validate_geometry(nodes);
  const auto &material = job.region_materials.at(element.region.get<int>());
  const auto residual = tet10::elastic_residual(nodes, affine, material);
  const auto reference = boundary_forces(nodes);
  const auto rigid_residual = tet10::elastic_residual(nodes, rigid, material);
  tet10::Point resultant{};
  double affine_error = 0.0, rigid_error = 0.0, reference_max = 0.0;
  for (int i = 0; i < 10; ++i)
    for (int d = 0; d < 3; ++d) {
      affine_error = max_component_error(affine_error, residual[i][d] - reference[i][d]);
      rigid_error = max_component_error(rigid_error, rigid_residual[i][d]);
      reference_max = max_component_error(reference_max, reference[i][d]);
      resultant[d] += residual[i][d];
    }
  const double balance = std::hypot(resultant[0], resultant[1], resultant[2]);
  constexpr double tolerance = 1e-12;
  const bool pass = reference_max > 1.0 && affine_error <= tolerance && rigid_error <= tolerance &&
                    balance <= tolerance;
  std::cout << (pass ? "PASS" : "FAIL") << " curved Tet10 affine patch at tolerance " << tolerance
            << " N\n  nodal force component max error: " << affine_error
            << " N\n  rigid motion component max residual: " << rigid_error
            << " N\n  resultant norm: " << balance << " N\n";
  return pass ? 0 : 1;
}
