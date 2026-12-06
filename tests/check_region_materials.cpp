// SPDX-License-Identifier: MIT
#include "job_reader.hpp"
#include "tri6_surface.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

using job_reader::json;
using linear_isotropic::SymmetricTensor;
using tri6::Vector;

static job_reader::Job read_job(const json &input) {
  std::istringstream stream(input.dump());
  return job_reader::read(stream);
}

static void expect_rejection(const json &input, const std::string &message) {
  try {
    read_job(input);
  } catch (const std::runtime_error &error) {
    if (std::string(error.what()).find(message) != std::string::npos)
      return;
    throw;
  }
  throw std::runtime_error("expected rejection: " + message);
}

static Vector integrate_reaction(const tri6::Nodes &face, const SymmetricTensor &stress) {
  const auto &[xx, yy, zz, xy, xz, yz] = stress;
  Vector reaction{};
  const auto &rule = tri6::surface_rule();
  for (int i = 0; i < rule.GetNPoints(); ++i) {
    const auto &point = rule.IntPoint(i);
    const auto area = tri6::evaluate_surface(face, point.x, point.y).area_vector;
    const auto &[x, y, z] = area;
    reaction[0] += point.weight * (xx * x + xy * y + xz * z);
    reaction[1] += point.weight * (xy * x + yy * y + yz * z);
    reaction[2] += point.weight * (xz * x + yz * y + zz * z);
  }
  return reaction;
}

int main(int argc, char **argv) {
  if (argc != 2)
    throw std::runtime_error("usage: check_region_materials curved_tet10_v2.json");
  std::ifstream file(argv[1]);
  auto input = job_reader::read(file).input;
  const auto homogeneous = input.at("material");
  input.erase("material");
  input.erase("boundary_faces");
  input["nodes"][7][2] = 0;
  for (const Vector &point :
       {Vector{0, 0, -1}, Vector{0, 0, -0.5}, Vector{0, 0.5, -0.5}, Vector{0.5, 0, -0.5}})
    input["nodes"].push_back(point);
  input["elements"].push_back(
      {{"type", "tet10"}, {"nodes", {0, 2, 1, 10, 5, 4, 11, 7, 12, 13}}, {"region", 11}});
  input["region_materials"] = {{{"region", 11}, {"young_modulus", 1440}, {"poisson_ratio", 0.2}},
                               {{"region", 7}, {"young_modulus", 1000}, {"poisson_ratio", 0.25}}};
  const auto job = read_job(input);

  // u=(0.01*x+0.02*y,0,0). Both materials have lambda=400 MPa, so the shared z=0 face balances.
  constexpr SymmetricTensor strain{0.01, 0, 0, 0.01, 0, 0};
  constexpr SymmetricTensor expected_stress[] = {{12, 4, 4, 8, 0, 0}, {16, 4, 4, 12, 0, 0}};
  constexpr Vector expected_reactions[2][4] = {{{10, 6, 2}, {-6, -4, 0}, {-4, -2, 0}, {0, 0, -2}},
                                               {{14, 8, -2}, {-6, -2, 0}, {-8, -6, 0}, {0, 0, 2}}};
  constexpr int face_slots[4][6] = {
      {1, 2, 3, 7, 9, 8}, {0, 3, 2, 6, 9, 5}, {0, 1, 3, 4, 8, 6}, {0, 2, 1, 5, 7, 4}};

  double stress_error = 0.0;
  double reaction_error = 0.0;
  Vector interface_reaction{};
  for (std::size_t e = 0; e < job.elements.size(); ++e) {
    const auto &element = job.elements[e];
    const auto stress = job.region_materials.at(element.region.get<int>()).stress(strain);
    for (int d = 0; d < 6; ++d)
      stress_error = std::max(stress_error, std::abs(stress[d] - expected_stress[e][d]));
    for (int f = 0; f < 4; ++f) {
      tri6::Nodes face;
      for (int j = 0; j < 6; ++j)
        face[j] = job.input.at("nodes")
                      .at(element.nodes[face_slots[f][j]].get<std::size_t>())
                      .get<Vector>();
      const auto reaction = integrate_reaction(face, stress);
      for (int d = 0; d < 3; ++d) {
        reaction_error =
            std::max(reaction_error, std::abs(reaction[d] - expected_reactions[e][f][d]));
        if (f == 3)
          interface_reaction[d] += reaction[d];
      }
    }
  }
  const double interface_error =
      std::hypot(interface_reaction[0], interface_reaction[1], interface_reaction[2]);

  auto invalid = input;
  invalid["region_materials"].erase(0);
  expect_rejection(invalid, "elements[1]: no material for region 11");
  invalid = input;
  invalid["region_materials"].push_back(input["region_materials"][0]);
  expect_rejection(invalid, "duplicate material for region 11");
  invalid = input;
  invalid["region_materials"][0]["poisson_ratio"] = 0.5;
  expect_rejection(invalid, "region_materials[0]: require finite E");
  invalid = input;
  invalid["material"] = homogeneous;
  expect_rejection(invalid, "requires exactly one of material or region_materials");
  invalid.erase("region_materials");
  const auto uniform = read_job(invalid);
  if (uniform.region_materials.at(7).stress(strain) !=
      uniform.region_materials.at(11).stress(strain))
    throw std::runtime_error("homogeneous material must apply to both regions");

  constexpr double tolerance = 1e-12;
  const bool pass =
      stress_error <= tolerance && reaction_error <= tolerance && interface_error <= tolerance;
  std::cout << (pass ? "PASS" : "FAIL") << " two-region affine check at tolerance " << tolerance
            << "\n  stress component max error: " << stress_error
            << " MPa\n  face reaction component max error: " << reaction_error
            << " N\n  interface reaction norm: " << interface_error << " N\n";
  return pass ? 0 : 1;
}
