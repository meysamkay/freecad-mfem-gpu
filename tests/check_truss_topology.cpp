// SPDX-License-Identifier: MIT
#include "truss_topology.hpp"

#include <array>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using truss_sensitivity::Member;
namespace mpc = multipoint_constraints;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

constexpr double fraction = 2. / 3.;

void check_history(const truss_topology::Result &result, double target) {
  require(result.history.size() > 1, "optimization accepted no steps");
  for (std::size_t i = 0; i < result.history.size(); ++i) {
    const auto &step = result.history[i];
    require(std::abs(step.volume_fraction - target) < 1e-12,
            "accepted design violates volume constraint");
    if (i != 0)
      require(step.compliance_N_mm < result.history[i - 1].compliance_N_mm,
              "accepted compliance did not decrease");
  }
  for (double density : result.density)
    require(density >= 0. && density <= 1., "final density violates box constraint");
}

double independent_compliance(const std::array<double, 3> &area) {
  // Three-member planar ground structure from W36D3. Assemble the loaded
  // node's two equilibrium equations independently of the truss solver.
  const double diagonal = 210000. * area[0] / 50.;
  const double xx = .36 * diagonal + 110000. * area[2] / 30.;
  const double xy = .48 * diagonal;
  const double yy = .64 * diagonal + 70000. * area[1] / 40.;
  const double det = xx * yy - xy * xy;
  constexpr double fx = 420., fy = -830.;
  return (yy * fx * fx - 2. * xy * fx * fy + xx * fy * fy) / det;
}
} // namespace

int main() try {
  const std::vector<line_elements::Vector> nodes{{0, 0, 0}, {30, 0, 0}, {0, 40, 0}, {30, 40, 0}};
  const std::vector<Member> members{{0, 3, 210000, 12}, {3, 1, 70000, 15}, {2, 3, 110000, 20}};
  std::vector<mpc::Equation> support;
  for (int i = 0; i < 9; ++i)
    support.push_back({i, {}});
  support.push_back({11, {}});
  const mpc::Elimination constraints(12, support);
  mfem::Vector load(12);
  load = 0.;
  load[9] = 420.;
  load[10] = -830.;

  const auto first = truss_topology::optimize(nodes, members, load, constraints, fraction);
  const auto repeat = truss_topology::optimize(nodes, members, load, constraints, fraction);
  check_history(first, fraction);
  require(first.density == repeat.density && first.history.size() == repeat.history.size(),
          "optimization did not reproduce the topology");
  std::cout << std::setprecision(12) << "accepted_iteration,compliance_N_mm,volume_fraction\n";
  for (std::size_t i = 0; i < first.history.size(); ++i) {
    const auto step = first.history[i];
    require(step.compliance_N_mm == repeat.history[i].compliance_N_mm &&
                step.volume_fraction == repeat.history[i].volume_fraction,
            "optimization did not reproduce its history");
    std::cout << i << ',' << step.compliance_N_mm << ',' << step.volume_fraction << '\n';
  }

  require(first.density[0] < 1e-8 && first.density[1] > 1. - 1e-8 && first.density[2] > 1. - 1e-8,
          "benchmark did not converge to the two-member topology");
  const double reduced_compliance = first.history.back().compliance_N_mm;
  require(reduced_compliance < .5 * first.history.front().compliance_N_mm,
          "compliance did not improve by at least 50 percent");
  const double material_volume = 600. * (first.density[0] + first.density[1] + first.density[2]);
  require(std::abs(material_volume - 1200.) < 1e-8, "physical material budget is wrong");

  // Resolve with the void member entirely removed and compare with all
  // three feasible two-member binary topologies, including stability.
  const auto removed =
      truss_sensitivity::evaluate(nodes, {members[1], members[2]}, load, constraints);
  const double reference = independent_compliance({0, 15, 20});
  require(std::abs(removed.compliance_N_mm - reference) < 1e-11 &&
              reference < independent_compliance({12, 0, 20}) &&
              reference < independent_compliance({12, 15, 0}),
          "optimized topology disagrees with independent binary reference");
  require(std::abs(reduced_compliance - reference) < 1e-4 * reference,
          "stiffness floor masks the physically removed topology");
  std::cout << "final density " << first.density[0] << ' ' << first.density[1] << ' '
            << first.density[2] << ", material volume " << material_volume
            << " mm^3, removed-member compliance " << removed.compliance_N_mm << " N mm\n";

  auto unequal_members = members;
  unequal_members[0].area_mm2 = 9.;
  const double weighted_target = 1200. / 1650.;
  const auto weighted =
      truss_topology::optimize(nodes, unequal_members, load, constraints, weighted_target);
  check_history(weighted, weighted_target);
  const double weighted_volume =
      450. * weighted.density[0] + 600. * (weighted.density[1] + weighted.density[2]);
  require(std::abs(weighted_volume - 1200.) < 1e-8, "unequal member material budget is wrong");
  std::cout << "unequal members, material volume " << weighted_volume << " mm^3, compliance "
            << weighted.history.front().compliance_N_mm << " to "
            << weighted.history.back().compliance_N_mm << " N mm\n";

  try {
    truss_topology::optimize(nodes, members, load, constraints, 1.1);
    throw std::runtime_error("out-of-range budget was accepted");
  } catch (const std::invalid_argument &error) {
    require(std::string_view(error.what()).find("volume fraction") != std::string_view::npos,
            "wrong topology budget error");
  }

  std::cout << "PASS CPU truss topology, compliance reduction and volume constraint\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
