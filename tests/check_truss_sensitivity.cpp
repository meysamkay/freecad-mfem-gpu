// SPDX-License-Identifier: MIT
#include "truss_sensitivity.hpp"

#include <array>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace truss_sensitivity;
namespace mpc = multipoint_constraints;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

template <typename Function> void rejects(Function run, std::string_view message) {
  try {
    run();
  } catch (const std::exception &error) {
    require(std::string_view(error.what()).find(message) != std::string_view::npos,
            "wrong sensitivity error");
    return;
  }
  throw std::runtime_error("invalid truss sensitivity input was accepted");
}

double relative_error(double actual, double expected) {
  return std::abs(actual - expected) / std::abs(expected);
}
} // namespace

int main() try {
  const std::vector<line_elements::Vector> nodes{{0, 0, 0}, {30, 0, 0}, {0, 40, 0}, {30, 40, 0}};
  const std::vector<Member> members{{0, 3, 210000, 12}, {3, 1, 70000, 20}, {2, 3, 110000, 15}};
  std::vector<mpc::Equation> support;
  for (int i = 0; i < 9; ++i)
    support.push_back({i, {}});
  support.push_back({11, {}});
  const mpc::Elimination constraints(12, support);
  mfem::Vector load(12);
  load = 0.;
  load[9] = 420.;
  load[10] = -830.;

  const auto response = evaluate(nodes, members, load, constraints);
  const auto &gradient = response.area_gradient_N_per_mm;
  // Independent two-DOF equilibrium of the loaded node: 3-4-5 diagonal,
  // vertical bar of length 40 and horizontal bar of length 30.
  const double diagonal = 210000. * 12. / 50.;
  const double kxx = .6 * .6 * diagonal + 110000. * 15. / 30.;
  const double kxy = .6 * .8 * diagonal;
  const double kyy = .8 * .8 * diagonal + 70000. * 20. / 40.;
  const double determinant = kxx * kyy - kxy * kxy;
  const double ux = (kyy * load[9] - kxy * load[10]) / determinant;
  const double uy = (kxx * load[10] - kxy * load[9]) / determinant;
  const double compliance = load[9] * ux + load[10] * uy;
  require(std::abs(response.displacement_mm[9] - ux) < 1e-13 &&
              std::abs(response.displacement_mm[10] - uy) < 1e-13 &&
              std::abs(response.compliance_N_mm - compliance) < 1e-11,
          "truss displacement or compliance disagrees with independent equilibrium");

  const auto objective = [&](const std::vector<Member> &design) {
    return evaluate(nodes, design, load, constraints).compliance_N_mm;
  };
  const std::array<double, 3> direction{3., -8., 9.};
  double directional = 0., area_scaling = 0.;
  std::cout << std::setprecision(12) << "compliance " << compliance << " N mm, displacement " << ux
            << ", " << uy << " mm\n";
  for (std::size_t i = 0; i < gradient.size(); ++i) {
    require(gradient[i] < 0., "loaded member area derivative should be negative");
    directional += gradient[i] * direction[i];
    area_scaling += gradient[i] * members[i].area_mm2;
    std::cout << "member " << i + 1 << " area derivative " << gradient[i] << " N/mm\n";
  }
  require(std::abs(area_scaling + compliance) < 1e-11, "uniform area scaling identity failed");

  double previous = 1.;
  for (double h : {1e-2, 1e-3, 1e-4}) {
    double worst = 0.;
    for (std::size_t i = 0; i < gradient.size(); ++i) {
      auto plus = members, minus = members;
      const double delta = h * members[i].area_mm2;
      plus[i].area_mm2 += delta;
      minus[i].area_mm2 -= delta;
      const double fd = (objective(plus) - objective(minus)) / (2. * delta);
      worst = std::max(worst, relative_error(fd, gradient[i]));
    }
    auto plus = members, minus = members;
    for (std::size_t i = 0; i < direction.size(); ++i) {
      plus[i].area_mm2 += h * direction[i];
      minus[i].area_mm2 -= h * direction[i];
    }
    const double fd = (objective(plus) - objective(minus)) / (2. * h);
    const double direction_error = relative_error(fd, directional);
    const double max_error = std::max(worst, direction_error);
    std::cout << "step " << h << ", max coordinate relative error " << worst
              << ", directional relative error " << direction_error << '\n';
    require(max_error < .05 * previous, "central differences did not converge quadratically");
    previous = max_error;
  }
  require(previous < 2e-8, "truss compliance gradient did not pass finite differences");

  auto invalid_area = members;
  invalid_area[0].area_mm2 = 0.;
  rejects([&] { objective(invalid_area); }, "positive finite Young's modulus and area");
  auto mechanism = support;
  mechanism.pop_back(); // Unrestrained out-of-plane translation.
  rejects([&] { evaluate(nodes, members, load, mpc::Elimination(12, mechanism)); }, "singular");
  support[0].value = .1;
  rejects([&] { evaluate(nodes, members, load, mpc::Elimination(12, support)); }, "homogeneous");

  std::cout << "PASS CPU truss compliance, area sensitivities and finite-difference convergence\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
