// SPDX-License-Identifier: MIT
#include "multipoint_constraints.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>

namespace {
using namespace multipoint_constraints;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

void add_element(mfem::DenseMatrix &global, const mfem::DenseMatrix &local, int first, int second) {
  const int indices[] = {first, second};
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j)
      global(indices[i / 6] + i % 6, indices[j / 6] + j % 6) += local(i, j);
}

void coupled_system() {
  constexpr int A = 0, B = 6, C = 12, D = 18;
  constexpr int y = 1, rz = 5, dofs = 24;
  constexpr double L = 40, arm = 15, E = 2000, G = 800, Iy = 20, Iz = 40;
  constexpr double k = 450, kr = 1800, ratio = .3, gap = .008, F = 25, M = 60;
  mfem::DenseMatrix stiffness(dofs);
  stiffness = 0.;
  add_element(stiffness, line_elements::beam_stiffness({0, 0, 0}, {L, 0, 0}, {0, 1, 0},
                                                       E, G, {30, Iy, Iz, 28}), A, B);
  add_element(stiffness, line_elements::connector_stiffness({0, 2, 0}, k, 0), C, D);
  add_element(stiffness, line_elements::connector_stiffness({0, 0, 1}, 0, kr), C, D);
  mfem::Vector load(dofs);
  load = 0.;
  load[C + y] = F;
  load[B + rz] = M;

  // Place the dependent-to-dependent MPC before its source rigid link.
  std::vector<Equation> equations{{D + y, {{C + y, ratio}}, gap}};
  const auto link = rigid_link(B, C, {arm, 0, 0});
  equations.insert(equations.end(), link.begin(), link.end());
  for (int i = 0; i < 6; ++i) {
    equations.push_back({A + i, {}});
    if (i != y && i != rz)
      equations.push_back({B + i, {}});
    if (i != y)
      equations.push_back({D + i, {}});
  }

  const Elimination elimination(dofs, equations);
  require(elimination.free_dofs() == std::vector<int>{B + y, B + rz}, "wrong independent DOFs");
  const auto reduced_system = elimination.reduce(stiffness, load);
  mfem::Vector reduced(2);
  mfem::DenseMatrixInverse(reduced_system.stiffness, true).Mult(reduced_system.load, reduced);
  const auto u = elimination.expand(reduced);

  // Closed-form two-DOF equilibrium with spring extension
  // (1-ratio)(v + arm*theta) - gap.
  const double f = 1 - ratio, spring = k * f * f;
  const double b11 = 12 * E * Iz / (L * L * L), b12 = -6 * E * Iz / (L * L), b22 = 4 * E * Iz / L;
  const double a = b11 + spring, b = b12 + arm * spring, c = b22 + arm * arm * spring + kr;
  const double force = F + k * f * gap, moment = M + arm * force;
  const double determinant = a * c - b * b;
  const double v = (c * force - b * moment) / determinant, theta = (a * moment - b * force) / determinant;
  const double tip = v + arm * theta;
  const double displacement_error = std::max({std::abs(u[B + y] - v), std::abs(u[C + y] - tip),
                                               std::abs(u[D + y] - (ratio * tip + gap))});
  const double rotation_error = std::max(std::abs(u[B + rz] - theta), std::abs(u[C + rz] - theta));
  require(displacement_error <= 1e-12 && rotation_error <= 1e-12, "reduced solve disagrees with the closed form");

  const double extension = f * tip - gap;
  mfem::Vector residual(dofs), reconstructed(dofs);
  stiffness.Mult(u, residual);
  residual -= load;
  const auto reactions = elimination.reactions(residual);
  reconstructed = 0.;
  double compatibility = 0, force_error = 0, moment_error = 0;
  for (std::size_t i = 0; i < equations.size(); ++i) {
    const auto &eq = equations[i];
    double value = eq.value;
    reconstructed[eq.dependent] += reactions[i];
    for (const auto &term : eq.terms) {
      reconstructed[term.dof] -= term.coefficient * reactions[i];
      value += term.coefficient * u[term.dof];
    }
    compatibility = std::max(compatibility, std::abs(value - u[eq.dependent]));
    if (eq.dependent == A + y)
      force_error = std::max(force_error, std::abs(reactions[i] + b11 * v + b12 * theta));
    if (eq.dependent == A + rz)
      moment_error = std::max(moment_error, std::abs(reactions[i] - b12 * v - .5 * b22 * theta));
  }
  force_error = std::max({force_error, std::abs(reactions[0] + k * extension),
                          std::abs(reactions[1 + y] - (f * k * extension - F))});
  moment_error = std::max(moment_error, std::abs(reactions[1 + rz] - kr * theta));
  for (int i = 0; i < dofs; ++i) {
    auto &error = i % 6 < 3 ? force_error : moment_error;
    error = std::max(error, std::abs(reconstructed[i] - residual[i]));
  }
  require(compatibility <= 1e-12 && force_error <= 1e-10 && moment_error <= 1e-9,
          "constraint reactions do not reproduce equilibrium");
  std::cout << "24 DOFs reduced to " << reduced.Size() << ", displacement error " << displacement_error
            << " mm, rotation error " << rotation_error << " rad, force reaction error " << force_error
            << " N, moment reaction error " << moment_error << " N mm\n";
}

template <typename Evaluate>
void rejects(Evaluate evaluate) {
  try {
    evaluate();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("invalid constraint or connector was accepted");
}

void check_validation() {
  rejects([] { Elimination cycle(2, {{0, {{1, .5}}}, {1, {{0, 2}}}}); });
  rejects([] { Elimination duplicate(2, {{0, {}}, {0, {}, 1}}); });
  rejects([] { Elimination bad_term(2, {{0, {{2, 1}}}}); });
  rejects([] { rigid_link(0, 4, {1, 2, 3}); });
  rejects([] { line_elements::connector_stiffness({0, 0, 0}, 1, 0); });
  const Elimination fixed(1, {{0, {}, .75}});
  mfem::DenseMatrix stiffness(1);
  mfem::Vector load(1);
  stiffness(0, 0) = 4;
  load[0] = 0;
  const auto reduced = fixed.reduce(stiffness, load);
  require(reduced.stiffness.Height() == 0 && reduced.load.Size() == 0 &&
          fixed.expand(reduced.load)[0] == .75, "fully prescribed system has an incorrect state");

  const auto link = rigid_link(0, 6, {.5, -2, 3});
  const Elimination offset(12, {link.begin(), link.end()});
  mfem::Vector reference(6);
  for (int i = 0; i < 6; ++i)
    reference[i] = (i % 3) + (i < 3 ? 1 : 2);
  const auto u = offset.expand(reference);
  const double expected[] = {18, -2, -2.5, 2, 3, 4};
  for (int i = 0; i < 6; ++i)
    require(u[6 + i] == expected[i], "oblique rigid offset has an incorrect sign or axis");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  coupled_system();
  check_validation();
  std::cout << "PASS multipoint elimination, rigid offsets and connector reactions\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
