// SPDX-License-Identifier: MIT
#include "arc_length.hpp"
#include "column_postbuckling.hpp"
#include "line_elements.hpp"
#include "linear_buckling.hpp"

#include <iomanip>
#include <iostream>

namespace {
constexpr int elements = 16, dofs = 2 * elements;
constexpr double length = 1000, E = 210000, I = 1500, area = 110, axial = E * area / length;
const double pi = std::acos(-1.), euler = E * I * (pi / length) * (pi / length);
const double critical_shortening = euler / axial;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

int transverse(int node) { return 2 * node - 1; }

void assemble(mfem::DenseMatrix &K, mfem::DenseMatrix &G) {
  const double h = length / elements;
  const auto elastic = line_elements::beam_stiffness({0, 0, 0}, {h, 0, 0}, {0, 1, 0},
                                                     E, 80000, {area, I, I, 2500});
  constexpr int slots[] = {1, 5, 7, 11};
  const auto geometric = linear_buckling::beam_geometric_stiffness(h, 1);
  K = 0.;
  G = 0.;
  for (int e = 0; e < elements; ++e) {
    const int indices[] = {transverse(e), 2 * e, e + 1 == elements ? -1 : transverse(e + 1),
                           2 * (e + 1) - (e + 1 == elements)};
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        if (indices[i] >= 0 && indices[j] >= 0) {
          K(indices[i], indices[j]) += elastic(slots[i], slots[j]);
          G(indices[i], indices[j]) += geometric(i, j);
        }
  }
}

double check_derivative(const column_postbuckling::ExtensibleColumn &column, const mfem::Vector &state) {
  mfem::Vector direction(dofs + 1), plus(state), minus(state), rp(dofs), rm(dofs), action(dofs);
  mfem::DenseMatrix jacobian(dofs, dofs + 1), unused(dofs, dofs + 1);
  const double h = 1e-5;
  for (int i = 0; i < dofs; ++i)
    direction[i] = std::sin(i + 1.) * (i % 2 == 0 ? .003 : 1.);
  direction[dofs] = .2;
  plus.Add(h, direction);
  minus.Add(-h, direction);
  column(plus, rp, unused);
  column(minus, rm, unused);
  column(state, action, jacobian);
  jacobian.Mult(direction, action);
  rp -= rm;
  rp /= 2 * h;
  rp -= action;
  return rp.Normlinf() / action.Normlinf();
}

void trace(const mfem::DenseMatrix &K, const mfem::DenseMatrix &G, const mfem::Vector &mode, double initial) {
  using namespace nonlinear;
  using namespace column_postbuckling;
  const int center = transverse(elements / 2);
  const auto imperfection = modal_imperfection(mode, center, initial);
  require(std::abs(imperfection[center] - initial) <= 1e-15, "modal seed missed the requested signed amplitude");
  mfem::Vector reversed(mode);
  reversed.Neg();
  reversed = modal_imperfection(reversed, center, initial);
  reversed -= imperfection;
  require(reversed.Normlinf() == 0., "eigenvector sign changed the prescribed imperfection");

  const ExtensibleColumn column(K, G, imperfection, axial, critical_shortening);
  const ArcLengthOptions options{.06, 5., 1., 1e-8, 1e-12, 12};
  mfem::Vector state(dofs + 1), orientation(dofs + 1), residual(dofs);
  mfem::DenseMatrix jacobian(dofs, dofs + 1);
  state = 0.;
  orientation = 0.;
  orientation[dofs] = 1;
  column(state, residual, jacobian);
  require(column.compression_N(state) == 0. && residual.Normlinf() == 0., "seeded column is not stress-free");
  bool tested_rejection = false;
  double force_error = 0, shortening_error = 0, shape_error = 0, max_residual = 0, max_radius_error = 0;
  double compression = 0;
  int steps = 0, beyond = 0;
  while (state[dofs] < 3. && steps < 120) {
    if (!tested_rejection && state[dofs] > .9) {
      const mfem::Vector before(state), previous(orientation);
      auto attempt = options;
      attempt.radius = .2;
      attempt.max_corrector_iterations = 1;
      try {
        advance_arc_length(state, orientation, attempt, column);
        throw std::runtime_error("expected postbuckling corrector rejection");
      } catch (const NewtonFailure &failure) {
        require(failure.kind == NewtonFailureKind::iteration_limit, "unexpected postbuckling failure");
      }
      for (int i = 0; i <= dofs; ++i)
        require(state[i] == before[i] && orientation[i] == previous[i], "rejected trial changed accepted branch");
      tested_rejection = true;
    }
    auto next = advance_arc_length(state, orientation, options, column);
    const double amplitude = next.state[center] + initial;
    const double actual_shortening = next.state[dofs] * critical_shortening;
    compression = column.compression_N(next.state);
    // Independent continuous sine solution. Bending equilibrium gives
    // P/Pcr = 1 - w0/w, and the change in arc length adds to P L / EA.
    const double exact_N = euler * (1 - initial / amplitude);
    const double exact_mm = exact_N / axial + (pi * pi / (4 * length)) *
                              (amplitude * amplitude - initial * initial);
    require(next.state[dofs] > state[dofs] && (amplitude - initial) * initial > 0 &&
            std::abs(amplitude) > std::abs(state[center] + initial) &&
            next.load_trend == LoadTrend::increasing, "continued column left the selected branch");
    beyond += next.state[dofs] > 1;
    force_error = std::max(force_error, std::abs(compression - exact_N));
    shortening_error = std::max(shortening_error, std::abs(actual_shortening - exact_mm));
    max_residual = std::max(max_residual, next.residual_norm);
    max_radius_error = std::max(max_radius_error, next.radius_error);
    for (int node = 1; node < elements; ++node) {
      const int i = transverse(node);
      const double transverse_mm = next.state[i] + imperfection[i];
      shape_error = std::max(shape_error, std::abs(transverse_mm / amplitude - std::sin(pi * node / elements)));
    }
    state = std::move(next.state);
    orientation = std::move(next.tangent);
    ++steps;
  }
  const double tangent_error = check_derivative(column, state);
  std::cout << "Seed " << initial << " mm, " << steps << " accepted steps, " << beyond
            << " beyond Euler shortening, final normalized shortening " << state[dofs] << '\n'
            << "Final midspan " << state[center] + initial << " mm, compression " << compression << " N\n"
            << "Maximum force error " << force_error << " N, shortening error " << shortening_error
            << " mm, normalized shape error " << shape_error << '\n'
            << "Maximum residual " << max_residual << ", radius error " << max_radius_error
            << ", relative tangent error " << tangent_error << '\n';
  require(tested_rejection && beyond > 10 && state[dofs] >= 3 && compression >= .95 * euler &&
          force_error <= .01 && shortening_error <= 1e-6 && shape_error <= 1e-8 &&
          max_residual <= options.residual_tolerance && max_radius_error <= options.arc_tolerance &&
          tangent_error <= 1e-7, "postbuckling path, rollback or tangent differs from reference");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  mfem::DenseMatrix K(dofs), G(dofs);
  assemble(K, G);
  const auto modes = linear_buckling::first_modes(K, G, 1);
  require(modes.size() == 1, "missing Euler seed mode");
  trace(K, G, modes.front().shape, .25);
  trace(K, G, modes.front().shape, -.25);
  std::cout << "PASS seeded Euler column postbuckling continuation and rollback\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
