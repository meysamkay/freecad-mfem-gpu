// SPDX-License-Identifier: MIT
#include "arc_length.hpp"

#include <iomanip>
#include <iostream>

namespace {
constexpr double half_span = 1.0, rise = 0.5, stiffness = 1.0, reference_force = 1.0;
const double rest_length = std::hypot(half_span, rise);

// Symmetric two-bar truss with horizontal displacement x and downward displacement w.
void truss(const mfem::Vector &state, mfem::Vector &residual, mfem::DenseMatrix &jacobian) {
  residual = 0.0;
  jacobian = 0.0;
  for (const double support : {-half_span, half_span}) {
    const double g[2] = {state(0) - support, state(1) - rise};
    const double length = std::hypot(g[0], g[1]);
    const double stretch = 1 - rest_length / length;
    const double derivative = rest_length / (length * length * length);
    for (int i = 0; i < 2; ++i) {
      residual(i) += stiffness * stretch * g[i];
      for (int j = 0; j < 2; ++j)
        jacobian(i, j) += stiffness * ((i == j ? stretch : 0.0) + derivative * g[i] * g[j]);
    }
  }
  residual(1) -= reference_force * state(2);
  jacobian(1, 2) = -reference_force;
}

double analytical_load(double displacement) {
  const double height = rise - displacement;
  const double length = std::hypot(half_span, height);
  return 2 * stiffness * (rest_length / length - 1) * height / reference_force;
}
} // namespace

int main() try {
  using namespace nonlinear;
  const ArcLengthOptions options{0.10, rise, 0.05, 1e-12, 1e-12, 12};
  mfem::Vector state({0.0, 0.0, 0.0}), orientation({0.0, 0.0, 1.0});
  auto short_attempt = options;
  short_attempt.max_corrector_iterations = 1;
  bool rejected = false;
  try {
    advance_arc_length(state, orientation, short_attempt, truss);
  } catch (const NewtonFailure &error) {
    rejected = error.kind == NewtonFailureKind::iteration_limit;
  }
  if (!rejected || state.Norml2() != 0.0 || orientation(2) != 1.0)
    throw std::runtime_error("failed corrector changed the accepted truss state or orientation");

  // On the symmetric path d(load)/dw is zero at L³ = L0 a².
  const double critical_length = std::cbrt(rest_length * half_span * half_span);
  const double critical_height = std::sqrt(critical_length * critical_length - half_span * half_span);
  const double max_at = rise - critical_height, min_at = rise + critical_height;
  const double max_load = analytical_load(max_at), min_load = analytical_load(min_at);
  int maxima = 0, minima = 0, descending = 0, steps = 0, max_iterations = 0;
  double load_error = 0.0, radius_error = 0.0, residual = 0.0, lateral = 0.0;
  std::cout << std::setprecision(10);
  while (steps < 100 && state(1) < 2 * rise) {
    auto next = advance_arc_length(state, orientation, options, truss);
    ++steps;
    const double w = next.state(1), load = next.state(2);
    if (!(w > state(1)))
      throw std::runtime_error("arc-length step reversed along the truss branch");
    const auto trend = (w < max_at || w > min_at) ? LoadTrend::increasing : LoadTrend::decreasing;
    if (next.load_trend != trend)
      throw std::runtime_error("reported load direction disagrees with the analytical slope");
    if (next.crossed_limit == LimitPoint::maximum) {
      if (!(state(1) <= max_at && max_at <= w && max_load >= std::max(state(2), load)))
        throw std::runtime_error("reported maximum does not bracket the analytical limit");
      std::cout << "  maximum at " << max_at << " mm, load " << max_load
                << ", bracket [" << state(1) << ", " << w << "] mm\n";
      ++maxima;
    }
    if (next.crossed_limit == LimitPoint::minimum) {
      if (!(state(1) <= min_at && min_at <= w && min_load <= std::min(state(2), load)))
        throw std::runtime_error("reported minimum does not bracket the analytical limit");
      std::cout << "  minimum at " << min_at << " mm, load " << min_load
                << ", bracket [" << state(1) << ", " << w << "] mm\n";
      ++minima;
    }
    if (next.load_trend == LoadTrend::decreasing)
      ++descending;
    load_error = std::max(load_error, std::abs(load - analytical_load(w)));
    radius_error = std::max(radius_error, next.radius_error);
    residual = std::max(residual, next.residual_norm);
    lateral = std::max(lateral, std::abs(next.state(0)));
    max_iterations = std::max(max_iterations, next.corrector_iterations);
    state = std::move(next.state);
    orientation = std::move(next.tangent);
  }

  // At the exact maximum the vertical displacement tangent vanishes. A bordered
  // predictor given the incoming horizontal-in-load tangent must still advance.
  const mfem::Vector fold({0.0, max_at, max_load}), incoming({0.0, 1.0, 0.0});
  const auto beyond = advance_arc_length(fold, incoming, options, truss);
  const bool leaves_fold = beyond.state(1) > max_at && beyond.state(2) < max_load &&
                           beyond.load_trend == LoadTrend::decreasing;
  const bool pass = maxima == 1 && minima == 1 && descending > 1 && state(1) >= 2 * rise &&
                    leaves_fold && load_error <= 1e-11 && lateral <= 1e-11 &&
                    residual <= options.residual_tolerance && radius_error <= options.arc_tolerance;
  std::cout << (pass ? "PASS" : "FAIL") << " analytical two-bar snap-through\n"
            << "  accepted steps: " << steps << ", descending: " << descending
            << ", max corrector iterations: " << max_iterations << '\n'
            << "  max load factor, equilibrium and scaled radius errors: " << load_error << ", "
            << residual << " N, " << radius_error << '\n'
            << "  max lateral displacement [mm]: " << lateral
            << ", advanced from exact fold: " << leaves_fold << '\n';
  return pass ? 0 : 1;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
