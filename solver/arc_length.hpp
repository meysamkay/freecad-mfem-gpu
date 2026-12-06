// SPDX-License-Identifier: MIT
#pragma once

#include "newton_cutback.hpp"

namespace nonlinear {

struct ArcLengthOptions {
  double radius;
  double displacement_scale = 1.0;
  double load_scale = 1.0;
  double residual_tolerance = 1e-10;
  double arc_tolerance = 1e-10;
  int max_corrector_iterations = 12;
};

enum class LoadTrend { increasing, stationary, decreasing };
enum class LimitPoint { none, maximum, minimum };

struct ArcLengthStep {
  mfem::Vector state;   // Physical displacement followed by the load factor.
  mfem::Vector tangent; // Oriented unit tangent in scaled coordinates.
  int corrector_iterations;
  double residual_norm;
  double radius_error;
  LoadTrend load_trend;
  LimitPoint crossed_limit;
};

namespace detail {

inline mfem::Vector solve_arc_border(const mfem::DenseMatrix &jacobian,
                                     const mfem::Vector &row, const mfem::Vector &rhs,
                                     double last_rhs, const ArcLengthOptions &options) {
  const int n = jacobian.Height(), size = n + 1;
  mfem::DenseMatrix bordered(size);
  mfem::Vector result(size);
  for (int col = 0; col < size; ++col) {
    const double scale = col == n ? options.load_scale : options.displacement_scale;
    for (int i = 0; i < n; ++i) {
      bordered(i, col) = jacobian(i, col) * scale;
      if (!std::isfinite(bordered(i, col)))
        throw NewtonFailure(NewtonFailureKind::linear_solve, "Non-finite arc-length Jacobian");
    }
    bordered(n, col) = row(col);
  }
  for (int i = 0; i < n; ++i)
    result(i) = rhs(i);
  result(n) = last_rhs;
  mfem::Array<int> pivots(size);
  mfem::LUFactors lu(bordered.Data(), pivots.GetData());
  if (!lu.Factor(size))
    throw NewtonFailure(NewtonFailureKind::linear_solve, "Singular bordered arc-length Jacobian");
  lu.Solve(size, 1, result.HostReadWrite());
  if (!std::isfinite(result.Norml2()))
    throw NewtonFailure(NewtonFailureKind::linear_solve, "Non-finite arc-length correction");
  return result;
}

inline LoadTrend load_trend(double scaled_slope) {
  constexpr double zero = 64 * std::numeric_limits<double>::epsilon();
  if (scaled_slope > zero)
    return LoadTrend::increasing;
  if (scaled_slope < -zero)
    return LoadTrend::decreasing;
  return LoadTrend::stationary;
}

} // namespace detail

// Evaluate(state, residual, Jacobian) supplies n equilibrium equations and their derivatives
// with respect to n physical displacements and the load factor, in that order. The CPU
// corrector solves the full bordered system through a singular displacement tangent.
// The orientation is a nonzero direction in scaled coordinates (often +load initially).
// Use the returned state and tangent for the next step. Caller state is only read.
template <typename Evaluate>
ArcLengthStep advance_arc_length(const mfem::Vector &accepted, const mfem::Vector &orientation,
                                const ArcLengthOptions &options, const Evaluate &evaluate) {
  const auto positive = [](double x) { return std::isfinite(x) && x > 0.0; };
  const int size = accepted.Size(), n = size - 1;
  if (n < 1 || orientation.Size() != size || !positive(options.radius) ||
      !positive(options.displacement_scale) || !positive(options.load_scale) ||
      !positive(options.residual_tolerance) || !positive(options.arc_tolerance) ||
      options.arc_tolerance >= options.radius || options.max_corrector_iterations < 1)
    throw std::runtime_error("Invalid arc-length state, orientation or options");
  const auto scale = [&](int i) { return i == n ? options.load_scale : options.displacement_scale; };
  mfem::Vector anchor(size), point(size), physical(size), residual(n), zero(n);
  const auto *accepted_values = accepted.HostRead();
  for (int i = 0; i < size; ++i)
    anchor(i) = accepted_values[i] / scale(i);
  const auto *orientation_values = orientation.HostRead();
  mfem::Vector normal(size);
  std::copy_n(orientation_values, size, normal.HostWrite());
  const double orientation_norm = normal.Norml2();
  if (!positive(orientation_norm) || !std::isfinite(anchor.Norml2()))
    throw std::runtime_error("Arc-length state and orientation must be finite with a nonzero direction");
  normal /= orientation_norm;
  zero = 0.0;
  mfem::DenseMatrix jacobian(n, size);
  const auto evaluate_at = [&] {
    for (int i = 0; i < size; ++i) {
      physical(i) = point(i) * scale(i);
      if (!std::isfinite(physical(i)))
        throw NewtonFailure(NewtonFailureKind::residual, "Non-finite arc-length trial state");
    }
    evaluate(physical, residual, jacobian);
    if (residual.Size() != n || jacobian.Height() != n || jacobian.Width() != size)
      throw std::runtime_error("Arc-length callback must supply n residuals and an n by n+1 Jacobian");
    const double norm = residual.Norml2();
    if (!std::isfinite(norm))
      throw NewtonFailure(NewtonFailureKind::residual, "Non-finite arc-length equilibrium residual");
    return norm;
  };
  const auto unit_tangent = [&](const mfem::Vector &direction) {
    auto tangent = detail::solve_arc_border(jacobian, direction, zero, 1.0, options);
    const double norm = tangent.Norml2();
    if (!positive(norm))
      throw NewtonFailure(NewtonFailureKind::linear_solve, "Degenerate arc-length tangent");
    tangent /= norm;
    return tangent;
  };

  point = anchor;
  if (evaluate_at() > options.residual_tolerance)
    throw std::runtime_error("Arc-length step must start at an equilibrium");
  const auto predictor = unit_tangent(normal);
  point.Add(options.radius, predictor);
  mfem::Vector chord(size);
  for (int iterations = 0; ; ++iterations) {
    const double residual_norm = evaluate_at();
    subtract(point, anchor, chord);
    const double radius = chord.Norml2();
    const double radius_error = std::abs(radius - options.radius);
    if (!std::isfinite(radius))
      throw NewtonFailure(NewtonFailureKind::residual, "Non-finite arc-length constraint");
    if (residual_norm <= options.residual_tolerance && radius_error <= options.arc_tolerance) {
      if (!(chord * predictor > 0.0))
        throw NewtonFailure(NewtonFailureKind::line_search, "Arc-length root lies behind the predictor");
      auto tangent = unit_tangent(predictor);
      const auto before = detail::load_trend(predictor(n)), after = detail::load_trend(tangent(n));
      LimitPoint limit = LimitPoint::none;
      if (before == LoadTrend::increasing && after == LoadTrend::decreasing)
        limit = LimitPoint::maximum;
      if (before == LoadTrend::decreasing && after == LoadTrend::increasing)
        limit = LimitPoint::minimum;
      return {std::move(physical), std::move(tangent), iterations, residual_norm,
              radius_error, after, limit};
    }
    if (iterations == options.max_corrector_iterations)
      throw NewtonFailure(NewtonFailureKind::iteration_limit, "Arc-length corrector iteration limit reached");
    // Newton equation for (||chord||² - radius²)/(2 radius).
    const double constraint = 0.5 * (radius - options.radius) * (1 + radius / options.radius);
    chord /= options.radius;
    residual.Neg();
    point += detail::solve_arc_border(jacobian, chord, residual, -constraint, options);
  }
}

} // namespace nonlinear
