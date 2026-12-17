// SPDX-License-Identifier: MIT
#pragma once

#include <mfem.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace nonlinear {

enum class NewtonFailureKind { geometry, residual, linear_solve, line_search, iteration_limit };

class NewtonFailure : public std::runtime_error {
public:
  NewtonFailure(NewtonFailureKind kind, const std::string &message)
      : std::runtime_error(message), kind(kind) {}

  const NewtonFailureKind kind;
};

inline const char *name(NewtonFailureKind kind) {
  switch (kind) {
  case NewtonFailureKind::geometry:
    return "geometry";
  case NewtonFailureKind::residual:
    return "nonfinite_residual";
  case NewtonFailureKind::linear_solve:
    return "linear_solve";
  case NewtonFailureKind::line_search:
    return "line_search";
  case NewtonFailureKind::iteration_limit:
    return "iteration_limit";
  }
  return "unknown";
}

// Retry from the last converged displacement inside the nominal increment.
// Only the caller commits the nominal endpoint.
template <typename Attempt, typename Report>
void solve_interval(mfem::Vector &u, double start, double end, int remaining,
                    const Attempt &attempt, const Report &report) {
  mfem::Vector previous(u.Size());
  previous.UseDevice(u.UseDevice());
  std::vector<double> pending{end};
  while (!pending.empty()) {
    const double target = pending.back();
    previous = u;
    try {
      attempt(target);
      start = target;
      pending.pop_back();
    } catch (const NewtonFailure &failure) {
      const double half = start + 0.5 * (target - start);
      if (remaining == 0 || !(half > start && half < target))
        throw;
      --remaining;
      u = previous;
      report(failure.kind, start, target, half);
      pending.push_back(half);
    }
  }
}

struct IncrementBounds {
  double minimum, maximum, growth;
};

inline double bounded_target(double start, double end, double proposal,
                             const IncrementBounds &bounds) {
  constexpr double rounding = 4 * std::numeric_limits<double>::epsilon();
  const double remaining = end - start;
  double size = std::min({proposal, bounds.maximum, remaining});
  const double tail = remaining - size;
  if (tail > rounding) {
    // Leave enough room for the smallest number of admissible remaining increments.
    const double count = std::ceil((tail - rounding) / bounds.maximum);
    const double minimum_tail = count * bounds.minimum;
    size = remaining - std::max(tail, minimum_tail);
  }
  const double target = remaining - size <= rounding ? end : start + size;
  const double actual = target - start;
  if (!(target > start && target <= end && actual >= bounds.minimum - rounding &&
        actual <= bounds.maximum + rounding))
    throw std::runtime_error("Adaptive increment bounds cannot reach the nominal endpoint");
  return target;
}

template <typename Attempt, typename Report, typename Accepted>
void solve_bounded_interval(mfem::Vector &u, double start, double end, int remaining,
                            const IncrementBounds &bounds, const Attempt &attempt,
                            const Report &report, const Accepted &accepted) {
  mfem::Vector previous(u.Size());
  previous.UseDevice(u.UseDevice());
  double target = bounded_target(start, end, bounds.maximum, bounds);
  for (;;) {
    previous = u;
    try {
      attempt(target);
    } catch (const NewtonFailure &failure) {
      if (remaining == 0)
        throw;
      const double size = target - start;
      const double proposal = std::max(bounds.minimum, 0.5 * size);
      if (proposal >= size)
        throw std::runtime_error(std::string("Adaptive minimum increment reached: ") +
                                 failure.what());
      const double retry = bounded_target(start, end, proposal, bounds);
      if (retry >= target)
        throw std::runtime_error(std::string("Adaptive minimum increment reached: ") +
                                 failure.what());
      --remaining;
      u = previous;
      report(failure.kind, start, target, retry);
      target = retry;
      continue;
    }
    accepted(start, target);
    if (target == end)
      return;
    const double proposal = (target - start) * bounds.growth;
    start = target;
    target = bounded_target(start, end, proposal, bounds);
  }
}

} // namespace nonlinear
