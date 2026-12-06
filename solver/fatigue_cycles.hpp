// SPDX-License-Identifier: MIT
#pragma once

#include <cmath>
#include <stdexcept>
#include <vector>

namespace fatigue {

struct Cycle {
  double range, mean, count;
};

// ASTM E1049 three-point rainflow on one finite record. Remove plateaus
// and monotone interior points. Keep both endpoints and count residual
// excursions as half cycles.
inline std::vector<Cycle> rainflow(const std::vector<double> &samples) {
  std::vector<Cycle> cycles;
  if (samples.empty())
    return cycles;

  const auto range = [](double a, double b) {
    const double value = std::abs(a - b);
    if (!std::isfinite(value))
      throw std::overflow_error("Rainflow range is out of bounds");
    return value;
  };
  const auto record = [&](double a, double b, double span, double count) {
    cycles.push_back({span, 0.5 * a + 0.5 * b, count});
  };

  std::vector<double> reversals;
  const auto push = [&](double value) {
    reversals.push_back(value);
    while (reversals.size() >= 3) {
      const std::size_t n = reversals.size();
      const double earlier = range(reversals[n - 3], reversals[n - 2]);
      if (range(reversals[n - 2], reversals[n - 1]) < earlier)
        break;
      if (n == 3) {
        // The first outstanding reversal is the starting point of a half cycle.
        record(reversals[0], reversals[1], earlier, 0.5);
        reversals[0] = reversals[1];
        reversals[1] = reversals[2];
        reversals.pop_back();
      } else {
        record(reversals[n - 3], reversals[n - 2], earlier, 1.);
        reversals[n - 3] = reversals[n - 1];
        reversals.resize(n - 2);
      }
    }
  };

  double previous = samples.front();
  if (!std::isfinite(previous))
    throw std::invalid_argument("Rainflow samples must be finite");
  int direction = 0;
  for (std::size_t i = 1; i < samples.size(); ++i) {
    const double current = samples[i];
    if (!std::isfinite(current))
      throw std::invalid_argument("Rainflow samples must be finite");
    if (current == previous)
      continue;
    const int next = current > previous ? 1 : -1;
    if (next != direction)
      push(previous);
    previous = current;
    direction = next;
  }
  if (direction != 0)
    push(previous);

  for (std::size_t i = 1; i < reversals.size(); ++i)
    record(reversals[i - 1], reversals[i], range(reversals[i - 1], reversals[i]), 0.5);
  return cycles;
}

// Palmgren–Miner D = sum(n / N). The supplied law takes amplitude and
// mean in the history's units and returns cycles to failure. Positive
// infinity explicitly represents infinite life. Damage can exceed one.
template <typename Life> double miner_damage(const std::vector<Cycle> &cycles, const Life &life) {
  long double damage = 0.;
  for (const auto &[range, mean, count] : cycles) {
    if (!std::isfinite(range) || range < 0. || !std::isfinite(mean) || !std::isfinite(count) ||
        count < 0.)
      throw std::invalid_argument(
          "Fatigue cycles require finite range, mean and nonnegative count");
    if (range == 0. || count == 0.)
      continue;
    const double cycles_to_failure = life(0.5 * range, mean);
    if (!(cycles_to_failure > 0.))
      throw std::invalid_argument("Fatigue life must be positive");
    damage += static_cast<long double>(count) / cycles_to_failure;
  }
  const double total = static_cast<double>(damage);
  if (!std::isfinite(total))
    throw std::overflow_error("Cumulative fatigue damage is out of range");
  return total;
}

} // namespace fatigue
