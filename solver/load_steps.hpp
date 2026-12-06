// SPDX-License-Identifier: MIT
#pragma once

#include "job_reader.hpp"

namespace load_steps {

struct Increment {
  int load_step;
  int increment;
  double fraction;
  double factor;
};

using Curve = std::vector<std::pair<double, double>>;

inline double factor_at(const Curve &points, double fraction) {
  const auto upper = std::lower_bound(points.begin() + 1, points.end(), fraction,
                                      [](const auto &point, double x) { return point.first < x; });
  const auto &[end, end_factor] = *upper;
  const auto &[start, start_factor] = *(upper - 1);
  const double alpha = (fraction - start) / (end - start);
  return (1.0 - alpha) * start_factor + alpha * end_factor;
}

inline std::vector<Increment> schedule(const job_reader::json &input,
                                       const job_reader::json &settings,
                                       std::vector<Curve> *curves = nullptr) {
  constexpr int limit = 10000;
  if (!input.contains("load_steps")) {
    const int count = settings.value("steps", 10);
    if (count <= 0 || count > limit)
      throw std::runtime_error("Invalid solver settings");
    if (curves)
      curves->push_back({{0, 0}, {1, 1}});
    std::vector<Increment> out;
    out.reserve(count);
    for (int i = 1; i <= count; ++i) {
      const double fraction = double(i) / count;
      out.push_back({1, i, fraction, fraction});
    }
    return out;
  }

  const auto &steps = input.at("load_steps");
  if (!steps.is_array() || steps.empty())
    throw std::runtime_error("load_steps must be a nonempty array");
  std::vector<Increment> out;
  double previous_factor = 0.0;
  for (std::size_t i = 0; i < steps.size(); ++i) {
    const auto &step = steps[i];
    const auto field = "load_steps[" + std::to_string(i) + "]";
    if (!step.contains("increments") || !job_reader::is_nonnegative_integer(step.at("increments")))
      throw std::runtime_error(field + ".increments: expected a positive integer");
    const auto count = step.at("increments").get<std::uint64_t>();
    if (count == 0 || count > limit - out.size())
      throw std::runtime_error(field +
                               ".increments: total increment count must be between 1 and 10000");
    if (!step.contains("curve") || !step.at("curve").is_array() || step.at("curve").size() < 2)
      throw std::runtime_error(field + ".curve: expected at least two [fraction, factor] points");

    Curve points;
    for (const auto &point : step.at("curve")) {
      if (!point.is_array() || point.size() != 2 || !point[0].is_number() || !point[1].is_number())
        throw std::runtime_error(field + ".curve: expected numeric [fraction, factor] points");
      const double fraction = point[0].get<double>(), factor = point[1].get<double>();
      if (!(fraction >= 0.0 && fraction <= 1.0 && std::isfinite(factor)))
        throw std::runtime_error(field + ".curve: fractions must be in [0,1] and factors finite");
      if (!points.empty() && fraction <= points.back().first)
        throw std::runtime_error(field + ".curve: fractions must be strictly increasing");
      points.emplace_back(fraction, factor);
    }
    if (points.front().first != 0.0 || points.back().first != 1.0)
      throw std::runtime_error(field + ".curve: fractions must span 0 to 1");
    if (points.front().second != previous_factor)
      throw std::runtime_error(
          field + ".curve: starting factor must match the previous end (zero initially)");

    for (int increment = 1; increment <= static_cast<int>(count); ++increment) {
      const double fraction = double(increment) / static_cast<double>(count);
      const double factor = factor_at(points, fraction);
      if (!std::isfinite(factor))
        throw std::runtime_error(field + ".curve: interpolated factor is out of range");
      out.push_back({static_cast<int>(i + 1), increment, fraction, factor});
    }
    previous_factor = points.back().second;
    if (curves)
      curves->push_back(std::move(points));
  }
  return out;
}

} // namespace load_steps
