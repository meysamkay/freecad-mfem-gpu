// SPDX-License-Identifier: MIT
#pragma once

#include "truss_sensitivity.hpp"

#include <algorithm>
#include <numeric>

namespace truss_topology {

struct Iteration {
  double compliance_N_mm;
  double volume_fraction;
};

struct Result {
  std::vector<double> density;
  std::vector<Iteration> history;
};

namespace detail {

constexpr double stiffness_floor = 1e-4;
constexpr double volume_tolerance = 1e-12;

// Euclidean projection onto box bounds and a weighted material budget.
inline void project(std::vector<double> &trial, const std::vector<double> &weights, double target) {
  double lower = std::numeric_limits<double>::infinity(), upper = -lower;
  for (std::size_t i = 0; i < trial.size(); ++i) {
    lower = std::min(lower, (trial[i] - 1.) / weights[i]);
    upper = std::max(upper, trial[i] / weights[i]);
  }
  for (int i = 0; i < 80; ++i) {
    const double multiplier = .5 * lower + .5 * upper;
    double volume = 0.;
    for (std::size_t j = 0; j < trial.size(); ++j)
      volume += weights[j] * std::clamp(trial[j] - multiplier * weights[j], 0., 1.);
    if (volume > target)
      lower = multiplier;
    else
      upper = multiplier;
  }
  const double multiplier = .5 * lower + .5 * upper;
  for (std::size_t i = 0; i < trial.size(); ++i)
    trial[i] = std::clamp(trial[i] - multiplier * weights[i], 0., 1.);
  const double volume = std::inner_product(trial.begin(), trial.end(), weights.begin(), 0.);
  if (!std::isfinite(volume) || std::abs(volume - target) > volume_tolerance)
    throw std::runtime_error("Could not project truss densities to the material budget");
}

} // namespace detail

// CPU ground-structure topology optimization for one fixed load case.
// Densities scale physical volume linearly and stiffness cubically. The
// positive stiffness floor keeps intermediate, nearly void designs solvable.
inline Result optimize(const std::vector<line_elements::Vector> &nodes,
                       const std::vector<truss_sensitivity::Member> &members,
                       const mfem::Vector &load,
                       const multipoint_constraints::Elimination &constraints,
                       double volume_fraction) {
  if (members.empty() || !(volume_fraction > 0. && volume_fraction < 1.))
    throw std::invalid_argument("Truss topology requires members and a volume fraction in (0, 1)");

  std::vector<double> weights;
  weights.reserve(members.size());
  for (const auto &member : members) {
    const auto first = static_cast<std::size_t>(member.first);
    const auto second = static_cast<std::size_t>(member.second);
    if (first >= nodes.size() || second >= nodes.size())
      throw std::invalid_argument("Truss topology member refers to an invalid node");
    line_elements::Vector axis{};
    const double length = line_elements::detail::direction(nodes[first], nodes[second], axis);
    const double volume = length * member.area_mm2;
    if (!(volume > 0.) || !std::isfinite(volume))
      throw std::invalid_argument("Truss topology requires finite positive member volumes");
    weights.push_back(volume);
  }
  const double total_volume = std::accumulate(weights.begin(), weights.end(), 0.);
  if (!std::isfinite(total_volume))
    throw std::invalid_argument("Total truss member volume is out of range");
  for (auto &weight : weights) {
    weight /= total_volume;
    if (!std::isfinite(2. / weight))
      throw std::invalid_argument("Truss member volume fraction is out of range");
  }

  const auto solve = [&](const std::vector<double> &density) {
    auto effective = members;
    for (std::size_t i = 0; i < members.size(); ++i) {
      const double rho = density[i];
      effective[i].area_mm2 *=
          detail::stiffness_floor + (1. - detail::stiffness_floor) * rho * rho * rho;
    }
    return truss_sensitivity::evaluate(nodes, effective, load, constraints);
  };
  const auto volume_of = [&](const std::vector<double> &density) {
    return std::inner_product(density.begin(), density.end(), weights.begin(), 0.);
  };
  Result result{std::vector<double>(members.size(), volume_fraction), {}};
  auto response = solve(result.density);
  result.history.push_back({response.compliance_N_mm, volume_of(result.density)});
  std::vector<double> gradient(members.size()), trial(members.size());
  for (int iteration = 0; iteration < 100; ++iteration) {
    double scale = 0.;
    for (std::size_t i = 0; i < members.size(); ++i) {
      const double rho = result.density[i];
      gradient[i] = response.area_gradient_N_per_mm[i] * members[i].area_mm2 *
                    (3. * (1. - detail::stiffness_floor) * rho * rho);
      if (!std::isfinite(gradient[i]))
        throw std::runtime_error("Truss topology gradient is out of range");
      scale = std::max(scale, std::abs(gradient[i]));
    }
    if (scale == 0.)
      return result;

    bool accepted = false;
    for (double step = 1.; step >= 1e-9; step *= .5) {
      for (std::size_t i = 0; i < trial.size(); ++i)
        trial[i] = result.density[i] - step * (gradient[i] / scale);
      detail::project(trial, weights, volume_fraction);
      double move = 0., slope = 0.;
      for (std::size_t i = 0; i < trial.size(); ++i) {
        const double change = trial[i] - result.density[i];
        move = std::max(move, std::abs(change));
        slope += gradient[i] * change;
      }
      if (step == 1. && move <= 1e-8)
        return result;
      if (!(slope < 0.))
        continue;
      auto candidate = solve(trial);
      if (candidate.compliance_N_mm < response.compliance_N_mm &&
          candidate.compliance_N_mm <= response.compliance_N_mm + 1e-4 * slope) {
        response = std::move(candidate);
        result.density.swap(trial);
        result.history.push_back({response.compliance_N_mm, volume_of(result.density)});
        accepted = true;
        break;
      }
    }
    if (!accepted)
      throw std::runtime_error("Truss topology line search could not decrease compliance");
  }
  throw std::runtime_error("Truss topology did not converge within 100 iterations");
}

} // namespace truss_topology
