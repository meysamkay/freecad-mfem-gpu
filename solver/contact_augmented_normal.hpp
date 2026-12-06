// SPDX-License-Identifier: MIT
#pragma once

#include "contact_interface_constraints.hpp"

namespace contact_search {

struct AugmentedNormalTrial {
  std::vector<double> projected_force_N;
  std::vector<Position> residual_N;
  double max_penetration_mm = 0;
};

// Fixed small-displacement gap rows with nodal force multipliers. Keep the
// multipliers fixed during equilibrium and promote the projected values only
// after accepting that equilibrium as an augmentation iterate.
class AugmentedNormalContact {
public:
  AugmentedNormalContact(const std::vector<InterfaceLink> &links, double penalty_N_per_mm)
      : penalty_(penalty_N_per_mm) {
    if (!std::isfinite(penalty_) || penalty_ <= 0)
      throw std::runtime_error("augmented normal penalty must be finite and positive");
    rows_.reserve(links.size());
    for (const auto &link : links)
      rows_.push_back({link, link.frame.normal, -link.reference_gap_mm});
  }

  AugmentedNormalTrial evaluate(const std::vector<Position> &displacement,
                                const std::vector<double> &multiplier_N) const {
    if (multiplier_N.size() != rows_.size())
      throw std::runtime_error("wrong number of augmented normal multipliers");
    AugmentedNormalTrial trial{{}, std::vector<Position>(displacement.size()), 0};
    trial.projected_force_N.reserve(rows_.size());
    for (std::size_t i = 0; i < rows_.size(); ++i) {
      const double multiplier = multiplier_N[i];
      if (!std::isfinite(multiplier) || multiplier < 0)
        throw std::runtime_error("augmented normal multiplier must be finite and nonnegative");
      const auto &row = rows_[i];
      const double gap = row_value(row, displacement) - row.target_mm;
      const double predictor = multiplier - penalty_ * gap;
      if (!std::isfinite(predictor))
        throw std::runtime_error("augmented normal predictor exceeds the numeric range");
      const double pressure_force = std::max(0.0, predictor);
      trial.projected_force_N.push_back(pressure_force);
      trial.max_penetration_mm = std::max(trial.max_penetration_mm, -gap);
      scatter(row, -pressure_force, trial.residual_N);
    }
    return trial;
  }

  // Smooth-branch tangent at fixed multipliers. At zero predictor use the
  // inactive branch.
  std::vector<Position> tangent(const AugmentedNormalTrial &trial,
                                 const std::vector<Position> &direction) const {
    if (trial.projected_force_N.size() != rows_.size() || trial.residual_N.size() != direction.size())
      throw std::runtime_error("augmented normal tangent dimensions do not match");
    std::vector<Position> action(direction.size());
    for (std::size_t i = 0; i < rows_.size(); ++i)
      if (trial.projected_force_N[i] > 0)
        scatter(rows_[i], penalty_ * row_value(rows_[i], direction), action);
    return action;
  }

private:
  static double row_value(const InterfaceConstraint &row, const std::vector<Position> &values) {
    double result = 0;
    row.terms([&](std::size_t node, int d, double weight) { result += weight * values.at(node)[d]; });
    return result;
  }

  static void scatter(const InterfaceConstraint &row, double magnitude, std::vector<Position> &result) {
    row.terms([&](std::size_t node, int d, double weight) {
      auto &value = result.at(node)[d];
      value += weight * magnitude;
      if (!std::isfinite(value))
        throw std::runtime_error("augmented normal contribution exceeds the numeric range");
    });
  }

  double penalty_;
  std::vector<InterfaceConstraint> rows_;
};

} // namespace contact_search
