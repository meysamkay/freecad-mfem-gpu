// SPDX-License-Identifier: MIT
#pragma once

#include <mfem.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace transient {

struct ExplicitStepLimit {
  double bound_s, safe_step_s;
  int controlling_dof;
};

struct MassScaling {
  mfem::Vector mass;
  ExplicitStepLimit limit;
  double added_diagonal_mass, added_fraction, largest_factor;
  int scaled_dofs;
};

// CPU planning for a symmetric positive semidefinite, constrained linear K
// and a positive diagonal M. Rebuild when stiffness changes. The row sums
// bound the eigenvalues of M^-1 K and hence the undamped central difference
// limit. Counts and mass totals refer to the diagonal entries supplied.
class LumpedStepEstimate {
public:
  explicit LumpedStepEstimate(const mfem::SparseMatrix &K) {
    if (!K.Finalized() || K.Height() <= 0 || K.Width() != K.Height())
      throw std::invalid_argument("Explicit step estimate needs a finalized square stiffness");
    const auto *offsets = K.HostReadI();
    const auto *values = K.HostReadData();
    rows_.resize(K.Height());
    for (int row = 0; row < K.Height(); ++row) {
      long double sum = 0;
      for (int k = offsets[row]; k < offsets[row + 1]; ++k)
        sum += std::abs(values[k]);
      if (!std::isfinite(sum))
        throw std::invalid_argument("Explicit stiffness row sum is out of range");
      rows_[row] = sum;
    }
  }

  ExplicitStepLimit estimate(const mfem::Vector &mass, double safety) const {
    const auto *diagonal = checked_mass(mass, safety);
    long double maximum = 0;
    int controlling = -1;
    for (int i = 0; i < mass.Size(); ++i) {
      const long double row = rows_[i] / diagonal[i];
      if (row > maximum) {
        maximum = row;
        controlling = i;
      }
    }
    if (controlling == -1)
      return {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(), -1};
    const long double bound = 2 / std::sqrt(maximum);
    return {static_cast<double>(bound), static_cast<double>(safety * bound), controlling};
  }

  // Raise only the entries whose row estimates fall short of the target.
  // Both budgets must permit the whole change. The input mass is read-only.
  MassScaling scale_to(const mfem::Vector &mass, double target, double safety,
                      double max_added_fraction, double max_local_factor) const {
    const auto *diagonal = checked_mass(mass, safety);
    if (!(target > 0.) || !std::isfinite(target) || !(max_added_fraction >= 0.) ||
        !std::isfinite(max_added_fraction) || !(max_local_factor >= 1.) || !std::isfinite(max_local_factor))
      throw std::invalid_argument("Invalid explicit mass scaling target or budget");
    MassScaling result{mfem::Vector(mass.Size()), {}, 0., 0., 1., 0};
    auto *scaled = result.mass.HostWrite();
    const long double time = static_cast<long double>(target) / (2.L * safety);
    long double original = 0, added = 0;
    for (int i = 0; i < mass.Size(); ++i) {
      const long double required = rows_[i] * time * time;
      scaled[i] = diagonal[i];
      if (required > diagonal[i]) {
        double candidate = static_cast<double>(required);
        if (candidate < required)
          candidate = std::nextafter(candidate, std::numeric_limits<double>::infinity());
        const long double factor = static_cast<long double>(candidate) / diagonal[i];
        if (!std::isfinite(candidate) || factor > max_local_factor)
          throw std::runtime_error("Explicit mass scaling exceeds the local mass factor limit");
        scaled[i] = candidate;
        result.largest_factor = std::max(result.largest_factor, static_cast<double>(factor));
        ++result.scaled_dofs;
      }
      original += diagonal[i];
      added += static_cast<long double>(scaled[i]) - diagonal[i];
    }
    const long double fraction = added / original;
    if (!std::isfinite(static_cast<double>(added)) || fraction > max_added_fraction)
      throw std::runtime_error("Explicit mass scaling exceeds the total added mass budget");
    result.added_diagonal_mass = static_cast<double>(added);
    result.added_fraction = static_cast<double>(fraction);
    result.limit = estimate(result.mass, safety);
    return result;
  }

private:
  const mfem::real_t *checked_mass(const mfem::Vector &mass, double safety) const {
    if (static_cast<std::size_t>(mass.Size()) != rows_.size() || !(safety > 0. && safety < 1.))
      throw std::invalid_argument("Explicit estimate requires matching mass and safety in (0, 1)");
    const auto *values = mass.HostRead();
    for (int i = 0; i < mass.Size(); ++i)
      if (!(values[i] > 0.) || !std::isfinite(values[i]))
        throw std::invalid_argument("Explicit estimate requires positive finite lumped mass");
    return values;
  }

  std::vector<long double> rows_;
};

} // namespace transient
