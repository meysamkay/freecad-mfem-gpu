// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <mfem.hpp>
#include <stdexcept>
#include <vector>

namespace nonlinear {

class IncrementState {
public:
  explicit IncrementState(int size) : committed_(size), trial_(size) {
    committed_.UseDevice(true);
    trial_.UseDevice(true);
    committed_ = 0.0;
  }

  int accepted_increments() const { return accepted_increments_; }
  double load_factor() const { return load_factor_; }
  const mfem::Vector &displacement() const { return committed_; }

  void restore(int accepted, double factor, const std::vector<mfem::real_t> &values) {
    if (values.size() != static_cast<std::size_t>(committed_.Size()))
      throw std::runtime_error("Checkpoint displacement size does not match the solver");
    std::copy(values.begin(), values.end(), committed_.HostWrite());
    accepted_increments_ = accepted;
    load_factor_ = factor;
  }

  // Solve keeps the operator cache at the converged trial when it returns normally.
  template <typename Operator, typename Solve>
  void advance(Operator &op, double factor, Solve solve) {
    trial_ = committed_;
    try {
      solve(trial_);
    } catch (...) {
      // The operator's deformation, stress and contact evaluation use its cached displacement.
      trial_ = committed_;
      op.cache(committed_);
      throw;
    }
    committed_.Swap(trial_);
    load_factor_ = factor;
    ++accepted_increments_;
  }

private:
  mfem::Vector committed_, trial_;
  int accepted_increments_ = 0;
  double load_factor_ = 0.0;
};

} // namespace nonlinear
