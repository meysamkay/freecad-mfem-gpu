// SPDX-License-Identifier: MIT
#pragma once

#include "increment_state.hpp"
#include "multipoint_constraints.hpp"

namespace bolt_pretension {

// Small-displacement axial bolt with a scalar tightening DOF (mm) in the
// global vector. Each end uses three consecutive translational DOFs. A
// positive tightening displacement shortens the effective free length.
class Bolt {
public:
  Bolt(int tail, int head, int adjustment, const line_elements::Vector &direction,
       double stiffness_N_per_mm)
      : adjustment_(adjustment), stiffness_(stiffness_N_per_mm) {
    const double length = std::hypot(direction[0], direction[1], direction[2]);
    constexpr int limit = std::numeric_limits<int>::max() - 3;
    if (tail < 0 || tail > limit || head < 0 || head > limit || std::abs(head - tail) < 3 ||
        adjustment < 0 || (adjustment >= tail && adjustment < tail + 3) ||
        (adjustment >= head && adjustment < head + 3) || !positive(length) || !positive(stiffness_))
      throw std::invalid_argument("Bolt requires distinct end and tightening DOFs, a finite axis and positive stiffness");
    for (int d = 0; d < 3; ++d) {
      const double axis = direction[d] / length;
      row_[d] = {tail + d, -axis};
      row_[3 + d] = {head + d, axis};
    }
    row_[6] = {adjustment, 1};
  }

  void add_stiffness(mfem::DenseMatrix &matrix) const {
    if (matrix.Height() != matrix.Width())
      throw std::invalid_argument("Bolt stiffness requires a square matrix");
    check_size(matrix.Height());
    for (const auto &a : row_)
      for (const auto &b : row_)
        matrix(a.dof, b.dof) += stiffness_ * a.coefficient * b.coefficient;
  }

  // During preload the tightening DOF is free and its conjugate load is
  // the requested tension. The adjustment load is omitted in locked steps.
  void add_preload(mfem::Vector &load, double target_N) const {
    check_size(load.Size());
    const double total = load.HostRead()[adjustment_] + target_N;
    if (!std::isfinite(target_N) || target_N < 0 || !std::isfinite(total))
      throw std::invalid_argument("Bolt preload must be a finite nonnegative force");
    load.HostReadWrite()[adjustment_] = total;
  }

  double tension_N(const mfem::Vector &displacement) const {
    check_size(displacement.Size());
    const auto *u = displacement.HostRead();
    double extension = 0;
    for (const auto &term : row_)
      extension += term.coefficient * u[term.dof];
    const double tension = stiffness_ * extension;
    if (!std::isfinite(tension))
      throw std::invalid_argument("Bolt tension is out of range");
    return tension;
  }

  // Capture once, at the end of the accepted preload step. Reuse the
  // returned equation unchanged through service increments and retries.
  multipoint_constraints::Equation lock(const nonlinear::IncrementState &state) const {
    check_size(state.displacement().Size());
    if (state.accepted_increments() <= 0)
      throw std::invalid_argument("Bolt tightening can be locked only after an accepted increment");
    const double adjustment = state.displacement().HostRead()[adjustment_];
    if (!std::isfinite(adjustment))
      throw std::invalid_argument("Accepted bolt tightening must be finite");
    return {adjustment_, {}, adjustment};
  }

private:
  static bool positive(double x) { return std::isfinite(x) && x > 0; }

  void check_size(int size) const {
    if (std::any_of(row_.begin(), row_.end(), [size](const auto &term) { return term.dof >= size; }))
      throw std::invalid_argument("Bolt DOF is outside the assembled system");
  }

  int adjustment_;
  double stiffness_;
  std::array<multipoint_constraints::Term, 7> row_;
};

} // namespace bolt_pretension
