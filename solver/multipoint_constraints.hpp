// SPDX-License-Identifier: MIT
#pragma once

#include "line_elements.hpp"

#include <utility>
#include <vector>

namespace multipoint_constraints {

struct Term {
  int dof;
  double coefficient;
};

// u[dependent] = value + sum(coefficient * u[dof]). With no terms this
// prescribes a single DOF. Each dependent DOF has exactly one equation.
struct Equation {
  int dependent;
  std::vector<Term> terms;
  double value = 0;
};

struct ReducedSystem {
  mfem::DenseMatrix stiffness;
  mfem::Vector load;
};

class Elimination {
public:
  Elimination(int dofs, std::vector<Equation> equations) : equations_(std::move(equations)) {
    if (dofs <= 0 || dofs > std::numeric_limits<int>::max() / dofs)
      throw std::invalid_argument("Unsupported size for dense multipoint elimination");
    std::vector<int> owner(dofs, -1);
    for (std::size_t i = 0; i < equations_.size(); ++i) {
      const auto &eq = equations_[i];
      if (eq.dependent < 0 || eq.dependent >= dofs || !std::isfinite(eq.value))
        throw std::invalid_argument("Invalid dependent DOF or prescribed value");
      if (owner[eq.dependent] >= 0)
        throw std::invalid_argument("Duplicate dependent DOF");
      owner[eq.dependent] = static_cast<int>(i);
      for (const auto &term : eq.terms)
        if (term.dof < 0 || term.dof >= dofs || !std::isfinite(term.coefficient))
          throw std::invalid_argument("Invalid multipoint term");
    }

    for (int dof = 0; dof < dofs; ++dof)
      if (owner[dof] < 0)
        free_.push_back(dof);
    basis_.SetSize(dofs, static_cast<int>(free_.size()));
    offset_.SetSize(dofs);
    basis_ = 0.;
    offset_ = 0.;
    for (std::size_t j = 0; j < free_.size(); ++j)
      basis_(free_[j], j) = 1.;

    enum class Visit { pending, active, done };
    std::vector<Visit> visits(equations_.size(), Visit::pending);
    const auto resolve = [&](const auto &self, int i) -> void {
      if (visits[i] == Visit::done)
        return;
      if (visits[i] == Visit::active)
        throw std::invalid_argument("Cyclic multipoint constraints");
      visits[i] = Visit::active;
      const auto &eq = equations_[i];
      offset_[eq.dependent] = eq.value;
      for (const auto &term : eq.terms) {
        if (term.coefficient == 0)
          continue;
        if (owner[term.dof] >= 0)
          self(self, owner[term.dof]);
        offset_[eq.dependent] += term.coefficient * offset_[term.dof];
        for (int j = 0; j < basis_.Width(); ++j)
          basis_(eq.dependent, j) += term.coefficient * basis_(term.dof, j);
      }
      visits[i] = Visit::done;
      order_.push_back(i);
    };
    for (std::size_t i = 0; i < equations_.size(); ++i)
      resolve(resolve, static_cast<int>(i));
    if (basis_.CheckFinite() != 0 || offset_.CheckFinite() != 0)
      throw std::invalid_argument("Expanded multipoint constraints are out of range");
  }

  const std::vector<int> &free_dofs() const { return free_; }
  const mfem::DenseMatrix &basis() const { return basis_; }
  const mfem::Vector &offset() const { return offset_; }

  // u = T q + u0. The reduced stiffness and load are T^T K T and T^T (f - K u0).
  ReducedSystem reduce(const mfem::DenseMatrix &stiffness, const mfem::Vector &load) const {
    const int n = offset_.Size(), m = basis_.Width();
    if (stiffness.Height() != n || stiffness.Width() != n || load.Size() != n)
      throw std::invalid_argument("Multipoint elimination requires a matching stiffness and load");
    ReducedSystem system{mfem::DenseMatrix(m), mfem::Vector(m)};
    if (m != 0) {
      mfem::DenseMatrix work(n, m);
      mfem::Mult(stiffness, basis_, work);
      mfem::MultAtB(basis_, work, system.stiffness);
      mfem::Vector adjusted(n);
      stiffness.Mult(offset_, adjusted);
      adjusted -= load;
      adjusted.Neg();
      basis_.MultTranspose(adjusted, system.load);
    }
    return system;
  }

  mfem::Vector expand(const mfem::Vector &reduced) const {
    if (reduced.Size() != basis_.Width())
      throw std::invalid_argument("Multipoint expansion requires the reduced DOF count");
    mfem::Vector result(offset_);
    if (reduced.Size() != 0)
      basis_.AddMult(reduced, result);
    return result;
  }

  // Returns the reaction for each original equation in input order. Its
  // contribution to K u - f is +reaction on the dependent DOF and
  // -coefficient*reaction on each source DOF.
  mfem::Vector reactions(const mfem::Vector &residual) const {
    if (residual.Size() != offset_.Size())
      throw std::invalid_argument("Multipoint reactions require the full residual");
    mfem::Vector work(residual), result(static_cast<int>(equations_.size()));
    auto *values = work.HostReadWrite();
    for (auto row = order_.rbegin(); row != order_.rend(); ++row) {
      const auto &eq = equations_[*row];
      const double reaction = values[eq.dependent];
      result[*row] = reaction;
      for (const auto &term : eq.terms)
        if (term.coefficient != 0)
          values[term.dof] += term.coefficient * reaction;
    }
    return result;
  }

private:
  std::vector<Equation> equations_;
  std::vector<int> free_, order_;
  mfem::DenseMatrix basis_;
  mfem::Vector offset_;
};

// Linearized rigid offset, using the line-element order of translations,
// then rotations at each node. r points from the master to the dependent node.
inline std::array<Equation, 6> rigid_link(int master, int dependent, const line_elements::Vector &r) {
  constexpr int last = std::numeric_limits<int>::max() - 5;
  if (master < 0 || dependent < 0 || master > last || dependent > last || std::abs(master - dependent) < 6 ||
      !std::isfinite(r[0]) || !std::isfinite(r[1]) || !std::isfinite(r[2]))
    throw std::invalid_argument("Rigid link requires disjoint node DOFs and a finite offset");
  std::array<Equation, 6> equations;
  for (int i = 0; i < 6; ++i)
    equations[i] = {dependent + i, {{master + i, 1}}};
  for (int i = 0; i < 3; ++i) {
    const int j = (i + 1) % 3, k = (i + 2) % 3;
    if (r[k] != 0)
      equations[i].terms.push_back({master + 3 + j, r[k]});
    if (r[j] != 0)
      equations[i].terms.push_back({master + 3 + k, -r[j]});
  }
  return equations;
}

} // namespace multipoint_constraints
