// SPDX-License-Identifier: MIT
#pragma once

#include "contact_mortar.hpp"

#include <memory>

namespace contact_search {

// The assembled coupling must outlive the action and remain fixed. Setup
// builds a host CSR transpose once. MFEM then runs both products on its
// configured backend and manages the vector and CSR transfers.
class MortarContactAction {
public:
  explicit MortarContactAction(MortarNormalCoupling &coupling)
      : coupling_(coupling), transpose_(mfem::Transpose(coupling.gap_action)) {
    coupling_.gap_action.UseGPUSparse(false);
    transpose_->UseGPUSparse(false);
    coupling_.initial_gap.UseDevice(true);
  }

  void apply(const mfem::Vector &displacement, const mfem::Vector &pressure,
             mfem::Vector &weak_gap, mfem::Vector &physical_force) const {
    coupling_.gap_action.Mult(displacement, weak_gap);
    weak_gap += coupling_.initial_gap;
    transpose_->Mult(pressure, physical_force);
  }

  const mfem::SparseMatrix &force_action() const { return *transpose_; }

private:
  MortarNormalCoupling &coupling_;
  std::unique_ptr<mfem::SparseMatrix> transpose_;
};

} // namespace contact_search
