// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_mixed.hpp"

namespace tet10::mixed {

// Host-assembled mixed tangent with MFEM device CSR actions for every block.
// Construct after essential rows and columns have been eliminated. The tangent must outlive
// this view and remain unchanged so the explicit transpose stays valid.
class DeviceBlockTangent final : public mfem::BlockOperator {
public:
  explicit DeviceBlockTangent(Tangent &tangent)
      : mfem::BlockOperator(tangent.offsets()), transpose_(mfem::Transpose(tangent.divergence)) {
    for (auto *matrix :
         {&tangent.displacement, &tangent.divergence, &tangent.pressure, transpose_.get()})
      matrix->UseGPUSparse(false); // Use MFEM's device CSR kernel.
    SetDiagonalBlock(0, &tangent.displacement);
    SetBlock(1, 0, &tangent.divergence);
    SetBlock(0, 1, transpose_.get());
    SetDiagonalBlock(1, &tangent.pressure);
  }

  mfem::MemoryClass GetMemoryClass() const override {
    return mfem::Device::GetDeviceMemoryClass();
  }

private:
  std::unique_ptr<mfem::SparseMatrix> transpose_;
};

// A fixed Chebyshev inverse of the SPD displacement block pairs with the positive pressure
// mass diagonal of the assembled tangent. Application stays on the configured MFEM backend.
class DeviceBlockPreconditioner final : public mfem::Solver {
public:
  explicit DeviceBlockPreconditioner(const Tangent &tangent)
      : mfem::Solver(tangent.displacement.Height() + tangent.pressure.Height()),
        offsets_(tangent.offsets()), diagonal_(tangent.displacement.Height()), blocks_(offsets_) {
    const auto &matrix = tangent.displacement;
    const auto *rows = matrix.HostReadI();
    const auto *columns = matrix.HostReadJ();
    const auto *values = matrix.HostReadData();
    auto *diagonal = diagonal_.HostWrite();
    double bound = 1.0;
    for (int i = 0; i < matrix.Height(); ++i) {
      double row_sum = 0.0;
      diagonal[i] = 0.0;
      for (int k = rows[i]; k < rows[i + 1]; ++k) {
        row_sum += std::abs(values[k]);
        if (columns[k] == i)
          diagonal[i] = values[k];
      }
      if (!(diagonal[i] > 0.0) || !std::isfinite(row_sum / diagonal[i]))
        throw std::runtime_error("mixed device preconditioner requires positive displacement diagonal");
      bound = std::max(bound, row_sum / diagonal[i]);
    }
    const auto *pressure = tangent.schur_diagonal.HostRead();
    for (int i = 0; i < tangent.schur_diagonal.Size(); ++i)
      if (!(pressure[i] > 0.0) || !std::isfinite(pressure[i]))
        throw std::runtime_error("mixed device preconditioner requires positive pressure diagonal");
    displacement_.emplace(matrix, diagonal_, no_overrides_, 5, bound);
    pressure_.emplace(tangent.schur_diagonal, no_overrides_);
    blocks_.SetDiagonalBlock(0, &*displacement_);
    blocks_.SetDiagonalBlock(1, &*pressure_);
  }

  void Mult(const mfem::Vector &rhs, mfem::Vector &x) const override { blocks_.Mult(rhs, x); }

  void SetOperator(const mfem::Operator &op) override {
    if (op.Height() != Height() || op.Width() != Width())
      throw std::runtime_error("mixed device operator and preconditioner sizes differ");
  }

private:
  mfem::Array<int> offsets_, no_overrides_;
  mfem::Vector diagonal_;
  std::optional<mfem::OperatorChebyshevSmoother> displacement_;
  std::optional<mfem::OperatorJacobiSmoother> pressure_;
  mfem::BlockDiagonalPreconditioner blocks_;
};

} // namespace tet10::mixed
