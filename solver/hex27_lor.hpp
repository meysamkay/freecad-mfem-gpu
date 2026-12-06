// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_assembly.hpp"

#include <memory>

namespace hex27 {

// Eight trilinear children per Hex27, sharing the original node and DOF numbering.
inline mfem::SparseMatrix assemble_lor(const job_reader::Job &job) {
  if (job.element_type != job_reader::ElementType::hex27)
    throw std::runtime_error("low-order refinement requires a Hex27 job");
  constexpr auto children = [] {
    int slots_by_coordinate[3][3][3] = {};
    for (int a = 0; a < 27; ++a)
      slots_by_coordinate[slots[a][0]][slots[a][1]][slots[a][2]] = a;
    std::array<std::array<int, 8>, 8> result{};
    for (int i = 0; i < 8; ++i)
      for (int a = 0; a < 8; ++a) {
        const auto &origin = hex8::reference_nodes[i];
        const auto &offset = hex8::reference_nodes[a];
        result[i][a] = slots_by_coordinate[static_cast<int>(origin[0] + offset[0])]
                                         [static_cast<int>(origin[1] + offset[1])]
                                         [static_cast<int>(origin[2] + offset[2])];
      }
    return result;
  }();

  mfem::SparseMatrix matrix(tet10::dof_count(job));
  mfem::Array<int> dofs(24);
  for (std::size_t e = 0; e < job.elements.size(); ++e) {
    const auto &element = job.elements[e];
    const auto nodes = tet10::element_coordinates<27>(job, element);
    const auto &material = job.region_materials.at(element.region.get<int>());
    for (const auto &child : children) {
      hex8::Nodes points;
      for (int a = 0; a < 8; ++a) {
        points[a] = nodes[child[a]];
        const int node = element.nodes[child[a]].get<int>();
        for (int d = 0; d < 3; ++d)
          dofs[3 * a + d] = 3 * node + d;
      }
      try {
        hex8::validate_geometry(points);
        matrix.AddSubMatrix(dofs, dofs, hex8::elastic_tangent(points, material), 0);
      } catch (const std::runtime_error &error) {
        throw std::runtime_error("low-order refinement of elements[" + std::to_string(e) +
                                 "]: " + error.what());
      }
    }
  }
  for (const auto &[dof, value] : tet10::prescribed_dofs(job)) {
    matrix.Set(dof, dof, 1.0);
    matrix.EliminateRowCol(dof);
  }
  matrix.Finalize();
  matrix.UseGPUSparse(false); // Use MFEM's device CSR kernel.
  return matrix;
}

// Fixed-degree Chebyshev approximate inverse of the constrained LOR matrix for outer PCG.
// The SPD matrix must outlive this preconditioner.
class LorChebyshev final : public mfem::Solver {
public:
  explicit LorChebyshev(const mfem::SparseMatrix &matrix)
      : mfem::Solver(matrix.Height()), diagonal_(height) {
    if (!matrix.Finalized() || matrix.Height() == 0 || matrix.Height() != matrix.Width())
      throw std::runtime_error("Hex27 LOR smoothing requires a finalized square stiffness matrix");
    const auto *row = matrix.HostReadI();
    const auto *columns = matrix.HostReadJ();
    const auto *values = matrix.HostReadData();
    auto *diagonal = diagonal_.HostWrite();
    double bound = 1.0;
    for (int i = 0; i < height; ++i) {
      diagonal[i] = 0.0;
      double row_sum = 0.0;
      for (int k = row[i]; k < row[i + 1]; ++k) {
        row_sum += std::abs(values[k]);
        if (columns[k] == i)
          diagonal[i] = values[k];
      }
      if (!(diagonal[i] > 0.0) || !std::isfinite(row_sum))
        throw std::runtime_error("invalid Hex27 LOR stiffness row " + std::to_string(i));
      bound = std::max(bound, row_sum / diagonal[i]);
    }
    if (!std::isfinite(bound))
      throw std::runtime_error("non-finite Hex27 LOR spectral bound");
    smoother_ = std::make_unique<mfem::OperatorChebyshevSmoother>(matrix, diagonal_, no_overrides_,
                                                                degree, bound);
  }

  void SetOperator(const mfem::Operator &op) override {
    // Krylov passes the high-order operator here. Keep the low-order matrix for smoothing.
    if (op.Height() != Height() || op.Width() != Width())
      throw std::runtime_error("Hex27 LOR and high-order DOF counts differ");
  }

  void Mult(const mfem::Vector &rhs, mfem::Vector &x) const override { smoother_->Mult(rhs, x); }

  // Diagonal, inverse diagonal, two smoother work vectors and polynomial coefficients.
  std::size_t vector_bytes() const {
    return (4 * std::size_t(Height()) + degree) * sizeof(mfem::real_t);
  }

private:
  static constexpr int degree = 5;
  mfem::Vector diagonal_;
  mfem::Array<int> no_overrides_; // The assembled diagonal already includes unit constraint rows.
  std::unique_ptr<mfem::OperatorChebyshevSmoother> smoother_;
};

} // namespace hex27
