// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <mfem.hpp>
#include <stdexcept>
#include <vector>

namespace linear_solve {

// CPU smoothed aggregation for a finalized SPD elasticity matrix in XYZ nodal order.
// The input matrix must outlive the hierarchy. Call SetOperator after changing the matrix.
class SparseAmg final : public mfem::Solver {
public:
  void SetOperator(const mfem::Operator &op) override {
    const auto *matrix = dynamic_cast<const mfem::SparseMatrix *>(&op);
    if (!matrix || !matrix->Finalized() || matrix->Height() != matrix->Width() ||
        matrix->Height() == 0 || matrix->Height() % 3 != 0 ||
        mfem::Device::Allows(mfem::Backend::DEVICE_MASK))
      throw std::runtime_error("sparse AMG requires a CPU CSR matrix with three DOFs per node");
    root_ = std::make_unique<Level>(*matrix);
    height = width = matrix->Height();
  }

  void Mult(const mfem::Vector &rhs, mfem::Vector &x) const override {
    if (!root_ || rhs.Size() != width || x.Size() != height || &rhs == &x)
      throw std::runtime_error("sparse AMG requires distinct vectors of the operator size");
    root_->apply(rhs, x);
  }

  int levels() const {
    int count = 0;
    for (auto *level = root_.get(); level; level = level->next.get())
      ++count;
    return count;
  }

private:
  struct Level {
    explicit Level(const mfem::SparseMatrix &matrix) : a(matrix) {
      mfem::Vector diagonal(a.Height());
      a.GetDiag(diagonal);
      for (int i = 0; i < a.Height(); ++i)
        if (!(diagonal(i) > 0.0) || !std::isfinite(diagonal(i)))
          throw std::runtime_error("sparse AMG requires a finite positive diagonal");
      constexpr int coarse_limit = 96;
      if (a.Height() <= coarse_limit) {
        a.ToDenseMatrix(coarse_dense);
        inverse.Factor(coarse_dense);
        return;
      }
      prolongation = build_prolongation(diagonal);
      if (!prolongation)
        return;
      coarse_matrix.reset(mfem::RAP(*prolongation, a, *prolongation));
      next = std::make_unique<Level>(*coarse_matrix);
      residual.SetSize(a.Height());
      coarse_rhs.SetSize(coarse_matrix->Height());
      correction.SetSize(coarse_matrix->Height());
    }

    std::unique_ptr<mfem::SparseMatrix> build_prolongation(const mfem::Vector &diagonal) const {
      const auto *row = a.HostReadI();
      const auto *col = a.HostReadJ();
      const auto *value = a.HostReadData();
      const int nodes = a.Height() / 3;
      std::vector<int> aggregate(nodes, -1);
      int count = 0;
      for (int seed = 0; seed < nodes; ++seed) {
        if (aggregate[seed] >= 0)
          continue;
        aggregate[seed] = count++;
        std::map<int, double> strengths;
        for (int i = 3 * seed; i < 3 * seed + 3; ++i)
          for (int k = row[i]; k < row[i + 1]; ++k) {
            const int neighbor = col[k] / 3;
            if (aggregate[neighbor] < 0 && value[k] != 0.0)
              strengths[neighbor] += std::abs(value[k]);
          }
        std::vector<std::pair<double, int>> neighbors;
        for (const auto &[node, strength] : strengths)
          neighbors.emplace_back(-strength, node);
        std::sort(neighbors.begin(), neighbors.end());
        constexpr int max_neighbors = 7;
        for (int i = 0; i < std::min(max_neighbors, static_cast<int>(neighbors.size())); ++i)
          aggregate[neighbors[i].second] = aggregate[seed];
      }
      // Use symmetric smoothing alone when a level with many isolated nodes barely coarsens.
      if (count > nodes - nodes / 4)
        return nullptr;

      double spectral_bound = 1.0;
      for (int i = 0; i < a.Height(); ++i) {
        double row_sum = 0.0;
        for (int k = row[i]; k < row[i + 1]; ++k)
          row_sum += std::abs(value[k]);
        spectral_bound = std::max(spectral_bound, row_sum / diagonal(i));
      }
      // Smooth the three piecewise-constant displacement modes with one damped Jacobi step.
      const double damping = 0.8 / spectral_bound;
      auto p = std::make_unique<mfem::SparseMatrix>(a.Height(), 3 * count);
      for (int i = 0; i < a.Height(); ++i) {
        p->Add(i, 3 * aggregate[i / 3] + i % 3, 1.0);
        for (int k = row[i]; k < row[i + 1]; ++k) {
          const int j = col[k];
          p->Add(i, 3 * aggregate[j / 3] + j % 3, -(damping / diagonal(i)) * value[k]);
        }
      }
      p->Finalize();
      return p;
    }

    void apply(const mfem::Vector &rhs, mfem::Vector &x) const {
      if (inverse.Size()) {
        inverse.Mult(rhs, x);
        return;
      }
      x = 0.0;
      a.Gauss_Seidel_forw(rhs, x);
      if (next) {
        a.Mult(x, residual);
        residual.Neg();
        residual += rhs;
        prolongation->MultTranspose(residual, coarse_rhs);
        next->apply(coarse_rhs, correction);
        prolongation->AddMult(correction, x);
      }
      a.Gauss_Seidel_back(rhs, x);
    }

    const mfem::SparseMatrix &a;
    mfem::DenseMatrix coarse_dense;
    mfem::DenseMatrixInverse inverse{true};
    std::unique_ptr<mfem::SparseMatrix> prolongation, coarse_matrix;
    std::unique_ptr<Level> next;
    mutable mfem::Vector residual, coarse_rhs, correction;
  };

  std::unique_ptr<Level> root_;
};

} // namespace linear_solve
