// SPDX-License-Identifier: MIT
#pragma once

#include <mfem.hpp>
#include <general/forall.hpp>

#include <cmath>
#include <stdexcept>

namespace linear_buckling {

namespace detail {
struct CsrView {
  const int *offsets, *columns;
  const mfem::real_t *values;
};

inline CsrView csr_view(const mfem::SparseMatrix &matrix, double weight) {
  return weight ? CsrView{matrix.ReadI(), matrix.ReadJ(), matrix.ReadData()} : CsrView{};
}

inline void apply_rows(int size, CsrView K, CsrView G, double a, double b,
                       const mfem::real_t *input, mfem::real_t *output) {
  mfem::forall(size, [=] MFEM_HOST_DEVICE(int row) {
    mfem::real_t elastic = 0, geometric = 0;
    if (K.offsets)
      for (int j = K.offsets[row]; j < K.offsets[row + 1]; ++j)
        elastic += K.values[j] * input[K.columns[j]];
    if (G.offsets)
      for (int j = G.offsets[row]; j < G.offsets[row + 1]; ++j)
        geometric += G.values[j] * input[G.columns[j]];
    output[row] = a * elastic + b * geometric;
  });
}
} // namespace detail

// Host-assembled, constrained CSR matrices. The caller keeps both matrices
// alive. Only the operator action runs on the selected MFEM backend.
class StabilityPencil {
public:
  StabilityPencil(const mfem::SparseMatrix &elastic, const mfem::SparseMatrix &geometric)
      : K_(elastic), G_(geometric) {
    if (!K_.Finalized() || !G_.Finalized() || K_.Height() <= 0 || K_.Width() != K_.Height() ||
        G_.Height() != K_.Height() || G_.Width() != K_.Width())
      throw std::invalid_argument("Stability requires two matching, finalized square operators");
  }

  void elastic(const mfem::Vector &x, mfem::Vector &y) const { apply(1, 0, x, y); }
  void geometric(const mfem::Vector &x, mfem::Vector &y) const { apply(0, 1, x, y); }
  void tangent(double factor, const mfem::Vector &x, mfem::Vector &y) const {
    if (!std::isfinite(factor))
      throw std::invalid_argument("Stability load factor must be finite");
    apply(1, -factor, x, y);
  }

private:
  void apply(double a, double b, const mfem::Vector &x, mfem::Vector &y) const {
    if (x.Size() != K_.Width() || y.Size() != K_.Height() || &x == &y)
      throw std::invalid_argument("Stability action requires distinct full-sized vectors");
    const auto *input = x.Read();
    auto *output = y.Write();
    if (input == output)
      throw std::invalid_argument("Stability action requires distinct input and output buffers");
    detail::apply_rows(K_.Height(), detail::csr_view(K_, a), detail::csr_view(G_, b), a, b, input, output);
  }

  const mfem::SparseMatrix &K_, &G_;
};

} // namespace linear_buckling
