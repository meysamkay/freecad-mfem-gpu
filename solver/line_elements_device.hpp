// SPDX-License-Identifier: MIT
#pragma once

#include "multipoint_constraints.hpp"

#include <general/forall.hpp>

#include <algorithm>

namespace line_elements::device {

struct Element {
  int first, second; // Node indices. Each node has six beam-order DOFs.
  mfem::DenseMatrix stiffness;
};

namespace detail {

inline void lift(int rows, int columns, const mfem::real_t *basis, const mfem::real_t *input,
                 const mfem::real_t *offset, mfem::real_t *output) {
  mfem::forall(rows, [=] MFEM_HOST_DEVICE(int i) {
    mfem::real_t value = offset ? offset[i] : 0;
    for (int j = 0; j < columns; ++j)
      value += basis[i + rows * j] * input[j];
    output[i] = value;
  });
}

inline void restrict_force(int rows, int columns, const mfem::real_t *basis,
                           const mfem::real_t *input, mfem::real_t *output) {
  mfem::forall(columns, [=] MFEM_HOST_DEVICE(int j) {
    mfem::real_t value = 0;
    for (int i = 0; i < rows; ++i)
      value += basis[i + rows * j] * input[i];
    output[j] = value;
  });
}

} // namespace detail

// Build beam and connector matrices on the host using the CPU references.
// The action gathers and scatters on the active MFEM backend.
class LineOperator final : public mfem::Operator {
public:
  LineOperator(int nodes, const std::vector<Element> &elements) : Operator(vector_size(nodes)) {
    if (elements.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / 144))
      throw std::invalid_argument("Line operator has too many elements");
    const int count = static_cast<int>(elements.size());
    connectivity_.SetSize(2 * count);
    stiffness_.SetSize(144 * count);
    auto *cells = connectivity_.HostWrite();
    auto *matrices = stiffness_.HostWrite();
    for (int e = 0; e < count; ++e) {
      const auto &entry = elements[e];
      if (entry.first < 0 || entry.first >= nodes || entry.second < 0 || entry.second >= nodes ||
          entry.first == entry.second || entry.stiffness.Height() != 12 || entry.stiffness.Width() != 12 ||
          entry.stiffness.CheckFinite() != 0)
        throw std::invalid_argument("Line operator requires valid node indices and finite 12x12 matrices");
      cells[2 * e] = entry.first;
      cells[2 * e + 1] = entry.second;
      std::copy_n(entry.stiffness.Data(), 144, matrices + 144 * e);
    }
  }

  mfem::MemoryClass GetMemoryClass() const override { return mfem::Device::GetDeviceMemoryClass(); }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    if (x.Size() != Width() || y.Size() != Height() || &x == &y)
      throw std::invalid_argument("Line operator requires distinct full-sized vectors");
    const auto *input = x.Read();
    auto *output = y.Write();
    if (input == output)
      throw std::invalid_argument("Line action requires distinct input and output buffers");
    mfem::forall(Height(), [=] MFEM_HOST_DEVICE(int i) { output[i] = 0; });
    const int count = connectivity_.Size() / 2;
    if (count == 0)
      return;
    const auto *cells = connectivity_.Read();
    const auto *matrices = stiffness_.Read();
    mfem::forall(count, [=] MFEM_HOST_DEVICE(int e) {
      const int start[] = {6 * cells[2 * e], 6 * cells[2 * e + 1]};
      const auto *matrix = matrices + 144 * e;
      mfem::real_t local[12];
      for (int j = 0; j < 12; ++j)
        local[j] = input[start[j / 6] + j % 6];
      for (int i = 0; i < 12; ++i) {
        mfem::real_t value = 0;
        for (int j = 0; j < 12; ++j)
          value += matrix[i + 12 * j] * local[j];
        ::AtomicAdd(output[start[i / 6] + i % 6], value);
      }
    });
  }

private:
  static int vector_size(int nodes) {
    if (nodes <= 0 || nodes > std::numeric_limits<int>::max() / 6)
      throw std::invalid_argument("Invalid line operator node count");
    return 6 * nodes;
  }

  mfem::Array<int> connectivity_;
  mfem::Vector stiffness_;
};

// Device action T^T K T using the CPU-validated affine elimination map.
// All iterative vector operations use the device. Reaction interpretation
// from K u - f uses the original CPU equation graph.
class ReducedOperator final : public mfem::Operator {
public:
  ReducedOperator(const mfem::Operator &full, const multipoint_constraints::Elimination &constraints)
      : Operator(constraints.basis().Width()), full_(full), offset_(constraints.offset()),
        full_state_(full.Width()), full_force_(full.Height()) {
    const auto &basis = constraints.basis();
    if (basis.Height() != full.Width() || full.Height() != full.Width())
      throw std::invalid_argument("Device reduction requires a square action and matching elimination map");
    basis_.SetSize(basis.Height() * basis.Width());
    if (Width() != 0)
      std::copy_n(basis.Data(), basis_.Size(), basis_.HostWrite());
  }

  mfem::MemoryClass GetMemoryClass() const override { return mfem::Device::GetDeviceMemoryClass(); }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    if (x.Size() != Width() || y.Size() != Height())
      throw std::invalid_argument("Reduced line action requires matching reduced vectors");
    if (Width() == 0)
      return;
    lift(x, full_state_, false);
    full_.Mult(full_state_, full_force_);
    restrict_force(full_force_, y);
  }

  void reduce_load(const mfem::Vector &load, mfem::Vector &reduced) const {
    if (load.Size() != full_.Height() || reduced.Size() != Height())
      throw std::invalid_argument("Reduced line load requires matching full and reduced vectors");
    if (Height() == 0)
      return;
    full_.Mult(offset_, full_force_);
    const auto *force = load.Read();
    auto *result = full_force_.ReadWrite();
    mfem::forall(load.Size(), [=] MFEM_HOST_DEVICE(int i) { result[i] = force[i] - result[i]; });
    restrict_force(full_force_, reduced);
  }

  void expand(const mfem::Vector &x, mfem::Vector &u) const {
    if (x.Size() != Width() || u.Size() != full_.Width())
      throw std::invalid_argument("Line expansion requires matching reduced and full vectors");
    lift(x, u, true);
  }

private:
  void lift(const mfem::Vector &x, mfem::Vector &y, bool affine) const {
    const int rows = full_.Width(), columns = Width();
    const auto *basis = columns ? basis_.Read() : nullptr;
    const auto *input = columns ? x.Read() : nullptr;
    const auto *offset = affine ? offset_.Read() : nullptr;
    auto *output = y.Write();
    detail::lift(rows, columns, basis, input, offset, output);
  }

  void restrict_force(const mfem::Vector &x, mfem::Vector &y) const {
    const int rows = full_.Height();
    const auto *basis = basis_.Read();
    const auto *input = x.Read();
    auto *output = y.Write();
    detail::restrict_force(rows, Height(), basis, input, output);
  }

  const mfem::Operator &full_;
  mfem::Vector basis_, offset_;
  mutable mfem::Vector full_state_, full_force_;
};

} // namespace line_elements::device
