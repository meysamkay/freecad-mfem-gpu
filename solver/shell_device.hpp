// SPDX-License-Identifier: MIT
#pragma once

#include "line_elements_device.hpp"

namespace shell_kinematics {

// Flat Tri6 (with director DOFs) and Tet10 (translations only) both have
// 30 local DOFs. The host supplies their maps to the common global vector.
struct ShellSolidElement {
  std::array<int, 30> dofs;
  mfem::DenseMatrix stiffness;
};

class ShellSolidOperator final : public mfem::Operator {
public:
  ShellSolidOperator(int dofs, const std::vector<ShellSolidElement> &elements) : Operator(dofs) {
    if (dofs <= 0 || elements.empty() || elements.size() > std::numeric_limits<int>::max() / 900)
      throw std::invalid_argument("Invalid shell/solid device operator size");
    const int count = static_cast<int>(elements.size());
    maps_.SetSize(30 * count);
    matrices_.SetSize(900 * count);
    auto *map = maps_.HostWrite();
    auto *matrix = matrices_.HostWrite();
    for (const auto &element : elements) {
      if (element.stiffness.Height() != 30 || element.stiffness.Width() != 30 ||
          element.stiffness.CheckFinite() != 0 ||
          std::any_of(element.dofs.begin(), element.dofs.end(), [dofs](int i) { return i < 0 || i >= dofs; }))
        throw std::invalid_argument("Invalid shell/solid element matrix or DOF map");
      map = std::copy(element.dofs.begin(), element.dofs.end(), map);
      matrix = std::copy_n(element.stiffness.Data(), 900, matrix);
    }
  }

  mfem::MemoryClass GetMemoryClass() const override { return mfem::Device::GetDeviceMemoryClass(); }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    if (x.Size() != Width() || y.Size() != Height() || &x == &y)
      throw std::invalid_argument("Shell/solid action requires distinct full-sized vectors");
    const auto *input = x.Read(), *matrix = matrices_.Read();
    auto *output = y.Write();
    if (input == output)
      throw std::invalid_argument("Shell/solid action requires distinct input and output buffers");
    const auto *maps = maps_.Read();
    mfem::forall(Height(), [=] MFEM_HOST_DEVICE(int i) { output[i] = 0; });
    mfem::forall(maps_.Size(), [=] MFEM_HOST_DEVICE(int row) {
      const int e = row / 30, i = row % 30;
      const auto *map = maps + 30 * e;
      const auto *K = matrix + 900 * e;
      mfem::real_t value = 0;
      for (int j = 0; j < 30; ++j)
        value += K[i + 30 * j] * input[map[j]];
      ::AtomicAdd(output[map[i]], value);
    });
  }

private:
  mfem::Array<int> maps_;
  mfem::Vector matrices_;
};

} // namespace shell_kinematics
