// SPDX-License-Identifier: MIT
#pragma once

#include "job_reader.hpp"
#include "hex27.hpp"

namespace tet10 {

// Connectivity [element][slot], coordinates [node][xyz], reference gradients [q][slot][rst].
// Weights and gradients share the MFEM volume rule and are stored once for the whole mesh.
template <int N> struct VolumeDeviceData {
  mfem::Array<int> connectivity;
  mfem::Vector coordinates, weights, reference_gradients;

  explicit VolumeDeviceData(const job_reader::Job &job) {
    static_assert(N == 8 || N == 10 || N == 27);
    const auto &nodes = job.input.at("nodes");
    constexpr auto size_limit = std::numeric_limits<int>::max();
    constexpr auto type = N == 27  ? job_reader::ElementType::hex27
                          : N == 8 ? job_reader::ElementType::hex8
                                   : job_reader::ElementType::tet10;
    if (job.element_type != type || job.elements.size() > size_limit / N ||
        nodes.size() > size_limit / 3)
      throw std::runtime_error("element type or mesh size is unsupported by this device operator");

    connectivity.SetSize(static_cast<int>(N * job.elements.size()));
    coordinates.SetSize(static_cast<int>(3 * nodes.size()));
    auto *indices = connectivity.HostWrite();
    auto *xyz = coordinates.HostWrite();
    for (std::size_t e = 0; e < job.elements.size(); ++e)
      for (int i = 0; i < N; ++i)
        indices[N * e + i] = job.elements[e].nodes[i].get<int>();
    for (std::size_t n = 0; n < nodes.size(); ++n) {
      const auto &point = nodes[n];
      if (!point.is_array() || point.size() != 3)
        throw std::runtime_error("device mesh node must have three coordinates");
      for (int d = 0; d < 3; ++d) {
        if (!point[d].is_number() || !std::isfinite(point[d].get<double>()))
          throw std::runtime_error("device mesh coordinates must be finite numbers");
        xyz[3 * n + d] = point[d].get<double>();
      }
    }

    const auto &rule = N == 27  ? hex27::volume_rule()
                       : N == 8 ? hex8::volume_rule()
                                : volume_rule();
    weights.SetSize(rule.GetNPoints());
    reference_gradients.SetSize(3 * N * rule.GetNPoints());
    auto *w = weights.HostWrite();
    auto *gradients = reference_gradients.HostWrite();
    for (int q = 0; q < rule.GetNPoints(); ++q) {
      const auto &point = rule.IntPoint(q);
      const auto reference = [&] {
        if constexpr (N == 27)
          return hex27::evaluate_basis({point.x, point.y, point.z}).reference_gradients;
        else if constexpr (N == 8)
          return hex8::evaluate_basis({point.x, point.y, point.z}).reference_gradients;
        else
          return evaluate_basis(point.x, point.y, point.z).reference_gradients;
      }();
      w[q] = point.weight;
      for (int i = 0; i < N; ++i)
        for (int d = 0; d < 3; ++d)
          gradients[3 * N * q + 3 * i + d] = reference[i][d];
    }
  }

  int element_count() const { return connectivity.Size() / N; }
  int quadrature_count() const { return weights.Size(); }
};

using DeviceData = VolumeDeviceData<10>;

// Columns of J are contiguous. The gradient pointer is advanced to the requested quadrature row.
template <int N = 10>
MFEM_HOST_DEVICE inline mfem::real_t packed_jacobian(const int *cell, const mfem::real_t *xyz,
                                                     const mfem::real_t *gradients,
                                                     mfem::real_t *jacobian) {
  for (int i = 0; i < 9; ++i)
    jacobian[i] = 0.0;
  for (int i = 1; i < N; ++i)
    for (int d = 0; d < 3; ++d)
      for (int c = 0; c < 3; ++c)
        jacobian[3 * d + c] += (xyz[3 * cell[i] + c] - xyz[3 * cell[0] + c]) * gradients[3 * i + d];
  const auto *a = jacobian;
  const auto *b = jacobian + 3;
  const auto *c = jacobian + 6;
  return a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) +
         a[2] * (b[0] * c[1] - b[1] * c[0]);
}

} // namespace tet10
