// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_assembly.hpp"
#include "tet10_device_data.hpp"

#include <general/forall.hpp>

namespace tet10 {

namespace detail {

template <int N>
MFEM_HOST_DEVICE inline mfem::real_t
packed_physical_gradients(const int *cell, const mfem::real_t *xyz, const mfem::real_t *ref,
                          mfem::real_t (&gradients)[N][3]) {
  using mfem::real_t;
  real_t jacobian[9], inverse_transpose[3][3];
  const real_t det = packed_jacobian<N>(cell, xyz, ref, jacobian);
  for (int k = 0; k < 3; ++k) {
    const auto *a = jacobian + 3 * ((k + 1) % 3);
    const auto *b = jacobian + 3 * ((k + 2) % 3);
    for (int d = 0; d < 3; ++d) {
      const int i = (d + 1) % 3, j = (d + 2) % 3;
      inverse_transpose[k][d] = (a[i] * b[j] - a[j] * b[i]) / det;
    }
  }
  for (int a = 0; a < N; ++a)
    for (int d = 0; d < 3; ++d) {
      gradients[a][d] = 0.0;
      for (int k = 0; k < 3; ++k)
        gradients[a][d] += inverse_transpose[k][d] * ref[3 * a + k];
    }
  return det;
}

MFEM_HOST_DEVICE inline void packed_stress(const mfem::real_t *law, const mfem::real_t (&du)[3][3],
                                           mfem::real_t (&stress)[3][3]) {
  const mfem::real_t strain[6] = {
      du[0][0], du[1][1], du[2][2], du[0][1] + du[1][0], du[0][2] + du[2][0], du[1][2] + du[2][1]};
  mfem::real_t values[6] = {};
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      values[i] += law[6 * i + j] * strain[j];
  stress[0][0] = values[0];
  stress[1][1] = values[1];
  stress[2][2] = values[2];
  stress[0][1] = stress[1][0] = values[3];
  stress[0][2] = stress[2][0] = values[4];
  stress[1][2] = stress[2][1] = values[5];
}

} // namespace detail

// The linear residual and tangent have the same action. Vectors use node-major order.
template <int N> class VolumeDeviceResidual : public mfem::Operator {
public:
  explicit VolumeDeviceResidual(const job_reader::Job &job)
      : mfem::Operator(dof_count(job)), data_(job) {
    general_law_ = std::any_of(
        job.elements.begin(), job.elements.end(), [&](const job_reader::Element &element) {
          return !job.region_materials.at(element.region.get<int>()).isotropic();
        });
    const int stride = general_law_ ? 36 : 2;
    if (data_.element_count() > std::numeric_limits<int>::max() / stride)
      throw std::runtime_error("device material buffer is too large");
    material_.SetSize(stride * data_.element_count());
    auto *parameters = material_.HostWrite();
    for (int e = 0; e < data_.element_count(); ++e) {
      const auto &element = job.elements[e];
      const auto nodes = element_coordinates<N>(job, element);
      if constexpr (N == 27)
        hex27::validate_geometry(nodes);
      else if constexpr (N == 8)
        hex8::validate_geometry(nodes);
      else
        validate_geometry(nodes);
      const auto &material = job.region_materials.at(element.region.get<int>());
      if (general_law_) {
        const auto stiffness = material.stiffness();
        for (int i = 0; i < 6; ++i)
          for (int j = 0; j < 6; ++j)
            parameters[36 * e + 6 * i + j] = stiffness[i][j];
      } else {
        parameters[2 * e] = material.isotropic()->shear_modulus();
        parameters[2 * e + 1] = material.isotropic()->first_lame_parameter();
      }
    }
  }

  mfem::MemoryClass GetMemoryClass() const override { return mfem::Device::GetDeviceMemoryClass(); }

  // Persistent packed arrays only. Excludes constraints, solve vectors and allocator overhead.
  std::size_t packed_bytes() const {
    return sizeof(int) * data_.connectivity.Size() +
           sizeof(mfem::real_t) * (std::size_t(data_.coordinates.Size()) + data_.weights.Size() +
                                   data_.reference_gradients.Size() + material_.Size());
  }

  void Mult(const mfem::Vector &displacement, mfem::Vector &residual) const override {
    if (displacement.Size() != Width() || residual.Size() != Height() || &displacement == &residual)
      throw std::runtime_error(
          "device residual requires distinct input and output of the mesh DOF size");
    const auto *u = displacement.Read();
    auto *result = residual.Write();
    const auto *cells = data_.connectivity.Read();
    const auto *xyz = data_.coordinates.Read();
    const auto *weights = data_.weights.Read();
    const auto *reference = data_.reference_gradients.Read();
    const auto *material = material_.Read();
    const int nq = data_.quadrature_count();
    const bool general_law = general_law_;

    mfem::forall(Height(), [=] MFEM_HOST_DEVICE(int i) { result[i] = 0.0; });
    mfem::forall(data_.element_count(), [=] MFEM_HOST_DEVICE(int e) {
      using mfem::real_t;
      const auto *cell = cells + N * e;
      const auto *law = material + (general_law ? 36 : 2) * e;
      real_t offsets[N][3] = {}, forces[N][3] = {};
      for (int a = 1; a < N; ++a)
        for (int d = 0; d < 3; ++d)
          offsets[a][d] = u[3 * cell[a] + d] - u[3 * cell[0] + d];

      for (int q = 0; q < nq; ++q) {
        real_t gradients[N][3], du[3][3] = {};
        const real_t det =
            detail::packed_physical_gradients(cell, xyz, reference + 3 * N * q, gradients);
        for (int a = 0; a < N; ++a)
          for (int d = 0; d < 3; ++d)
            for (int k = 0; k < 3; ++k)
              du[d][k] += offsets[a][d] * gradients[a][k];

        const real_t weight = weights[q] * det;
        if (general_law) {
          real_t stress[3][3];
          detail::packed_stress(law, du, stress);
          for (int a = 0; a < N; ++a)
            for (int d = 0; d < 3; ++d)
              for (int k = 0; k < 3; ++k)
                forces[a][d] += weight * stress[d][k] * gradients[a][k];
        } else {
          const real_t pressure = law[1] * (du[0][0] + du[1][1] + du[2][2]);
          for (int a = 0; a < N; ++a)
            for (int d = 0; d < 3; ++d) {
              real_t force = pressure * gradients[a][d];
              for (int k = 0; k < 3; ++k)
                force += law[0] * (du[d][k] + du[k][d]) * gradients[a][k];
              forces[a][d] += weight * force;
            }
        }
      }
      for (int a = 0; a < N; ++a)
        for (int d = 0; d < 3; ++d)
          ::AtomicAdd(result[3 * cell[a] + d], forces[a][d]);
    });
  }

  void MultTranspose(const mfem::Vector &x, mfem::Vector &y) const override { Mult(x, y); }

  void AssembleDiagonal(mfem::Vector &diagonal) const override {
    if (diagonal.Size() != Height())
      throw std::runtime_error("device diagonal requires the mesh DOF size");
    auto *result = diagonal.Write();
    const auto *cells = data_.connectivity.Read();
    const auto *xyz = data_.coordinates.Read();
    const auto *weights = data_.weights.Read();
    const auto *reference = data_.reference_gradients.Read();
    const auto *material = material_.Read();
    const int nq = data_.quadrature_count();
    const bool general_law = general_law_;
    mfem::forall(Height(), [=] MFEM_HOST_DEVICE(int i) { result[i] = 0.0; });
    mfem::forall(data_.element_count(), [=] MFEM_HOST_DEVICE(int e) {
      using mfem::real_t;
      const auto *cell = cells + N * e;
      const auto *law = material + (general_law ? 36 : 2) * e;
      real_t entries[N][3] = {};
      for (int q = 0; q < nq; ++q) {
        real_t gradients[N][3];
        const real_t det =
            detail::packed_physical_gradients(cell, xyz, reference + 3 * N * q, gradients);
        const real_t weight = weights[q] * det;
        for (int a = 0; a < N; ++a) {
          const auto *g = gradients[a];
          if (general_law) {
            for (int d = 0; d < 3; ++d) {
              real_t du[3][3] = {}, stress[3][3];
              for (int k = 0; k < 3; ++k)
                du[d][k] = g[k];
              detail::packed_stress(law, du, stress);
              for (int k = 0; k < 3; ++k)
                entries[a][d] += weight * stress[d][k] * g[k];
            }
          } else {
            const real_t shear = law[0] * (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
            for (int d = 0; d < 3; ++d)
              entries[a][d] += weight * (shear + (law[0] + law[1]) * g[d] * g[d]);
          }
        }
      }
      for (int a = 0; a < N; ++a)
        for (int d = 0; d < 3; ++d)
          ::AtomicAdd(result[3 * cell[a] + d], entries[a][d]);
    });
  }

private:
  VolumeDeviceData<N> data_;
  mfem::Vector material_;
  bool general_law_;
};

using DeviceResidual = VolumeDeviceResidual<10>;

// Keep this data alive while MFEM's ConstrainedOperator references the essential DOF list.
struct DeviceConstraints {
  mfem::Array<int> dofs;
  mfem::Vector values;

  explicit DeviceConstraints(const job_reader::Job &job) : values(dof_count(job)) {
    const auto prescribed = prescribed_dofs(job);
    dofs.SetSize(static_cast<int>(prescribed.size()));
    auto *ids = dofs.HostWrite();
    auto *u = values.HostWrite();
    std::fill(u, u + values.Size(), 0.0);
    int i = 0;
    for (const auto &[dof, value] : prescribed) {
      ids[i++] = dof;
      u[dof] = value;
    }
    values.UseDevice(true);
  }
};

} // namespace tet10
