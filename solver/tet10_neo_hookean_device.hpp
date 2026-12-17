// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_device_residual.hpp"
#include "tet10_neo_hookean.hpp"

namespace tet10::neo_hookean {
namespace device_detail {

enum class Action { residual, tangent, diagonal };

template <Action action>
inline void apply(const DeviceData &data, const mfem::Vector &material, const mfem::Vector &state,
                  const mfem::Vector *direction, mfem::Vector &output) {
  if (output.Size() != state.Size() ||
      (direction && (direction->Size() != state.Size() || direction == &output)))
    throw std::runtime_error(
        "Neo-Hookean device action requires distinct vectors of mesh DOF size");
  const auto *u = state.Read();
  const auto *du = direction ? direction->Read() : nullptr;
  auto *result = output.Write();
  const auto *cells = data.connectivity.Read();
  const auto *xyz = data.coordinates.Read();
  const auto *weights = data.weights.Read();
  const auto *reference = data.reference_gradients.Read();
  const auto *parameters = material.Read();
  const int nq = data.quadrature_count();

  mfem::forall(state.Size(), [=] MFEM_HOST_DEVICE(int i) { result[i] = 0.0; });
  // The smoother applies this operator many times per Newton step.
  // Distribute the integration points across the device and keep each thread's
  // storage independent of the number of quadrature points.
  if (data.element_count() > std::numeric_limits<int>::max() / nq)
    throw std::runtime_error("Tet10 quadrature exceeds the device index range");
  mfem::forall(data.element_count() * nq, [=] MFEM_HOST_DEVICE(int eq) {
    const int e = eq / nq, q = eq % nq;
    using mfem::real_t;
    const auto *cell = cells + 10 * e;
    const real_t mu = parameters[2 * e], lambda = parameters[2 * e + 1];
    real_t gradients[10][3];
    const real_t det = detail::packed_physical_gradients(cell, xyz, reference + 30 * q, gradients);
    const real_t weight = weights[q] * det;
    // Deformation gradient F and its directional derivative H, stored by column.
    real_t f[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, h[3][3] = {};
    for (int a = 1; a < 10; ++a)
      for (int c = 0; c < 3; ++c) {
        const real_t offset = u[3 * cell[a] + c] - u[3 * cell[0] + c];
        for (int d = 0; d < 3; ++d)
          f[d][c] += offset * gradients[a][d];
        if (action == Action::tangent) {
          const real_t increment = du[3 * cell[a] + c] - du[3 * cell[0] + c];
          for (int d = 0; d < 3; ++d)
            h[d][c] += increment * gradients[a][d];
        }
      }

    real_t b[3][3];
    for (int d = 0; d < 3; ++d) {
      const auto *left = f[(d + 1) % 3];
      const auto *right = f[(d + 2) % 3];
      for (int c = 0; c < 3; ++c) {
        const int i = (c + 1) % 3, j = (c + 2) % 3;
        b[d][c] = left[i] * right[j] - left[j] * right[i];
      }
    }
    const real_t j = f[0][0] * b[0][0] + f[0][1] * b[0][1] + f[0][2] * b[0][2];
    real_t log_j_slope = 0.0;
    for (int d = 0; d < 3; ++d)
      for (int c = 0; c < 3; ++c) {
        b[d][c] /= j; // B = inverse transpose of F.
        log_j_slope += b[d][c] * h[d][c];
      }
    const real_t pressure = lambda * ::log(j) - mu;
    if (action == Action::diagonal) {
      // The same-node tangent block is mu |g|^2 I + (lambda - pressure)
      // (B g)(B g)^T, with g the physical shape gradient and B = F^{-T}.
      for (int a = 0; a < 10; ++a) {
        const auto *g = gradients[a];
        const real_t shear = mu * (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        for (int c = 0; c < 3; ++c) {
          const real_t bg = b[0][c] * g[0] + b[1][c] * g[1] + b[2][c] * g[2];
          ::AtomicAdd(result[3 * cell[a] + c], weight * (shear + (lambda - pressure) * bg * bg));
        }
      }
    } else {
      real_t piola[3][3];
      for (int d = 0; d < 3; ++d)
        for (int c = 0; c < 3; ++c) {
          if (action == Action::tangent) {
            // dP = mu H + lambda (B:H) B - pressure B H^T B.
            real_t product = 0.0;
            for (int k = 0; k < 3; ++k)
              for (int i = 0; i < 3; ++i)
                product += b[k][c] * h[k][i] * b[d][i];
            piola[d][c] = mu * h[d][c] + lambda * log_j_slope * b[d][c] - pressure * product;
          } else {
            piola[d][c] = mu * f[d][c] + pressure * b[d][c];
          }
        }
      for (int a = 0; a < 10; ++a)
        for (int c = 0; c < 3; ++c) {
          real_t force = 0;
          for (int d = 0; d < 3; ++d)
            force += piola[d][c] * gradients[a][d];
          ::AtomicAdd(result[3 * cell[a] + c], weight * force);
        }
    }
  });
}

} // namespace device_detail

// Internal force and matrix-free tangent at a fixed, validated displacement.
// Loads and constraints are handled by the caller.
class DeviceOperator : public mfem::Operator {
public:
  explicit DeviceOperator(const job_reader::Job &job)
      : mfem::Operator(dof_count(job)), data_(job), state_(Width()) {
    material_.SetSize(2 * data_.element_count());
    auto *parameters = material_.HostWrite();
    for (int e = 0; e < data_.element_count(); ++e) {
      try {
        const auto &element = job.elements[e];
        const auto *material = job.region_materials.at(element.region.get<int>()).isotropic();
        if (!material)
          throw std::runtime_error(
              "Neo-Hookean device operator requires isotropic region coefficients");
        geometry_.push_back(element_coordinates(job, element));
        parameters[2 * e] = material->shear_modulus();
        parameters[2 * e + 1] = material->first_lame_parameter();
      } catch (const std::runtime_error &error) {
        throw std::runtime_error("elements[" + std::to_string(e) + "]: " + error.what());
      }
    }
  }

  DeviceOperator(const job_reader::Job &job, const mfem::Vector &displacement)
      : DeviceOperator(job) {
    Update(displacement);
  }

  double Update(const mfem::Vector &displacement) {
    if (displacement.Size() != Width())
      throw std::runtime_error("Neo-Hookean device displacement must match the mesh DOF size");
    const auto *u = displacement.HostRead();
    const auto *cells = data_.connectivity.HostRead();
    const auto &rule = volume_rule();
    double min_J = std::numeric_limits<double>::infinity();
    for (int e = 0; e < data_.element_count(); ++e) {
      ElementVector local;
      const auto *cell = cells + 10 * e;
      for (int a = 0; a < 10; ++a)
        for (int c = 0; c < 3; ++c)
          local[a][c] = u[3 * cell[a] + c];
      const auto &nodes = geometry_[e];
      try {
        validate_deformation(nodes, local);
        for (int q = 0; q < rule.GetNPoints(); ++q) {
          const auto [gradients, weight] = detail::elastic_point(nodes, rule.IntPoint(q));
          min_J = std::min(
              min_J, positive_deformation_determinant(deformation_gradient(local, gradients)));
        }
      } catch (const DeformationError &error) {
        throw DeformationError("elements[" + std::to_string(e) + "]: " + error.what());
      }
    }
    state_ = displacement;
    return min_J;
  }

  mfem::MemoryClass GetMemoryClass() const override { return mfem::Device::GetDeviceMemoryClass(); }

  void Residual(mfem::Vector &force) const {
    device_detail::apply<device_detail::Action::residual>(data_, material_, state_, nullptr, force);
    ++residual_calls;
  }

  void Mult(const mfem::Vector &direction, mfem::Vector &action) const override {
    device_detail::apply<device_detail::Action::tangent>(data_, material_, state_, &direction,
                                                         action);
    ++tangent_calls;
  }

  void AssembleDiagonal(mfem::Vector &diagonal) const override {
    device_detail::apply<device_detail::Action::diagonal>(data_, material_, state_, nullptr,
                                                          diagonal);
    ++diagonal_calls;
  }

  mutable std::size_t residual_calls = 0, tangent_calls = 0, diagonal_calls = 0;

private:
  DeviceData data_;
  mfem::Vector material_, state_;
  std::vector<Nodes> geometry_;
};

} // namespace tet10::neo_hookean
