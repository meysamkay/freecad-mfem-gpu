// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_assembly.hpp"
#include "thermal_tet10.hpp"

#include <memory>

namespace thermoelastic {

constexpr double joule_per_N_mm = 1e-3;

struct State {
  mfem::Vector u, theta;
  explicit State(int nodes) : u(3 * nodes), theta(nodes) {
    u = 0.;
    theta = 0.;
  }
};

class Blocks {
public:
  Blocks(const job_reader::Job &job, double alpha, double conductivity, double capacity,
         double reference, double dt)
      : reference(reference), dt(dt), K(tet10::assemble_tangent(job)),
        G(K.Height(), K.Height() / 3), C(G.Width()), L(G.Width()) {
    for (const auto &cell : job.elements) {
      const auto geometry = tet10::element_coordinates(job, cell);
      const auto &material = job.region_materials.at(cell.region.get<int>());
      if (!material.isotropic())
        throw std::invalid_argument("Coupled thermoelasticity requires isotropic elasticity");
      const double thermal_stress = material.stress({alpha, alpha, alpha, 0., 0., 0.})[0];
      const auto operators = thermal::conduction_capacity(geometry, conductivity, capacity);
      const auto nodes = cell.nodes.get<std::array<int, 10>>();
      for (int i = 0; i < 10; ++i)
        for (int j = 0; j < 10; ++j) {
          C.Add(nodes[i], nodes[j], operators.capacity_J_per_K(i, j));
          L.Add(nodes[i], nodes[j], operators.conduction_W_per_K(i, j));
        }
      const auto &rule = tet10::volume_rule();
      for (int q = 0; q < rule.GetNPoints(); ++q) {
        const auto &point = rule.IntPoint(q);
        const auto basis = tet10::evaluate_basis(point.x, point.y, point.z);
        const auto [gradients, weight] = tet10::detail::elastic_point(geometry, point);
        for (int i = 0; i < 10; ++i)
          for (int j = 0; j < 10; ++j)
            for (int d = 0; d < 3; ++d)
              G.Add(3 * nodes[i] + d, nodes[j],
                    weight * thermal_stress * (gradients[i][d] * basis.values[j]));
      }
    }
    for (auto *matrix : {&G, &C, &L}) {
      matrix->Finalize(0);
      if (matrix->CheckFinite() != 0)
        throw std::runtime_error("Thermoelastic block coefficients are out of range");
    }
    GT.reset(mfem::Transpose(G));
  }

  // Finite-element equations in N and W. The reciprocal heat term uses
  // the same coupling matrix and converts mechanical work to joules.
  State residual(const State &state, const State &old, const State &loads, bool device) const {
    State out(G.Width());
    out.u.UseDevice(device);
    out.theta.UseDevice(device);
    K.Mult(state.u, out.u);
    G.AddMult(state.theta, out.u, -1.);
    out.u -= loads.u;
    L.Mult(state.theta, out.theta);
    State delta(state);
    delta.u.UseDevice(device);
    delta.theta.UseDevice(device);
    delta.u -= old.u;
    delta.theta -= old.theta;
    C.AddMult(delta.theta, out.theta, 1. / dt);
    GT->AddMult(delta.u, out.theta, joule_per_N_mm * reference / dt);
    out.theta -= loads.theta;
    return out;
  }

  mfem::SparseMatrix tangent() const {
    const int nu = G.Height();
    mfem::SparseMatrix result(nu + G.Width());
    const auto copy = [&](const mfem::SparseMatrix &matrix, int row, int col, double scale) {
      const int *ptr = matrix.HostReadI(), *index = matrix.HostReadJ();
      const auto *values = matrix.HostReadData();
      for (int i = 0; i < matrix.Height(); ++i)
        for (int j = ptr[i]; j < ptr[i + 1]; ++j)
          result.Add(row + i, col + index[j], scale * values[j]);
    };
    copy(K, 0, 0, 1.);
    copy(G, 0, nu, -1.);
    copy(*GT, nu, 0, joule_per_N_mm * reference / dt);
    copy(C, nu, nu, 1. / dt);
    copy(L, nu, nu, 1.);
    return result;
  }

  struct Energy {
    double elastic_J, thermal_J, conductive_loss_J;
    double stored_J() const { return elastic_J + thermal_J; }
  };

  // Quadratic availability relative to the uniform reference temperature.
  // The same quadratic evaluated on increments gives the backward Euler loss.
  Energy energy(const State &state) const {
    mfem::Vector y(state.u.Size()), z(state.theta.Size());
    K.Mult(state.u, y);
    C.Mult(state.theta, z);
    const double thermal = 0.5 / reference * (state.theta * z);
    L.Mult(state.theta, z);
    return {0.5 * joule_per_N_mm * (state.u * y), thermal, dt / reference * (state.theta * z)};
  }

  const double reference, dt;

private:
  mfem::SparseMatrix K, G, C, L;
  std::unique_ptr<mfem::SparseMatrix> GT;
};

} // namespace thermoelastic
