// SPDX-License-Identifier: MIT
#pragma once

#include "sparse_amg.hpp"
#include "tet10_neo_hookean.hpp"

namespace tet10::mixed {

struct Residual {
  mfem::Vector displacement; // Internal force, N.
  mfem::Vector pressure;     // Volume constraint, mm³.
};

struct Tangent {
  mfem::SparseMatrix displacement, divergence, pressure;
  mfem::Vector schur_diagonal;

  Tangent(int nu, int np)
      : displacement(nu), divergence(np, nu), pressure(np), schur_diagonal(np) {
    schur_diagonal = 0.0;
    for (int i = 0; i < nu; ++i)
      displacement.Set(i, i, 0.0);
  }

  mfem::Array<int> offsets() const {
    const int nu = displacement.Height();
    return mfem::Array<int>{0, nu, nu + pressure.Height()};
  }

  // The constrained components of a Newton correction and its RHS must be zero.
  void constrain_displacement(const mfem::Array<int> &essential) {
    mfem::Array<int> columns(displacement.Height());
    columns = 0;
    for (const int dof : essential) {
      if (dof < 0 || dof >= columns.Size())
        throw std::runtime_error("mixed tangent constraint is outside the displacement block");
      columns[dof] = 1;
    }
    for (const int dof : essential)
      displacement.EliminateRowCol(dof);
    divergence.EliminateCols(columns);
  }
};

// Nonowning symmetric view of the three assembled blocks.
class BlockTangentOperator final : public mfem::BlockOperator {
public:
  explicit BlockTangentOperator(Tangent &tangent)
      : mfem::BlockOperator(tangent.offsets()), transpose_(&tangent.divergence) {
    SetDiagonalBlock(0, &tangent.displacement);
    SetBlock(1, 0, &tangent.divergence);
    SetBlock(0, 1, &transpose_);
    SetDiagonalBlock(1, &tangent.pressure);
  }

private:
  mfem::TransposeOperator transpose_;
};

// SPD approximate inverse for MINRES. Construct from the constrained tangent with an SPD
// displacement block, and keep that tangent alive while using the preconditioner.
class BlockPreconditioner final : public mfem::Solver {
public:
  explicit BlockPreconditioner(const Tangent &tangent)
      : mfem::Solver(tangent.displacement.Height() + tangent.pressure.Height()),
        offsets_(tangent.offsets()), block_(offsets_) {
    for (const double value : tangent.schur_diagonal)
      if (!(value > 0.0) || !std::isfinite(value))
        throw std::runtime_error("mixed Schur preconditioner requires a positive pressure mass diagonal");
    displacement_.SetOperator(tangent.displacement);
    pressure_.emplace(tangent.schur_diagonal, no_constraints_);
    block_.SetDiagonalBlock(0, &displacement_);
    block_.SetDiagonalBlock(1, &*pressure_);
  }

  void Mult(const mfem::Vector &rhs, mfem::Vector &x) const override { block_.Mult(rhs, x); }

  void SetOperator(const mfem::Operator &op) override {
    if (op.Height() != Height() || op.Width() != Width())
      throw std::runtime_error("mixed operator and preconditioner sizes differ");
  }

private:
  mfem::Array<int> offsets_;
  linear_solve::SparseAmg displacement_;
  mfem::Array<int> no_constraints_;
  std::optional<mfem::OperatorJacobiSmoother> pressure_;
  mfem::BlockDiagonalPreconditioner block_;
};

// Taylor–Hood P2 displacement and continuous P1 pressure on a conforming Tet10 mesh.
// Pressure is tensile-positive in MPa. The job must outlive this operator.
// Loads, essential constraints and the pressure gauge are handled by the caller.
class ResidualOperator {
public:
  ResidualOperator(const job_reader::Job &job, double inverse_lambda_per_mpa)
      : job_(job), inverse_lambda_(inverse_lambda_per_mpa), displacement_size_(dof_count(job)),
        pressure_dof_(displacement_size_ / 3, -1) {
    if (job.element_type != job_reader::ElementType::tet10)
      throw std::runtime_error("mixed displacement-pressure residual requires a Tet10 job");
    if (!std::isfinite(inverse_lambda_) || inverse_lambda_ < 0.0)
      throw std::runtime_error("inverse lambda must be finite and nonnegative");
    for (const auto &element : job.elements)
      for (int a = 0; a < 4; ++a)
        pressure_dof_[element.nodes[a].get<int>()] = 0;
    for (int node = 0; node < displacement_size_ / 3; ++node)
      if (pressure_dof_[node] == 0) {
        pressure_dof_[node] = static_cast<int>(pressure_nodes_.size());
        pressure_nodes_.push_back(node);
      }
  }

  const std::vector<int> &pressure_nodes() const { return pressure_nodes_; }

  Residual evaluate(const mfem::Vector &displacement, const mfem::Vector &pressure) const {
    return assemble(displacement, pressure, nullptr);
  }

  Tangent linearize(const mfem::Vector &displacement, const mfem::Vector &pressure) const {
    Tangent tangent(displacement_size_, static_cast<int>(pressure_nodes_.size()));
    assemble(displacement, pressure, &tangent);
    tangent.displacement.Finalize(0); // Preserve the symmetric sparsity for constraint elimination.
    tangent.divergence.Finalize();
    tangent.pressure.Finalize();
    return tangent;
  }

private:
  struct ElementTangent {
    mfem::DenseMatrix displacement{30}, divergence{4, 30}, pressure{4};
    std::array<double, 4> schur_diagonal{};

    ElementTangent() {
      displacement = 0.0;
      divergence = 0.0;
      pressure = 0.0;
    }
  };

  Residual assemble(const mfem::Vector &displacement, const mfem::Vector &pressure,
                    Tangent *tangent) const {
    const int pressure_size = static_cast<int>(pressure_nodes_.size());
    if (displacement.Size() != displacement_size_ || pressure.Size() != pressure_size)
      throw std::runtime_error("mixed residual requires matching P2 displacement and P1 pressure sizes");
    Residual result{mfem::Vector(displacement_size_), mfem::Vector(pressure_size)};
    auto *force = result.displacement.HostWrite();
    auto *volume = result.pressure.HostWrite();
    std::fill_n(force, displacement_size_, 0.0);
    std::fill_n(volume, pressure_size, 0.0);
    const auto *u = displacement.HostRead();
    const auto *p = pressure.HostRead();
    for (std::size_t e = 0; e < job_.elements.size(); ++e) {
      const auto &element = job_.elements[e];
      mfem::Array<int> u_dofs(30), p_dofs(4);
      ElementVector local_u;
      std::array<double, 4> local_p;
      for (int a = 0; a < 10; ++a) {
        const int node = element.nodes[a].get<int>();
        for (int d = 0; d < 3; ++d) {
          u_dofs[3 * a + d] = 3 * node + d;
          local_u[a][d] = u[3 * node + d];
        }
        if (a < 4) {
          p_dofs[a] = pressure_dof_[node];
          local_p[a] = p[p_dofs[a]];
        }
      }
      try {
        const auto *material = job_.region_materials.at(element.region.get<int>()).isotropic();
        if (!material)
          throw std::runtime_error("mixed Neo-Hookean residual requires isotropic region coefficients");
        std::optional<ElementTangent> local_tangent;
        if (tangent)
          local_tangent.emplace();
        const auto local = integrate(element_coordinates(job_, element), local_u, local_p,
                                     material->shear_modulus(), inverse_lambda_,
                                     local_tangent ? &*local_tangent : nullptr);
        for (int a = 0; a < 10; ++a)
          for (int d = 0; d < 3; ++d)
            force[u_dofs[3 * a + d]] += local.force[a][d];
        for (int a = 0; a < 4; ++a)
          volume[p_dofs[a]] += local.volume[a];
        if (local_tangent) {
          tangent->displacement.AddSubMatrix(u_dofs, u_dofs, local_tangent->displacement, 0);
          tangent->divergence.AddSubMatrix(p_dofs, u_dofs, local_tangent->divergence);
          tangent->pressure.AddSubMatrix(p_dofs, p_dofs, local_tangent->pressure);
          for (int a = 0; a < 4; ++a)
            tangent->schur_diagonal(p_dofs[a]) += local_tangent->schur_diagonal[a];
        }
      } catch (const std::runtime_error &error) {
        throw std::runtime_error("elements[" + std::to_string(e) + "]: " + error.what());
      }
    }
    return result;
  }

  struct ElementResidual {
    ElementVector force{};
    std::array<double, 4> volume{};
  };

  static ElementResidual integrate(const Nodes &nodes, const ElementVector &u,
                                   const std::array<double, 4> &p, double mu,
                                   double inverse_lambda, ElementTangent *tangent) {
    neo_hookean::validate_deformation(nodes, u);
    ElementResidual residual;
    const auto &rule = volume_rule();
    for (int q = 0; q < rule.GetNPoints(); ++q) {
      const auto &point = rule.IntPoint(q);
      const auto [gradients, weight] = detail::elastic_point(nodes, point);
      const double shape[4] = {1.0 - point.x - point.y - point.z, point.x, point.y, point.z};
      double pressure = p[0];
      for (int a = 1; a < 4; ++a)
        pressure += shape[a] * (p[a] - p[0]);
      if (!std::isfinite(pressure))
        throw std::runtime_error("non-finite P1 pressure");

      Jacobian f{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
      for (int a = 1; a < 10; ++a)
        for (int d = 0; d < 3; ++d)
          for (int c = 0; c < 3; ++c)
            f[d][c] += (u[a][c] - u[0][c]) * gradients[a][d];
      const double j = determinant(f);
      if (!std::isfinite(j) || j <= 0.0)
        throw std::runtime_error("nonpositive or non-finite Tet10 deformation determinant");

      // Energy terms involving p are p log J - (1/lambda) p²/2.
      // Hence P = mu F + (p - mu) F^-T and the volume equation is log J - p/lambda.
      const Jacobian cofactors{detail::cross(f[1], f[2]), detail::cross(f[2], f[0]),
                               detail::cross(f[0], f[1])};
      const double pressure_factor = (pressure - mu) / j;
      const double constraint = std::log(j) - inverse_lambda * pressure;
      for (int a = 0; a < 10; ++a)
        for (int c = 0; c < 3; ++c)
          for (int d = 0; d < 3; ++d)
            residual.force[a][c] += weight * gradients[a][d] *
                                    (mu * f[d][c] + pressure_factor * cofactors[d][c]);
      for (int a = 0; a < 4; ++a)
        residual.volume[a] += weight * shape[a] * constraint;
      if (!tangent)
        continue;

      ElementVector inverse_gradients;
      for (int a = 0; a < 10; ++a) {
        inverse_gradients[a] = neo_hookean::multiply(cofactors, gradients[a]);
        for (double &value : inverse_gradients[a])
          value /= j;
      }
      // At fixed p, delta P = mu delta F - (p - mu) F^-T delta F^T F^-T.
      for (int a = 0; a < 10; ++a)
        for (int b = a; b < 10; ++b) {
          double shear = 0.0;
          for (int d = 0; d < 3; ++d)
            shear += mu * gradients[a][d] * gradients[b][d];
          for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 3; ++k) {
              const int row = 3 * a + i, col = 3 * b + k;
              if (row <= col)
                tangent->displacement(row, col) += weight *
                    ((i == k ? shear : 0.0) - (pressure - mu) *
                         inverse_gradients[b][i] * inverse_gradients[a][k]);
            }
        }
      for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 10; ++b)
          for (int d = 0; d < 3; ++d)
            tangent->divergence(a, 3 * b + d) += weight * shape[a] * inverse_gradients[b][d];
        for (int b = a; b < 4; ++b)
          tangent->pressure(a, b) -= weight * inverse_lambda * shape[a] * shape[b];
        tangent->schur_diagonal[a] += weight * (1 / mu + inverse_lambda) * shape[a] * shape[a];
      }
    }
    if (tangent) {
      for (int col = 0; col < 30; ++col)
        for (int row = 0; row < col; ++row)
          tangent->displacement(col, row) = tangent->displacement(row, col);
      for (int col = 0; col < 4; ++col)
        for (int row = 0; row < col; ++row)
          tangent->pressure(col, row) = tangent->pressure(row, col);
    }
    return residual;
  }

  const job_reader::Job &job_;
  double inverse_lambda_;
  int displacement_size_;
  std::vector<int> pressure_dof_, pressure_nodes_;
};

} // namespace tet10::mixed
