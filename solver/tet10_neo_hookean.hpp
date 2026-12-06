// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_assembly.hpp"

namespace tet10::neo_hookean {

class DeformationError : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

inline Point multiply(const Jacobian &columns, const Point &x) {
  Point result{};
  for (int c = 0; c < 3; ++c)
    for (int d = 0; d < 3; ++d)
      result[c] += columns[d][c] * x[d];
  return result;
}

inline void validate_deformation(const Nodes &nodes, const ElementVector &u) {
  validate_geometry(nodes);
  // The current isoparametric map must also preserve orientation throughout the element.
  // Form relative coordinates before adding displacements to remove rigid translations.
  Nodes current{};
  for (int a = 1; a < 10; ++a)
    for (int d = 0; d < 3; ++d)
      current[a][d] = (nodes[a][d] - nodes[0][d]) + (u[a][d] - u[0][d]);
  try {
    validate_geometry(current);
  } catch (const std::runtime_error &error) {
    throw DeformationError(std::string("deformed geometry: ") + error.what());
  }
}

inline Jacobian deformation_gradient(const ElementVector &u, const ElementVector &gradients) {
  Jacobian f{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  for (int a = 1; a < 10; ++a)
    for (int c = 0; c < 3; ++c)
      for (int d = 0; d < 3; ++d)
        f[d][c] += (u[a][c] - u[0][c]) * gradients[a][d];
  return f;
}

inline double positive_deformation_determinant(const Jacobian &f) {
  const double j = determinant(f);
  if (!std::isfinite(j) || j <= 0.0)
    throw DeformationError("nonpositive or non-finite Tet10 deformation determinant");
  return j;
}

inline linear_isotropic::SymmetricTensor cauchy_stress(const ElementVector &u,
                                                      const ElementVector &gradients,
                                                      const linear_isotropic::Material &material) {
  const auto f = deformation_gradient(u, gradients);
  const double j = positive_deformation_determinant(f);
  const double mu = material.shear_modulus();
  const double pressure = material.first_lame_parameter() * std::log(j) - mu;
  // Cauchy stress = P F^T / J, with P = mu F + pressure F^-T.
  const auto component = [&](int i, int k) {
    double product = 0.0;
    for (const auto &column : f)
      product += column[i] * column[k];
    return (mu * product + (i == k ? pressure : 0.0)) / j;
  };
  return {component(0, 0), component(1, 1), component(2, 2),
          component(0, 1), component(0, 2), component(1, 2)};
}

inline ElementVector evaluate_element(const Nodes &nodes, const ElementVector &u,
                                      const linear_isotropic::Material &material,
                                      mfem::DenseMatrix *tangent = nullptr, double *min_J = nullptr) {
  validate_deformation(nodes, u);
  const auto mu = material.shear_modulus();
  const auto lambda = material.first_lame_parameter();
  ElementVector residual{};
  if (tangent) {
    tangent->SetSize(30);
    *tangent = 0.0;
  }
  const auto &rule = volume_rule();
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto [gradients, weight] = detail::elastic_point(nodes, rule.IntPoint(q));
    const auto f = deformation_gradient(u, gradients);
    const double j = positive_deformation_determinant(f);
    if (min_J)
      *min_J = std::min(*min_J, j);
    Jacobian b{detail::cross(f[1], f[2]), detail::cross(f[2], f[0]), detail::cross(f[0], f[1])};
    for (auto &column : b)
      for (double &value : column)
        value /= j; // B = F^-T.
    const double pressure = lambda * std::log(j) - mu;

    // First Piola stress P = mu F + (lambda log J - mu) B.
    ElementVector inverse_gradients;
    for (int a = 0; a < 10; ++a) {
      const auto fg = multiply(f, gradients[a]);
      const auto bg = inverse_gradients[a] = multiply(b, gradients[a]);
      for (int i = 0; i < 3; ++i)
        residual[a][i] += weight * (mu * fg[i] + pressure * bg[i]);
    }
    if (!tangent)
      continue;

    // Linearize P with respect to F and contract with the test and trial gradients.
    for (int a = 0; a < 10; ++a)
      for (int n = a; n < 10; ++n) {
        double shear = 0.0;
        for (int d = 0; d < 3; ++d)
          shear += mu * gradients[a][d] * gradients[n][d];
        const auto &ga = inverse_gradients[a];
        const auto &gn = inverse_gradients[n];
        for (int i = 0; i < 3; ++i)
          for (int k = 0; k < 3; ++k) {
            const int row = 3 * a + i, col = 3 * n + k;
            if (row <= col)
              (*tangent)(row, col) += weight * ((i == k ? shear : 0.0) + lambda * ga[i] * gn[k] -
                                                pressure * gn[i] * ga[k]);
          }
      }
  }
  if (tangent)
    for (int col = 0; col < 30; ++col)
      for (int row = 0; row < col; ++row)
        (*tangent)(col, row) = (*tangent)(row, col);
  return residual;
}

struct Assembly {
  mfem::Vector residual;
  std::optional<mfem::SparseMatrix> tangent;
  double min_J = std::numeric_limits<double>::infinity();
};

// Assemble internal force and optional tangent at u. The caller handles loads and constraints.
inline Assembly assemble(const job_reader::Job &job, const mfem::Vector &u, bool with_tangent) {
  if (job.element_type != job_reader::ElementType::tet10 || u.Size() != dof_count(job))
    throw std::runtime_error("Neo-Hookean assembly requires a Tet10 job and matching displacement");
  Assembly result{mfem::Vector(u.Size()), std::nullopt};
  result.residual = 0.0;
  if (with_tangent) {
    result.tangent.emplace(u.Size());
    for (int d = 0; d < u.Size(); ++d)
      result.tangent->Set(d, d, 0.0);
  }
  const auto *values = u.HostRead();
  for (std::size_t e = 0; e < job.elements.size(); ++e) {
    try {
      const auto &element = job.elements[e];
      const auto *material = job.region_materials.at(element.region.get<int>()).isotropic();
      if (!material)
        throw std::runtime_error("Neo-Hookean assembly requires isotropic region coefficients");
      const auto nodes = element_coordinates(job, element);
      ElementVector local;
      mfem::Array<int> dofs(30);
      for (int a = 0; a < 10; ++a)
        for (int d = 0; d < 3; ++d) {
          const int i = dofs[3 * a + d] = 3 * element.nodes[a].get<int>() + d;
          local[a][d] = values[i];
        }
      mfem::DenseMatrix tangent;
      const auto residual =
          evaluate_element(nodes, local, *material, with_tangent ? &tangent : nullptr, &result.min_J);
      for (int i = 0; i < 30; ++i)
        result.residual(dofs[i]) += residual[i / 3][i % 3];
      if (result.tangent)
        result.tangent->AddSubMatrix(dofs, dofs, tangent);
    } catch (const DeformationError &error) {
      throw DeformationError("elements[" + std::to_string(e) + "]: " + error.what());
    } catch (const std::runtime_error &error) {
      throw std::runtime_error("elements[" + std::to_string(e) + "]: " + error.what());
    }
  }
  if (result.tangent)
    result.tangent->Finalize(0);
  return result;
}

} // namespace tet10::neo_hookean
