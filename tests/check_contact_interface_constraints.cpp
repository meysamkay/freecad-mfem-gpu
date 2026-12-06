// SPDX-License-Identifier: MIT
#include "contact_interface_constraints.hpp"

#include <mfem.hpp>

#include <iostream>

namespace {
using contact_search::InterfaceConstraintKind;
using contact_search::Position;
constexpr double shear_modulus = 500, tolerance = 1e-9;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

void solve_patch(InterfaceConstraintKind kind, bool closed) {
  using namespace contact_search;
  const bool tied = kind == InterfaceConstraintKind::tied;
  const double gap = tied ? 0.0 : 0.02;
  const double extensional_strain = tied ? 0.01 : closed ? -0.01 : 0;
  const double engineering_shear = closed ? 0.02 : 0;
  auto left = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON);
  auto right = mfem::Mesh::MakeCartesian3D(1, 2, 2, mfem::Element::TETRAHEDRON);
  for (int i = 0; i < left.GetNV(); ++i)
    left.GetVertex(i)[0] -= 1;
  for (int i = 0; i < right.GetNV(); ++i)
    right.GetVertex(i)[0] += gap;
  mfem::Mesh *pieces[]{&left, &right};
  mfem::Mesh mesh(pieces, 2);
  const int left_vertices = left.GetNV();
  std::vector<Position> positions;
  for (int i = 0; i < mesh.GetNV(); ++i) {
    const auto *p = mesh.GetVertex(i);
    positions.push_back({p[0], p[1], p[2]});
  }

  mfem::H1_FECollection basis(1, 3);
  mfem::FiniteElementSpace space(&mesh, &basis, 3, mfem::Ordering::byVDIM);
  mfem::ConstantCoefficient lambda(0), mu(shear_modulus);
  mfem::BilinearForm elasticity(&space);
  elasticity.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
  elasticity.Assemble();
  elasticity.Finalize();
  mfem::DenseMatrix bulk;
  elasticity.SpMat().ToDenseMatrix(bulk);
  const int n = space.GetVSize();
  mfem::Array<int> dofs;
  std::vector<int> vertex_dofs(mesh.GetNV());
  for (int i = 0; i < mesh.GetNV(); ++i) {
    space.GetVertexDofs(i, dofs);
    require(dofs.Size() == 1, "expected one scalar dof at each vertex");
    vertex_dofs[i] = dofs[0];
  }
  const auto dof = [&](std::size_t row, int d) { return space.DofToVDof(vertex_dofs[row], d); };
  const auto exact = [&](int row) -> Position {
    const auto x = positions[row][0];
    if (row < left_vertices)
      return {extensional_strain * x, engineering_shear * x, 0};
    const auto local_x = x - gap;
    if (closed)
      return {extensional_strain * local_x - gap, engineering_shear * local_x, 0};
    return {0.01, 0.025, 0};
  };

  job_reader::ContactSurface slave{"right", {}}, master{"left", {}};
  const double sigma_xx = 2 * shear_modulus * extensional_strain;
  const double sigma_xy = shear_modulus * engineering_shear;
  mfem::Vector load(n);
  load = 0.0;
  for (int b = 0; b < mesh.GetNBE(); ++b) {
    mesh.GetBdrElementVertices(b, dofs);
    const bool on_left = dofs[0] < left_vertices;
    std::vector<std::size_t> nodes{static_cast<std::size_t>(dofs[0]),
                                   static_cast<std::size_t>(dofs[1]),
                                   static_cast<std::size_t>(dofs[2])};
    if (std::all_of(nodes.begin(), nodes.end(), [&](auto i) { return positions[i][0] == (on_left ? 0 : gap); })) {
      (on_left ? master : slave).facets.push_back({static_cast<std::size_t>(b), 0, std::move(nodes)});
      continue;
    }
    const auto frame = detail::contact_frame({static_cast<std::size_t>(b), 0, nodes}, positions);
    const auto &normal = frame.normal;
    // External traction from the manufactured uniform stress. Interface
    // tractions are deliberately omitted from the applied loads.
    for (const auto i : nodes) {
      load[dof(i, 0)] += frame.area_scale / 6 * (sigma_xx * normal[0] + sigma_xy * normal[1]);
      load[dof(i, 1)] += frame.area_scale / 6 * sigma_xy * normal[0];
    }
  }
  require(slave.facets.size() == 8 && master.facets.size() == 2, "expected separate nonmatching face meshes");
  const auto links = bind_interface(slave, master, positions, 0.05);
  const auto rows = interface_constraints(links, kind, std::vector<bool>(links.size(), closed));
  require(links.size() == 9 && rows.size() == (closed ? 27 : 0), "wrong interface constraint count");

  const int size = n + rows.size();
  mfem::DenseMatrix matrix(size);
  matrix = 0.0;
  mfem::Vector rhs(size), solution(size);
  for (int i = 0; i < n; ++i) {
    rhs[i] = load[i];
    for (int j = 0; j < n; ++j)
      matrix(i, j) = bulk(i, j);
  }
  for (std::size_t r = 0; r < rows.size(); ++r) {
    rows[r].terms([&](std::size_t node, int component, double value) {
      const int col = dof(node, component), row = n + r;
      matrix(row, col) += value;
      matrix(col, row) += value;
    });
    rhs[n + r] = rows[r].target_mm;
  }
  for (int i = 0; i < mesh.GetNV(); ++i)
    if (positions[i][0] == -1 || positions[i][0] == 1 + gap) {
      const auto u = exact(i);
      for (int d = 0; d < 3; ++d) {
        const int row = dof(i, d);
        for (int j = 0; j < size; ++j) {
          rhs[j] -= matrix(j, row) * u[d];
          matrix(j, row) = matrix(row, j) = 0;
        }
        matrix(row, row) = 1;
        rhs[row] = u[d];
      }
    }
  mfem::DenseMatrixInverse inverse(matrix);
  inverse.Mult(rhs, solution);
  double displacement_error = 0, constraint_error = 0;
  for (int i = 0; i < mesh.GetNV(); ++i)
    for (int d = 0; d < 3; ++d)
      displacement_error = std::max(displacement_error, std::abs(solution[dof(i, d)] - exact(i)[d]));

  Position reaction{}, master_reaction{};
  for (std::size_t r = 0; r < rows.size(); ++r) {
    double value = -rows[r].target_mm;
    rows[r].terms([&](std::size_t node, int component, double weight) {
      value += weight * solution[dof(node, component)];
      auto &side = node < static_cast<std::size_t>(left_vertices) ? master_reaction : reaction;
      side[component] -= weight * solution[n + r];
    });
    constraint_error = std::max(constraint_error, std::abs(value));
    if (!tied && r % 3 == 0)
      require(solution[n + r] < 0, "active rough normal reaction must be compressive");
  }
  require(displacement_error <= tolerance && constraint_error <= tolerance, "affine patch or constraint error");
  require(std::abs(reaction[0] + sigma_xx) <= tolerance && std::abs(reaction[1] + sigma_xy) <= tolerance &&
              std::abs(reaction[2]) <= tolerance,
          "incorrect transferred interface force");
  for (int d = 0; d < 3; ++d)
    require(std::abs(reaction[d] + master_reaction[d]) <= tolerance, "interface force is unbalanced");
  std::cout << (tied ? "tied tension" : closed ? "closed rough" : "open rough")
            << " displacement error " << displacement_error << " mm, constraint error " << constraint_error
            << " mm, slave normal and tangential force " << reaction[0] << ' ' << reaction[1] << " N\n";
}
} // namespace

int main() try {
  solve_patch(InterfaceConstraintKind::tied, true);
  solve_patch(InterfaceConstraintKind::rough, true);
  solve_patch(InterfaceConstraintKind::rough, false);
  std::cout << "PASS tied and rough displacement constraints and nonmatching patch transfer\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
