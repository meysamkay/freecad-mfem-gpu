// SPDX-License-Identifier: MIT
#include "contact_mortar.hpp"

#include <iostream>

namespace {
constexpr double separation = 0.02, strain = -0.012, shear_modulus = 500, tolerance = 1e-9;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}
} // namespace

int main() try {
  using namespace contact_search;
  auto left = mfem::Mesh::MakeCartesian3D(1, 2, 2, mfem::Element::TETRAHEDRON);
  auto right = mfem::Mesh::MakeCartesian3D(1, 3, 3, mfem::Element::TETRAHEDRON);
  for (int i = 0; i < left.GetNV(); ++i)
    left.GetVertex(i)[0] -= 1;
  for (int i = 0; i < right.GetNV(); ++i)
    right.GetVertex(i)[0] += separation;
  mfem::Mesh *pieces[]{&left, &right};
  mfem::Mesh mesh(pieces, 2);
  const int left_count = left.GetNV();
  std::vector<Position> positions;
  for (int i = 0; i < mesh.GetNV(); ++i) {
    const auto *p = mesh.GetVertex(i);
    positions.push_back({p[0], p[1], p[2]});
  }
  job_reader::ContactSurface slave{"right", {}}, master{"left", {}};
  mfem::Array<int> indices;
  for (int b = 0; b < mesh.GetNBE(); ++b) {
    mesh.GetBdrElementVertices(b, indices);
    const bool on_left = indices[0] < left_count;
    const std::vector<std::size_t> nodes{static_cast<std::size_t>(indices[0]),
                                        static_cast<std::size_t>(indices[1]),
                                        static_cast<std::size_t>(indices[2])};
    if (std::all_of(nodes.begin(), nodes.end(), [&](auto i) { return positions[i][0] == (on_left ? 0 : separation); }))
      (on_left ? master : slave).facets.push_back({static_cast<std::size_t>(b), 0, nodes});
  }
  require(slave.facets.size() == 18 && master.facets.size() == 8, "expected nonnested 3x3 and 2x2 faces");
  const auto mortar = assemble_normal_mortar(slave, master, positions);
  const auto &C = mortar.gap_action;
  require(C.Height() == 16 && std::abs(mortar.initial_gap.Sum() - separation) <= tolerance,
          "wrong multiplier dimension or integrated initial gap");

  mfem::H1_FECollection basis(1, 3);
  mfem::FiniteElementSpace space(&mesh, &basis, 3, mfem::Ordering::byVDIM);
  mfem::ConstantCoefficient lambda(0), mu(shear_modulus);
  mfem::BilinearForm elasticity(&space);
  elasticity.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
  elasticity.Assemble();
  elasticity.Finalize();
  mfem::DenseMatrix bulk, coupling;
  elasticity.SpMat().ToDenseMatrix(bulk);
  C.ToDenseMatrix(coupling);
  const int n = space.GetVSize(), size = n + C.Height();
  require(C.Width() == n, "unexpected displacement dimension");
  std::vector<int> dofs(n);
  for (int i = 0; i < mesh.GetNV(); ++i) {
    space.GetVertexDofs(i, indices);
    require(indices.Size() == 1, "expected one vertex dof");
    for (int d = 0; d < 3; ++d)
      dofs[3 * i + d] = space.DofToVDof(indices[0], d);
  }
  const auto exact = [&](int row) {
    const auto x = positions[row][0];
    return row < left_count ? strain * x : strain * (x - separation) - separation;
  };
  const auto supported = [&](int row) {
    return positions[row][0] == -1 || positions[row][0] == 1 + separation;
  };
  // K u - C^T lambda = f and -C u = g0, with positive compression.
  mfem::DenseMatrix matrix(size);
  matrix = 0.0;
  mfem::Vector rhs(size), solution(size);
  rhs = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      matrix(i, j) = bulk(i, j);
  for (int r = 0; r < C.Height(); ++r) {
    rhs[n + r] = mortar.initial_gap[r];
    for (int col = 0; col < n; ++col)
      matrix(n + r, dofs[col]) = matrix(dofs[col], n + r) = -coupling(r, col);
  }
  for (int i = 0; i < mesh.GetNV(); ++i)
    if (supported(i))
      for (int d = 0; d < 3; ++d) {
        const int row = dofs[3 * i + d];
        const double u = d == 0 ? exact(i) : 0;
        for (int j = 0; j < size; ++j) {
          rhs[j] -= matrix(j, row) * u;
          matrix(j, row) = matrix(row, j) = 0;
        }
        matrix(row, row) = 1;
        rhs[row] = u;
      }
  mfem::DenseMatrixInverse inverse(matrix);
  inverse.Mult(rhs, solution);

  mfem::Vector u(n), pressure(C.Height()), weak_gap(C.Height()), force(n);
  double displacement_error = 0, pressure_error = 0;
  constexpr double expected_pressure = -2 * shear_modulus * strain;
  for (int i = 0; i < n; ++i) {
    u[i] = solution[dofs[i]];
    displacement_error = std::max(displacement_error, std::abs(u[i] - (i % 3 == 0 ? exact(i / 3) : 0)));
  }
  for (int i = 0; i < C.Height(); ++i) {
    pressure[i] = solution[n + i];
    pressure_error = std::max(pressure_error, std::abs(pressure[i] - expected_pressure));
  }
  C.Mult(u, weak_gap);
  weak_gap += mortar.initial_gap;
  C.MultTranspose(pressure, force);
  mfem::Vector bulk_u(n), bulk_force(n);
  for (int i = 0; i < n; ++i)
    bulk_u[i] = solution[i];
  bulk.Mult(bulk_u, bulk_force);
  double slave_force = 0, master_force = 0;
  Position net{}, moment{}, left_support{}, right_support{};
  for (int i = 0; i < mesh.GetNV(); ++i) {
    const Position f{force[3 * i], force[3 * i + 1], force[3 * i + 2]};
    const auto torque = detail::cross(detail::wide(positions[i]), detail::wide(f));
    (i < left_count ? master_force : slave_force) += f[0];
    for (int d = 0; d < 3; ++d) {
      net[d] += f[d];
      moment[d] += torque[d];
      const double r = bulk_force[dofs[3 * i + d]] - f[d];
      if (supported(i))
        (i < left_count ? left_support : right_support)[d] += r;
      else
        require(std::abs(r) <= tolerance, "mortar patch did not reach unconstrained equilibrium");
    }
  }
  const auto norm = [](const Position &x) { return std::hypot(x[0], x[1], x[2]); };
  require(displacement_error <= tolerance && pressure_error <= tolerance && weak_gap.Norml2() <= tolerance,
          "mortar traction patch did not recover the analytical solution");
  require(std::abs(slave_force - expected_pressure) <= tolerance &&
              std::abs(master_force + expected_pressure) <= tolerance &&
              norm(net) <= tolerance && norm(moment) <= tolerance,
          "mortar interface force or moment did not balance");
  require(norm({left_support[0] + master_force, left_support[1], left_support[2]}) <= tolerance &&
              norm({right_support[0] + slave_force, right_support[1], right_support[2]}) <= tolerance,
          "mortar support reactions do not balance each body");
  std::cout << "nonmatching patch: " << C.Height() << " multiplier rows, " << C.NumNonZeroElems()
            << " coupling entries, pressure max error " << pressure_error << " MPa\n"
            << "displacement max error " << displacement_error << " mm, weak gap L2 " << weak_gap.Norml2()
            << " mm^3, slave/master force " << slave_force << ' ' << master_force << " N\n"
            << "net interface force " << norm(net) << " N, net moment " << norm(moment)
            << " N mm, left/right support " << left_support[0] << ' ' << right_support[0] << " N\n";

  master.facets.pop_back();
  try {
    assemble_normal_mortar(slave, master, positions);
    throw std::runtime_error("uncovered slave patch was accepted");
  } catch (const std::runtime_error &error) {
    require(std::string(error.what()).find("fully covered") != std::string::npos,
            "uncovered slave patch lacked the expected diagnostic");
  }
  std::cout << "PASS assembled mortar traction patch and global balance\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
