// SPDX-License-Identifier: MIT
#include "linear_solver.hpp"
#include "tet10_mixed.hpp"
#include "tet10_mixed_cantilever.hpp"

#include <Eigen/SparseCholesky>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace {
using mixed_test::Beam;
using mixed_test::cantilever;
using tet10::mixed::BlockTangentOperator;
using tet10::mixed::ResidualOperator;

double directional_error(const job_reader::Job &job) {
  const ResidualOperator mixed(job, 0.001);
  mfem::Vector u(tet10::dof_count(job)), p(static_cast<int>(mixed.pressure_nodes().size()));
  for (int i = 0; i < u.Size(); ++i)
    u(i) = 0.03 * std::sin(0.7 * i);
  for (int i = 0; i < p.Size(); ++i)
    p(i) = 23 * std::cos(0.8 * i);
  auto tangent = mixed.linearize(u, p);
  const BlockTangentOperator jacobian(tangent);
  const auto offsets = tangent.offsets();
  mfem::BlockVector direction(offsets), action(offsets), difference(offsets);
  for (int i = 0; i < direction.Size(); ++i)
    direction(i) = (i < u.Size() ? 1.0 : 30.0) * std::cos(0.4 + 0.65 * i);
  jacobian.Mult(direction, action);
  constexpr double h = 1e-6;
  mfem::Vector up(u), um(u), pp(p), pm(p);
  up.Add(h, direction.GetBlock(0));
  um.Add(-h, direction.GetBlock(0));
  pp.Add(h, direction.GetBlock(1));
  pm.Add(-h, direction.GetBlock(1));
  const auto plus = mixed.evaluate(up, pp);
  const auto minus = mixed.evaluate(um, pm);
  subtract(plus.displacement, minus.displacement, difference.GetBlock(0));
  subtract(plus.pressure, minus.pressure, difference.GetBlock(1));
  difference /= 2 * h;
  difference -= action;
  return std::max(difference.GetBlock(0).Norml2() / action.GetBlock(0).Norml2(),
                  difference.GetBlock(1).Norml2() / action.GetBlock(1).Norml2());
}

struct Solution {
  double tip_drop, force_residual, volume_residual;
  int iterations;
};

Solution solve_mixed(const Beam &beam, double inverse_lambda) {
  const ResidualOperator mixed(beam.job, inverse_lambda);
  mfem::Vector u(beam.load.Size()), p(static_cast<int>(mixed.pressure_nodes().size()));
  u = 0.0;
  p = 0.0;
  auto tangent = mixed.linearize(u, p);
  tangent.constrain_displacement(beam.clamp);
  const BlockTangentOperator jacobian(tangent);
  tet10::mixed::BlockPreconditioner preconditioner(tangent);
  const auto offsets = tangent.offsets();
  mfem::BlockVector rhs(offsets), x(offsets), residual(offsets);
  rhs = 0.0;
  rhs.GetBlock(0) = beam.load;
  auto minres = linear_solve::make_solver(linear_solve::Method::minres);
  minres->SetOperator(jacobian);
  minres->SetPreconditioner(preconditioner);
  minres->SetRelTol(1e-11);
  minres->SetMaxIter(800);
  minres->SetPrintLevel(-1);
  minres->Mult(rhs, x);
  jacobian.Mult(x, residual);
  residual -= rhs;
  const double tip_drop = beam.load * x.GetBlock(0); // Work-conjugate mean drop at 1 N.
  const double force_error = residual.GetBlock(0).Norml2();
  const double volume_error = residual.GetBlock(1).Norml2();
  if (!minres->GetConverged() || !(force_error <= 1e-7) || !(volume_error <= 1e-9) ||
      !(tip_drop > 0.0)) {
    std::cerr << "  elements: " << beam.job.elements.size() << ", inverse lambda: " << inverse_lambda
              << ", iterations: " << minres->GetNumIterations() << ", force residual: " << force_error
              << ", volume residual: " << volume_error << ", tip drop: " << tip_drop
              << ", converged: " << minres->GetConverged() << '\n';
    throw std::runtime_error("mixed bending MINRES failed the true residual check");
  }
  return {tip_drop, force_error, volume_error, minres->GetNumIterations()};
}

double solve_displacement_only(const Beam &beam) {
  auto matrix = tet10::assemble_tangent(beam.job);
  for (const int dof : beam.clamp)
    matrix.EliminateRowCol(dof);
  const int size = matrix.Height();
  const auto *rows = matrix.HostReadI(), *columns = matrix.HostReadJ();
  const auto *values = matrix.HostReadData();
  // Extra arithmetic precision keeps the direct comparison reliable at lambda/mu near 5e5.
  using Sparse = Eigen::SparseMatrix<long double>;
  using Vector = Eigen::Matrix<long double, Eigen::Dynamic, 1>;
  std::vector<Eigen::Triplet<long double>> entries;
  for (int i = 0; i < size; ++i)
    for (int k = rows[i]; k < rows[i + 1]; ++k)
      if (values[k] != 0.0)
        entries.emplace_back(i, columns[k], values[k]);
  Sparse assembled(size, size);
  assembled.setFromTriplets(entries.begin(), entries.end());
  Eigen::SimplicialLDLT<Sparse> direct(assembled);
  if (direct.info() != Eigen::Success)
    throw std::runtime_error("displacement-only sparse reference factorization failed");
  const Vector rhs = Eigen::Map<const Eigen::VectorXd>(beam.load.HostRead(), size).cast<long double>();
  const Vector x = direct.solve(rhs);
  if (!((assembled * x - rhs).norm() <= 1e-7 * rhs.norm()))
    throw std::runtime_error("displacement-only sparse reference residual exceeded tolerance");
  return rhs.dot(x);
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2)
    throw std::runtime_error("usage: check_tet10_mixed_tangent curved_tet10_v2.json");
  std::ifstream input(argv[1]);
  const double tangent_error = directional_error(job_reader::read(input));
  const Beam coarse = cantilever(2), refined = cantilever(4);
  const double lambda = coarse.job.region_materials.at(7).isotropic()->first_lame_parameter();
  const auto mixed_coarse = solve_mixed(coarse, 1.0 / lambda);
  const auto mixed_refined = solve_mixed(refined, 1.0 / lambda);
  const auto incompressible = solve_mixed(coarse, 0.0);
  const auto displacement_only = solve_displacement_only(coarse);
  const double mesh_error = std::abs(mixed_coarse.tip_drop / mixed_refined.tip_drop - 1);
  const double limit_error = std::abs(mixed_coarse.tip_drop / incompressible.tip_drop - 1);
  const double locked_error = std::abs(displacement_only / mixed_refined.tip_drop - 1);
  const bool pass = tangent_error <= 1e-8 && mesh_error <= 0.10 && limit_error <= 1e-4 &&
                    displacement_only < mixed_coarse.tip_drop && locked_error > mesh_error;
  std::cout << std::setprecision(9) << (pass ? "PASS" : "FAIL") << " mixed Tet10 tangent and bending\n"
            << "  maximum block directional derivative error: " << tangent_error << '\n';
  for (const auto &[label, value] :
       {std::pair{"coarse mixed", mixed_coarse}, std::pair{"refined mixed", mixed_refined},
        std::pair{"incompressible mixed", incompressible}})
    std::cout << "  " << label << " tip drop [mm]: " << value.tip_drop
              << ", MINRES iterations: " << value.iterations << ", force residual [N]: "
              << value.force_residual << ", volume residual [mm^3]: " << value.volume_residual << '\n';
  std::cout << "  coarse displacement-only tip drop [mm]: " << displacement_only << '\n'
            << "  mixed mesh error: " << mesh_error << ", incompressible limit error: " << limit_error
            << ", displacement-only mesh error: " << locked_error << '\n';
  return pass ? 0 : 1;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
