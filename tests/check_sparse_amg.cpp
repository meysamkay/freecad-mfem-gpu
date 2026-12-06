// SPDX-License-Identifier: MIT
#include "sparse_amg.hpp"

#include <iomanip>
#include <iostream>

namespace {
constexpr double residual_tolerance = 1e-8;
constexpr double displacement_tolerance = 1e-6;

// Jacobi and AMG use different preconditioned norms. Stop both on the true residual.
class ForceResidual : public mfem::IterativeSolverMonitor {
public:
  ForceResidual(const mfem::SparseMatrix &matrix, const mfem::Vector &rhs)
      : matrix_(matrix), rhs_(rhs), residual_(rhs.Size()), norm_(rhs.Norml2()) {}

  void MonitorSolution(int, mfem::real_t, const mfem::Vector &x, bool) override {
    matrix_.Mult(x, residual_);
    residual_ -= rhs_;
    error = residual_.Norml2() / norm_;
    converged = error <= residual_tolerance;
  }

  double error = 0.0;

private:
  const mfem::SparseMatrix &matrix_;
  const mfem::Vector &rhs_;
  mfem::Vector residual_;
  double norm_;
};

struct Result {
  int iterations;
  double residual, displacement_error;
  bool passed;
};

Result solve(const mfem::SparseMatrix &matrix, const mfem::Vector &rhs,
             const mfem::Vector &expected, mfem::Solver &preconditioner) {
  ForceResidual monitor(matrix, rhs);
  mfem::CGSolver cg;
  cg.SetPreconditioner(preconditioner);
  cg.SetOperator(matrix);
  cg.SetMonitor(monitor);
  cg.SetRelTol(0.0);
  cg.SetAbsTol(0.0);
  cg.SetMaxIter(1500);
  cg.SetPrintLevel(-1);
  mfem::Vector x(rhs.Size());
  cg.Mult(rhs, x);
  x -= expected;
  const double error = x.Norml2() / expected.Norml2();
  return {cg.GetNumIterations(), monitor.error, error,
          cg.GetConverged() && monitor.error <= residual_tolerance && error <= displacement_tolerance};
}

bool check(int n) {
  // Q1 hexahedra on a 2 x 1 x 1 mm block, clamped at x=0.
  auto mesh = mfem::Mesh::MakeCartesian3D(2 * n, n, n, mfem::Element::HEXAHEDRON, 2, 1, 1);
  mfem::H1_FECollection basis(1, 3);
  mfem::FiniteElementSpace space(&mesh, &basis, 3, mfem::Ordering::byVDIM);
  constexpr double young = 1000, poisson = 0.3;
  mfem::ConstantCoefficient lambda(young * poisson / ((1 + poisson) * (1 - 2 * poisson)));
  mfem::ConstantCoefficient mu(young / (2 * (1 + poisson)));
  mfem::BilinearForm elasticity(&space);
  elasticity.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
  elasticity.Assemble(0); // Keep the symmetric graph through boundary elimination.
  auto &matrix = elasticity.SpMat();

  mfem::Vector expected(space.GetVSize()), force(space.GetVSize());
  mfem::Array<int> nodes;
  for (int v = 0; v < mesh.GetNV(); ++v) {
    const auto *point = mesh.GetVertex(v);
    const auto x = point[0], y = point[1], z = point[2];
    space.GetVertexDofs(v, nodes);
    const double values[3] = {0.001 * x * y, 0.003 * x * x, -0.002 * x * z};
    for (int c = 0; c < 3; ++c) {
      const int dof = space.DofToVDof(nodes[0], c);
      if (x == 0.0)
        matrix.EliminateRowCol(dof);
      expected(dof) = values[c];
    }
  }
  elasticity.Finalize();
  matrix.Mult(expected, force);
  mfem::DSmoother jacobi;
  linear_solve::SparseAmg amg;
  const auto base = solve(matrix, force, expected, jacobi);
  const auto multigrid = solve(matrix, force, expected, amg);
  std::cout << 2 * n << 'x' << n << 'x' << n << ',' << mesh.GetNE() << ',' << matrix.Height()
            << ',' << amg.levels() << ',' << base.iterations << ',' << multigrid.iterations << ','
            << base.residual << ',' << multigrid.residual << ',' << base.displacement_error << ','
            << multigrid.displacement_error << '\n';
  return base.passed && multigrid.passed && amg.levels() >= 2 && multigrid.iterations < base.iterations;
}
} // namespace

int main() {
  mfem::Device device("cpu");
  device.Print();
  std::cout << std::setprecision(8) << "relative true residual tolerance " << residual_tolerance
            << ", relative displacement tolerance " << displacement_tolerance << '\n'
            << "mesh,elements,dofs,levels,jacobi_cg,amg_cg,jacobi_residual,amg_residual,"
               "jacobi_displacement_error,amg_displacement_error\n";
  bool passed = true;
  for (const int n : {2, 4, 8, 16})
    passed = check(n) && passed;
  std::cout << (passed ? "PASS" : "FAIL") << " sparse elasticity AMG refinement\n";
  return passed ? 0 : 1;
}
