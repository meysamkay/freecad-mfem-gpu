// SPDX-License-Identifier: MIT
#include "linear_solver.hpp"

#include <Eigen/SparseLU>
#include <cmath>
#include <iostream>
#include <vector>

namespace {
bool check(const char *name, const std::vector<Eigen::Triplet<double>> &entries) {
  constexpr int size = 4;
  mfem::SparseMatrix matrix(size);
  for (const auto &entry : entries)
    matrix.Set(entry.row(), entry.col(), entry.value());
  matrix.Finalize();

  Eigen::SparseMatrix<double> reference_matrix(size, size);
  reference_matrix.setFromTriplets(entries.begin(), entries.end());
  Eigen::SparseLU<Eigen::SparseMatrix<double>> reference;
  reference.compute(reference_matrix);
  if (reference.info() != Eigen::Success)
    throw std::runtime_error("sparse reference factorization failed");
  const Eigen::Vector4d rhs(1.0, -3.0, 2.0, 0.5);
  const Eigen::Vector4d expected = reference.solve(rhs);
  if (reference.info() != Eigen::Success)
    throw std::runtime_error("sparse reference solve failed");

  using linear_solve::Method;
  const auto method = linear_solve::parse_method(name);
  auto solver = linear_solve::make_solver(method);
  const bool selected =
      (method == Method::gmres && dynamic_cast<mfem::GMRESSolver *>(solver.get())) ||
      (method == Method::minres && dynamic_cast<mfem::MINRESSolver *>(solver.get()));
  solver->SetOperator(matrix);
  solver->SetRelTol(1e-13);
  solver->SetMaxIter(20);
  solver->SetPrintLevel(-1);
  mfem::Vector b(size), x(size), residual(size);
  for (int i = 0; i < size; ++i)
    b(i) = rhs(i);
  solver->Mult(b, x);
  matrix.Mult(x, residual);
  residual -= b;
  const double relative_residual = residual.Norml2() / b.Norml2();
  const double relative_error =
      (Eigen::Map<const Eigen::Vector4d>(x.HostRead()) - expected).norm() / expected.norm();
  constexpr double tolerance = 1e-12;
  const bool pass = selected && solver->GetConverged() && relative_error <= tolerance &&
                    relative_residual <= tolerance;
  std::cout << (pass ? "PASS " : "FAIL ") << name << " after " << solver->GetNumIterations()
            << " iterations, sparse LU relative solution error " << relative_error
            << ", true relative residual " << relative_residual << ", tolerance " << tolerance
            << '\n';
  return pass;
}
} // namespace

int main() {
  const bool nonsymmetric = check("gmres", {{0, 0, 4}, {0, 1, 2}, {1, 0, -1}, {1, 1, 3},
                                            {1, 2, 1}, {2, 2, 2}, {2, 3, 1}, {3, 0, 2},
                                            {3, 3, 3}});
  // The leading 2x2 block has eigenvalues -2 and 2 with a zero diagonal.
  const bool indefinite = check("minres", {{0, 1, 2}, {1, 0, 2}, {2, 2, 3}, {2, 3, 1},
                                           {3, 2, 1}, {3, 3, -2}});
  return nonsymmetric && indefinite ? 0 : 1;
}
