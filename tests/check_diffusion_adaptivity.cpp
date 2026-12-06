// SPDX-License-Identifier: MIT
#include "diffusion_adaptivity.hpp"

#include <array>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace mfem;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

Mesh l_domain() {
  Mesh mesh(2, 8, 3);
  for (const auto &p : std::array<std::array<double, 2>, 8>{
           {{-1, -1}, {0, -1}, {1, -1}, {-1, 0}, {0, 0}, {1, 0}, {-1, 1}, {0, 1}}})
    mesh.AddVertex(p.data());
  mesh.AddQuad(0, 1, 4, 3);
  mesh.AddQuad(3, 4, 7, 6);
  mesh.AddQuad(1, 2, 5, 4);
  mesh.FinalizeTopology();
  mesh.Finalize();
  mesh.EnsureNCMesh();
  return mesh;
}

constexpr double exponent = 2. / 3.;

double polar_angle(const Vector &x) {
  const double theta = std::atan2(-x[0], x[1]);
  return theta < 0. ? theta + 2. * std::acos(-1.) : theta;
}

double exact_value(const Vector &x) {
  // 270-degree harmonic corner. Measure theta counterclockwise from +y.
  return std::pow(std::hypot(x[0], x[1]), exponent) * std::sin(exponent * polar_angle(x));
}

void exact_gradient(const Vector &x, Vector &result) {
  const double factor = exponent * std::pow(std::hypot(x[0], x[1]), exponent - 1.);
  const double angle = (exponent - 1.) * polar_angle(x);
  result[0] = -factor * std::cos(angle);
  result[1] = factor * std::sin(angle);
}

struct Sample {
  int dofs;
  double error, estimate;
};

Sample solve(GridFunction &field, std::string_view phase) {
  auto &space = *field.FESpace();
  auto &mesh = *space.GetMesh();
  Array<int> boundary(mesh.bdr_attributes.Max()), essential;
  boundary = 1;
  FunctionCoefficient trace(exact_value);
  field.ProjectBdrCoefficient(trace, boundary);
  space.GetEssentialTrueDofs(boundary, essential);

  LinearForm load(&space); // Exact solution is harmonic, so body load is zero.
  load = 0.;
  BilinearForm form(&space);
  form.AddDomainIntegrator(new DiffusionIntegrator);
  form.Assemble();
  OperatorPtr system;
  Vector rhs, state;
  form.FormLinearSystem(essential, field, load, system, state, rhs, 1);
  GSSmoother smoother(*system.As<SparseMatrix>());
  CGSolver cg;
  cg.SetOperator(*system);
  cg.SetPreconditioner(smoother);
  cg.SetRelTol(1e-12);
  cg.SetMaxIter(1000);
  cg.SetPrintLevel(-1);
  cg.iterative_mode = true;
  cg.Mult(rhs, state);
  require(cg.GetConverged(), "diffusion solve did not converge");
  form.RecoverFEMSolution(state, load, field);

  VectorFunctionCoefficient gradient(2, exact_gradient);
  const IntegrationRule *rules[Geometry::NumGeom]{};
  rules[Geometry::SQUARE] = &IntRules.Get(Geometry::SQUARE, 48);
  const double error = field.ComputeGradError(&gradient, rules);
  rules[Geometry::SQUARE] = &IntRules.Get(Geometry::SQUARE, 24);
  const double lower_order_error = field.ComputeGradError(&gradient, rules);
  require(std::isfinite(error) && error > 0. && std::abs(error - lower_order_error) < .01 * error,
          "exact-gradient error was not resolved in quadrature");
  const double estimate = diffusion_adaptivity::estimate(field).Norml2();
  require(std::isfinite(estimate) && estimate > 0., "invalid recovered-gradient estimate");
  const int dofs = space.GetTrueVSize();
  std::cout << phase << ',' << mesh.GetNE() << ',' << dofs << ',' << dofs - essential.Size() << ','
            << error << ',' << estimate << '\n';
  return {dofs, error, estimate};
}

double affine_value(const Vector &x) { return .25 + .5 * x[0] - .75 * x[1]; }

void affine_patch(FiniteElementSpace &space) {
  GridFunction affine(&space);
  FunctionCoefficient exact(affine_value);
  affine.ProjectCoefficient(exact);
  require(diffusion_adaptivity::estimate(affine).Normlinf() < 1e-12,
          "gradient recovery missed a globally affine field");
}
} // namespace

int main() try {
  Device device("cpu");
  H1_FECollection basis(1, 2);
  auto uniform = l_domain();
  std::cout << std::setprecision(10)
            << "phase,elements,true_dofs,free_dofs,energy_error,estimate\n";
  std::array<Sample, 5> uniform_history;
  for (int level = 0; level < 5; ++level) {
    FiniteElementSpace space(&uniform, &basis);
    GridFunction field(&space);
    field = 0.;
    uniform_history[level] = solve(field, "uniform");
    if (level != 0)
      require(uniform_history[level].error < uniform_history[level - 1].error,
              "uniform error did not decrease");
    if (level < 4)
      uniform.UniformRefinement();
  }

  auto adaptive = l_domain();
  FiniteElementSpace space(&adaptive, &basis);
  GridFunction field(&space);
  field = 0.;
  require(!diffusion_adaptivity::refine(field, .65), "zero field triggered refinement");
  require(!diffusion_adaptivity::coarsen(field, 1.), "root cells without siblings were coarsened");
  affine_patch(space);

  std::array<Sample, 9> adaptive_history;
  adaptive_history[0] = solve(field, "adaptive");
  for (int level = 1; level < 9; ++level) {
    require(diffusion_adaptivity::refine(field, .65), "adaptive marking selected no elements");
    adaptive_history[level] = solve(field, "adaptive");
    require(adaptive_history[level].dofs > adaptive_history[level - 1].dofs &&
                adaptive_history[level].error < adaptive_history[level - 1].error,
            "adaptive refinement did not decrease error at increasing DOFs");
  }
  affine_patch(space);

  const auto best_uniform = uniform_history.back();
  const auto cheaper = std::find_if(adaptive_history.begin(), adaptive_history.end(),
                                    [&](Sample row) { return row.error <= best_uniform.error; });
  require(cheaper != adaptive_history.end() && cheaper->dofs < .75 * best_uniform.dofs,
          "adaptive case did not reach the uniform accuracy with fewer DOFs");
  const auto fine = adaptive_history.back();
  require(diffusion_adaptivity::coarsen(field, .2 * fine.estimate),
          "no complete sibling group could be coarsened");
  affine_patch(space);
  const auto coarse = solve(field, "coarsened");
  require(coarse.dofs < fine.dofs && coarse.error <= 1.5 * fine.error,
          "coarsening did not save DOFs within its error budget");
  require(diffusion_adaptivity::refine(field, .65), "refinement after coarsening made no progress");
  const auto recovered = solve(field, "readapted");
  require(recovered.error < coarse.error, "readaptation did not reduce error");

  FunctionCoefficient affine(affine_value);
  field.ProjectCoefficient(affine);
  require(diffusion_adaptivity::coarsen(field, .2 * fine.estimate),
          "affine transfer did not coarsen");
  const double transfer_error = field.ComputeL2Error(affine);
  require(transfer_error < 1e-12, "coarsening failed to preserve the affine field");
  std::cout << "affine coarsening transfer L2 error " << transfer_error << '\n';
  std::cout << "uniform target reached with " << cheaper->dofs << " adaptive DOFs vs "
            << best_uniform.dofs << " uniform DOFs\n";
  std::cout << "PASS Q1 gradient recovery, error-versus-DOFs, coarsening and readaptation\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
