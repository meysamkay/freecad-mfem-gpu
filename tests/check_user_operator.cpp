// SPDX-License-Identifier: MIT
#include "line_elements_device.hpp"
#include "user_operator.hpp"

#include <array>
#include <iomanip>
#include <iostream>

namespace {
using user_operator::Device;
using user_operator::ElementOperator;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

template <typename Error, typename Function> void rejects(Function run, std::string_view message) {
  try {
    run();
  } catch (const Error &error) {
    require(std::string_view(error.what()).find(message) != std::string_view::npos,
            "wrong user-operator error");
    return;
  }
  throw std::runtime_error("invalid user-operator request was accepted");
}

double difference(const mfem::Vector &a, const mfem::Vector &b) {
  mfem::Vector delta(a);
  delta -= b;
  require(delta.CheckFinite() == 0, "nonfinite operator comparison");
  return delta.Normlinf();
}

mfem::DenseMatrix built_in(const line_elements::Vector &axis, double axial, double transverse) {
  // Superpose built-in directional springs in the three Cartesian directions
  // and the extra stiffness along the connector axis.
  auto full = line_elements::connector_stiffness(axis, axial - transverse, 0.);
  for (const auto &component :
       std::array<line_elements::Vector, 3>{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}})
    full += line_elements::connector_stiffness(component, transverse, 0.);
  const int translations[] = {0, 1, 2, 6, 7, 8};
  mfem::DenseMatrix local(6);
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      local(i, j) = full(translations[i], translations[j]);
  return local;
}
} // namespace

int main(int argc, char **argv) try {
  require(argc == 3, "usage: check_user_operator extension.so incompatible-version.so");
  mfem::Device cpu("cpu");
  const line_elements::Vector axis{2., -3., 6.};
  constexpr double axial = 77., transverse = 23.;
  const std::vector<double> parameters{axis[0], axis[1], axis[2], axial, transverse};
  const ElementOperator extension(argv[1], parameters);
  require(extension.abi_version() == MFG_USER_OPERATOR_ABI_V1 &&
              extension.id() == "fixture.transverse_connector.1" &&
              extension.parameter_count() == 5 && extension.Width() == 6 &&
              extension.Height() == 6 && extension.supported_devices() == MFG_USER_OPERATOR_CPU &&
              extension.GetMemoryClass() == mfem::MemoryClass::HOST &&
              extension.supports(Device::cpu) && !extension.supports(Device::cuda),
          "unexpected user-operator metadata or device capabilities");
  std::cout << "operator " << extension.id() << ", ABI " << extension.abi_version() << ", "
            << extension.Width() << " DOFs, supported devices: cpu\n";
  rejects<std::invalid_argument>(
      [&] { ElementOperator unsupported(argv[1], parameters, Device::cuda); }, "unsupported");
  rejects<std::runtime_error>([&] { ElementOperator wrong(argv[2], parameters); }, "ABI version");
  rejects<std::invalid_argument>([&] { ElementOperator wrong(argv[1], {}); }, "parameter array");

  const auto reference = built_in(axis, axial, transverse);
  mfem::Vector x(6), observed(6), expected(6);
  double matrix_error = 0.;
  for (int j = 0; j < 6; ++j) {
    x = 0.;
    x[j] = 1.;
    extension.Mult(x, observed);
    reference.Mult(x, expected);
    matrix_error = std::max(matrix_error, difference(observed, expected));
  }
  mfem::Vector motion{.125, -.375, .25, .125, -.375, .25};
  extension.Mult(motion, observed);
  require(observed.Normlinf() == 0., "uniform translation generated connector force");
  require(matrix_error <= 1e-12, "extension action differs from built-in CPU assembly");

  // Solve against the matrix-free extension, then compare with an assembled
  // CPU solve and validate the force delivered at the clamped end.
  const multipoint_constraints::Elimination clamps(6, {{0, {}}, {1, {}}, {2, {}}});
  const line_elements::device::ReducedOperator reduced(extension, clamps);
  mfem::Vector load{0., 0., 0., 13., -8., 16.};
  mfem::Vector rhs(3), q(3), reference_q(3), state(6), residual(6);
  reduced.reduce_load(load, rhs);
  const auto assembled = clamps.reduce(reference, load);
  mfem::CGSolver solver;
  solver.SetOperator(reduced);
  solver.SetRelTol(1e-13);
  solver.SetAbsTol(1e-14);
  solver.SetMaxIter(20);
  solver.SetPrintLevel(-1);
  solver.Mult(rhs, q);
  require(solver.GetConverged() && solver.GetNumIterations() > 0, "user-operator CPU solve failed");
  mfem::DenseMatrixInverse(assembled.stiffness, true)
      .Mult(assembled.load.HostRead(), reference_q.HostWrite());
  reduced.expand(q, state);
  extension.Mult(state, residual);
  residual -= load;
  const auto reactions = clamps.reactions(residual);
  const mfem::Vector analytic_reactions{-13., 8., -16.};
  const double displacement_error = difference(state, clamps.expand(reference_q));
  const double reaction_error = difference(reactions, analytic_reactions);
  const double free_residual =
      std::max({std::abs(residual[3]), std::abs(residual[4]), std::abs(residual[5])});
  require(displacement_error <= 1e-13 && reaction_error <= 1e-12 && free_residual <= 1e-12,
          "user-operator displacement, reactions or residual failed");

  const ElementOperator bad_axis(argv[1], {0., 0., 0., axial, transverse});
  observed = 19.;
  rejects<std::invalid_argument>([&] { bad_axis.Mult(x, observed); }, "rejected its input");
  expected = 19.;
  require(difference(observed, expected) == 0., "failed extension action published output");

  std::cout << std::setprecision(12) << "matrix action error " << matrix_error
            << " N, displacement error " << displacement_error << " mm, reaction error "
            << reaction_error << " N, free residual " << free_residual << " N, iterations "
            << solver.GetNumIterations() << '\n';
  std::cout << "PASS C user operator ABI, CPU connector reference and capability reporting\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
