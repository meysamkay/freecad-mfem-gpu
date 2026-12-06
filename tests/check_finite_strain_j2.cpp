// SPDX-License-Identifier: MIT
#include "finite_strain_j2.hpp"

#include <iomanip>
#include <iostream>
#include <iterator>
#include <utility>

namespace {
using namespace finite_strain_j2;
constexpr double E = 210000, nu = 0.3, yield = 250, H = 1800;
constexpr double G = E / (2 * (1 + nu)), K = E / (3 * (1 - 2 * nu));

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

mfem::DenseMatrix matrix(const std::array<double, 9> &rows) {
  mfem::DenseMatrix result(3);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      result(i, j) = rows[3 * i + j];
  return result;
}

mfem::DenseMatrix diagonal_stretch(double axial_log_strain, double log_volume = 0) {
  const double axial = std::exp(axial_log_strain + log_volume / 3);
  const double lateral = std::exp(-axial_log_strain / 2 + log_volume / 3);
  return matrix({axial, 0, 0, 0, lateral, 0, 0, 0, lateral});
}

double tensor_error(const SymmetricTensor &a, const SymmetricTensor &b) {
  double error = 0;
  for (int i = 0; i < 6; ++i)
    error = std::max(error, std::abs(a[i] - b[i]));
  return error;
}

double determinant(const SymmetricTensor &m) {
  const auto &[xx, yy, zz, xy, xz, yz] = m;
  return xx * yy * zz + 2 * xy * xz * yz - xx * yz * yz - yy * xz * xz - zz * xy * xy;
}

void check_coaxial(const Material &material) {
  constexpr double axial = 0.06, log_volume = 0.12;
  constexpr double alpha = (3 * G * axial - yield) / (3 * G + H);
  constexpr double radius = yield + H * alpha;
  const SymmetricTensor expected_metric{std::exp(-2 * alpha), std::exp(alpha), std::exp(alpha), 0, 0, 0};
  const SymmetricTensor expected_stress{2 * radius / 3, -radius / 3, -radius / 3, 0, 0, 0};
  const State virgin;
  const auto returned = material.evaluate(diagonal_stretch(axial), virgin);
  auto pressurized_stress = expected_stress;
  for (int i = 0; i < 3; ++i)
    pressurized_stress[i] += K * log_volume;
  const auto pressurized = material.evaluate(diagonal_stretch(axial, log_volume), virgin);
  const double metric_error = std::max(tensor_error(returned.state.inverse_plastic_metric, expected_metric),
                                       tensor_error(pressurized.state.inverse_plastic_metric, expected_metric));
  const double stress_error = std::max(tensor_error(returned.kirchhoff_stress_MPa, expected_stress),
                                       tensor_error(pressurized.kirchhoff_stress_MPa, pressurized_stress));
  require(metric_error <= 1e-12 && stress_error <= 1e-8 &&
              std::abs(returned.state.equivalent_plastic_strain - alpha) <= 1e-13 &&
              std::abs(pressurized.state.equivalent_plastic_strain - alpha) <= 1e-13,
          "coaxial return disagrees with the closed-form reference");
  const auto unloaded = material.evaluate(diagonal_stretch(alpha), returned.state);
  require(tensor_error(unloaded.kirchhoff_stress_MPa, {}) <= 1e-8 &&
              unloaded.state.inverse_plastic_metric == returned.state.inverse_plastic_metric &&
              unloaded.state.equivalent_plastic_strain == returned.state.equivalent_plastic_strain,
          "elastic unloading did not preserve the plastic metric");
  require(virgin.inverse_plastic_metric == State{}.inverse_plastic_metric && virgin.equivalent_plastic_strain == 0,
          "trial update changed the committed state");
  std::cout << "Coaxial stress error " << stress_error << " MPa, plastic metric error " << metric_error
            << ", equivalent plastic strain " << returned.state.equivalent_plastic_strain << '\n';
}

void check_objectivity(const Material &material) {
  const auto Q = matrix({0.36, -0.8, 0.48, 0.48, 0.6, 0.64, -0.8, 0, 0.6});
  mfem::DenseMatrix Qt(Q);
  Qt.Transpose();
  require(tensor_error(material.evaluate(Q, {}).kirchhoff_stress_MPa, {}) <= 1e-8,
          "virgin rigid rotation produced stress");
  const mfem::DenseMatrix path[] = {
      diagonal_stretch(0.04),
      matrix({1.08, 0.12, 0, -0.02, 0.95, 0.11, 0.03, 0, 1.02}),
      matrix({0.94, -0.13, 0.05, 0.04, 1.02, -0.11, 0.01, 0.04, 1.14})};
  State base, moved;
  double stress_error = 0, metric_error = 0, alpha_error = 0, volume_error = 0;
  for (std::size_t step = 0; step < std::size(path); ++step) {
    const auto &rotation = step % 2 == 0 ? Q : Qt;
    mfem::DenseMatrix rotated_f(3), work(3), expected(3);
    mfem::Mult(rotation, path[step], rotated_f);
    const auto a = material.evaluate(path[step], base);
    const auto b = material.evaluate(rotated_f, moved);
    mfem::Mult(rotation, detail::tensor_matrix(a.kirchhoff_stress_MPa), work);
    mfem::MultABt(work, rotation, expected);
    const SymmetricTensor rotated_stress{expected(0, 0), expected(1, 1), expected(2, 2),
                                        expected(0, 1), expected(0, 2), expected(1, 2)};
    stress_error = std::max(stress_error, tensor_error(rotated_stress, b.kirchhoff_stress_MPa));
    metric_error = std::max(metric_error, tensor_error(a.state.inverse_plastic_metric, b.state.inverse_plastic_metric));
    alpha_error = std::max(alpha_error, std::abs(a.state.equivalent_plastic_strain - b.state.equivalent_plastic_strain));
    for (const auto *state : {&a.state, &b.state})
      volume_error = std::max(volume_error, std::abs(determinant(state->inverse_plastic_metric) - 1));
    require(a.state.equivalent_plastic_strain > base.equivalent_plastic_strain, "deformation path did not yield");
    base = a.state;
    moved = b.state;
  }
  require(stress_error <= 1e-8 && metric_error <= 1e-12 && alpha_error <= 1e-13 && volume_error <= 1e-12 &&
              std::abs(base.inverse_plastic_metric[3]) > 1e-3, "finite-strain objectivity or plastic volume check failed");
  std::cout << "Superposed rotation stress error " << stress_error << " MPa, metric error " << metric_error
            << ", equivalent strain error " << alpha_error << ", max |det(Cp^-1) - 1| " << volume_error << '\n';
}

void check_invalid(const Material &material) {
  State invalid;
  invalid.inverse_plastic_metric = {-1, -1, 1, 0, 0, 0}; // Unit determinant, indefinite.
  State dilated;
  dilated.inverse_plastic_metric[0] = 1.1;
  const auto inverted = matrix({-1, 0, 0, 0, 1, 0, 0, 0, 1});
  int rejected = 0;
  for (const auto &pair : {std::make_pair(inverted, State{}), std::make_pair(diagonal_stretch(0), invalid),
                           std::make_pair(diagonal_stretch(0), dilated)}) {
    try {
      material.evaluate(pair.first, pair.second);
    } catch (const std::invalid_argument &) {
      ++rejected;
    }
  }
  require(rejected == 3, "invalid deformation or plastic metric was accepted");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  const Material material(E, nu, yield, H);
  check_coaxial(material);
  check_objectivity(material);
  check_invalid(material);
  std::cout << "PASS finite-strain J2 objectivity and isochoric plastic flow\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
