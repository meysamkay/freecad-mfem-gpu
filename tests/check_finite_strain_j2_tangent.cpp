// SPDX-License-Identifier: MIT
#include "finite_strain_j2.hpp"

#include <iomanip>
#include <iostream>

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

mfem::DenseMatrix diagonal(double x, double y = 1, double z = 1) {
  return matrix({x, 0, 0, 0, y, 0, 0, 0, z});
}

mfem::DenseMatrix first_piola(const mfem::DenseMatrix &F, const Response &response) {
  mfem::DenseMatrix inverse_F(3), P(3);
  mfem::CalcInverse(F, inverse_F);
  mfem::MultABt(detail::tensor_matrix(response.kirchhoff_stress_MPa), inverse_F, P);
  return P;
}

double check_difference(const Material &material, const mfem::DenseMatrix &F, const State &committed,
                        const mfem::DenseMatrix &direction, double h, bool plastic) {
  mfem::DenseMatrix plus(F), minus(F);
  plus.Add(h, direction);
  minus.Add(-h, direction);
  const auto a = material.evaluate(plus, committed), b = material.evaluate(minus, committed);
  require((a.state.equivalent_plastic_strain > committed.equivalent_plastic_strain) == plastic &&
              (b.state.equivalent_plastic_strain > committed.equivalent_plastic_strain) == plastic,
          "directional difference crossed a yield branch");
  auto difference = first_piola(plus, a);
  difference -= first_piola(minus, b);
  difference *= 1 / (2 * h);
  const auto analytic = material.first_piola_tangent_action(F, committed, direction);
  difference -= analytic;
  return difference.FNorm() / analytic.FNorm();
}

void check_material(const Material &material) {
  const auto committed = material.evaluate(matrix({1.05, 0.07, 0, 0, 0.98, 0.03, 0, 0, 1.01}), {}).state;
  const auto F = matrix({1.13, 0.10, 0.02, -0.04, 0.95, 0.08, 0.05, 0.02, 1.02});
  const auto dF = matrix({0.21, -0.17, 0.31, 0.37, -0.22, 0.15, -0.14, 0.27, 0.11});
  const double coarse = check_difference(material, F, committed, dF, 1e-3, true);
  const double medium = check_difference(material, F, committed, dF, 1e-4, true);
  const double fine = check_difference(material, F, committed, dF, 1e-5, true);
  const double repeated = check_difference(material, diagonal(1.08, 0.97, 0.97), {}, dF, 1e-6, true);
  const double elastic = check_difference(material, diagonal(1), {}, dF, 1e-6, false);
  std::cout << "Relative first Piola action errors, preloaded plastic h=1e-3 " << coarse
            << ", h=1e-4 " << medium << ", h=1e-5 " << fine << ", repeated plastic stretches " << repeated
            << ", elastic identity " << elastic << '\n';
  require(fine <= 1e-8 && medium < coarse / 20 && fine < medium && repeated <= 1e-8 && elastic <= 1e-8,
          "finite-strain consistent tangent disagrees with directional differences");
}

// One right Tet4. The x-axis vertex can move along x and all other DOFs
// are fixed. The constant deformation has Fxx = 1 + u/L, and the force
// on the free DOF is (reference volume / L) times Pxx.
constexpr double L = 10, area = L * L / 6;

State solve_increment(const Material &material, const State &committed, double load, double &u, int step) {
  std::cout << "Tet4 increment " << step << " residuals N";
  for (int iteration = 0; iteration <= 12; ++iteration) {
    const auto F = diagonal(1 + u / L);
    const auto response = material.evaluate(F, committed);
    const double residual = area * first_piola(F, response)(0, 0) - load;
    std::cout << ' ' << std::abs(residual);
    if (std::abs(residual) <= 1e-8) {
      std::cout << '\n';
      return response.state;
    }
    const double stiffness = area * material.first_piola_tangent_action(F, committed, diagonal(1 / L, 0, 0))(0, 0);
    require(stiffness > 0, "nonpositive constrained Tet4 stiffness");
    u -= residual / stiffness;
  }
  throw std::runtime_error("finite-strain Tet4 Newton solve did not converge");
}

void check_structure(const Material &material) {
  const double stretches[] = {1.0005, 1.06, 1.14, 1.139};
  double u = 0, alpha = 0, axial_plastic = 0, displacement_error = 0, state_error = 0;
  State committed;
  int step = 0;
  for (const double stretch : stretches) {
    // Independent scalar coaxial solution. The total volume change is elastic
    // and the two lateral plastic log strains equal -axial_plastic / 2.
    const double axial_deviator = (2.0 / 3) * std::log(stretch) - axial_plastic;
    const double increment = std::max(0.0, 3 * G * std::abs(axial_deviator) - yield - H * alpha) / (3 * G + H);
    const double signed_increment = std::copysign(increment, axial_deviator);
    const double tau = K * std::log(stretch) + 2 * G * (axial_deviator - signed_increment);
    axial_plastic += signed_increment;
    alpha += increment;
    const auto updated = solve_increment(material, committed, area * tau / stretch, u, ++step);
    require((updated.equivalent_plastic_strain > committed.equivalent_plastic_strain) == (increment > 0),
            "structural update took the wrong yield branch");
    committed = updated;
    displacement_error = std::max(displacement_error, std::abs(u - L * (stretch - 1)));
    const SymmetricTensor metric{std::exp(-2 * axial_plastic), std::exp(axial_plastic),
                                 std::exp(axial_plastic), 0, 0, 0};
    for (int i = 0; i < 6; ++i)
      state_error = std::max(state_error, std::abs(committed.inverse_plastic_metric[i] - metric[i]));
    state_error = std::max(state_error, std::abs(committed.equivalent_plastic_strain - alpha));
  }
  std::cout << "Tet4 displacement error " << displacement_error << " mm, state error " << state_error << '\n';
  require(displacement_error <= 1e-11 && state_error <= 1e-12, "Tet4 solve disagrees with the coaxial reference");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  const Material material(E, nu, yield, H);
  check_material(material);
  check_structure(material);
  std::cout << "PASS finite-strain J2 first Piola tangent and Tet4 structural reference\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
