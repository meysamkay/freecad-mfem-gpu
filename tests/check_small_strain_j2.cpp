// SPDX-License-Identifier: MIT
#include "small_strain_j2.hpp"

#include <iomanip>
#include <iostream>
#include <iterator>

namespace {
using namespace small_strain_j2;
constexpr double E = 210000, nu = 0.3, yield = 250, H = 1800;
constexpr double stress_tolerance = 1e-9, strain_tolerance = 1e-13;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

void uniaxial_reference(const Material &material) {
  constexpr double peak_strain = 0.008;
  constexpr double peak_plastic = (E * peak_strain - yield) / (E + H);
  constexpr std::size_t peak = 5;
  const double path[] = {0, 0.0006, yield / E, 0.002, 0.004, peak_strain,
                         0.0075, 0.007, peak_plastic, 0.006, 0.0056};
  State accepted;
  double stress_error = 0, strain_error = 0, peak_stress = 0, first_unload = 0;
  std::cout << "axial_strain stress_MPa reference_MPa equivalent_plastic_strain reference_plastic_strain\n";
  for (std::size_t i = 0; i < std::size(path); ++i) {
    const double axial = path[i];
    // The independent scalar law imposes zero transverse stress using the
    // uniaxial flow rule and elastic Poisson contraction.
    const double plastic = i <= peak ? std::max(0.0, (E * axial - yield) / (E + H)) : peak_plastic;
    const double stress = E * (axial - plastic);
    const double lateral = -nu * stress / E - plastic / 2;
    const auto trial = material.evaluate({axial, lateral, lateral, 0, 0, 0}, accepted);
    const auto &p = trial.state.plastic_strain;
    const double alpha = trial.state.equivalent_plastic_strain;
    stress_error = std::max({stress_error, std::abs(trial.stress_MPa[0] - stress),
                             std::abs(trial.stress_MPa[1]), std::abs(trial.stress_MPa[2])});
    strain_error = std::max({strain_error, std::abs(alpha - plastic), std::abs(p[0] - plastic),
                             std::abs(p[1] + plastic / 2), std::abs(p[2] + plastic / 2)});
    require(alpha >= accepted.equivalent_plastic_strain, "accumulated equivalent strain decreased");
    require(std::abs(p[0] + p[1] + p[2]) <= strain_tolerance, "plastic flow changed volume");
    if (i == peak)
      peak_stress = trial.stress_MPa[0];
    if (i == peak + 1)
      first_unload = trial.stress_MPa[0];
    if (i > peak)
      require(trial.state.plastic_strain == accepted.plastic_strain &&
                  alpha == accepted.equivalent_plastic_strain,
              "elastic unloading changed accepted plastic state");
    accepted = trial.state;
    std::cout << axial << ' ' << trial.stress_MPa[0] << ' ' << stress << ' ' << alpha << ' ' << plastic << '\n';
  }
  const double slope = (peak_stress - first_unload) / (path[peak] - path[peak + 1]);
  require(stress_error <= stress_tolerance && strain_error <= strain_tolerance,
          "uniaxial loading/unloading disagrees with the reference curve");
  require(std::abs(slope - E) <= 1e-6, "wrong elastic unloading slope");
  std::cout << "Maximum stress error " << stress_error << " MPa, maximum strain error " << strain_error
            << ", unloading slope " << slope << " MPa\n";
}

void shear_reference(double hardening) {
  const Material material(E, nu, yield, hardening);
  constexpr double normal_strain = 0.001, tensor_shear = 0.003;
  constexpr double G = E / (2 * (1 + nu));
  const double alpha = (2 * G * tensor_shear * std::sqrt(3.0) - yield) / (3 * G + hardening);
  const double tau = (yield + hardening * alpha) / std::sqrt(3.0);
  const double pressure = E * normal_strain / (1 - 2 * nu);
  const State virgin;
  const auto trial = material.evaluate({normal_strain, normal_strain, normal_strain, tensor_shear, 0, 0}, virgin);
  require(std::abs(trial.stress_MPa[3] - tau) <= stress_tolerance &&
              std::abs(trial.state.plastic_strain[3] - std::sqrt(3.0) * alpha / 2) <= strain_tolerance &&
              std::abs(trial.state.equivalent_plastic_strain - alpha) <= strain_tolerance,
          "tensor-shear return disagrees with von Mises reference");
  for (int i = 0; i < 3; ++i)
    require(std::abs(trial.stress_MPa[i] - pressure) <= stress_tolerance,
            "radial return changed hydrostatic stress");
  require(virgin.equivalent_plastic_strain == 0 && virgin.plastic_strain == SymmetricTensor{},
          "material trial mutated the committed state");
}
} // namespace

int main() try {
  std::cout << std::setprecision(15);
  uniaxial_reference(Material(E, nu, yield, H));
  shear_reference(H);
  shear_reference(0);
  std::cout << "PASS small-strain J2 uniaxial loading/unloading and tensor-shear return\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
