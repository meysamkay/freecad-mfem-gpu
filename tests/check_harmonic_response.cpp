// SPDX-License-Identifier: MIT
#include "harmonic_response.hpp"

#include <complex>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace modal;
using Complex = std::complex<double>;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

Complex value(const Phasor &response, int dof) { return {response.real[dof], response.imag[dof]}; }

struct Errors {
  double amplitude = 0, phase = 0;

  void compare(Complex actual, double exact_amplitude, double exact_phase) {
    require(std::isfinite(actual.real()) && std::isfinite(actual.imag()), "nonfinite harmonic response");
    amplitude = std::max(amplitude, std::abs(std::abs(actual) / exact_amplitude - 1));
    phase = std::max(phase, std::abs(std::remainder(std::arg(actual) - exact_phase, 2 * std::acos(-1.))));
  }
};

void single_mode(Errors &errors) {
  constexpr double mass = 2, stiffness = 200, omega0 = 10, zeta = .05, force = 5;
  const double peak_ratio = std::sqrt(1 - 2 * zeta * zeta);
  const RayleighDamping damping{.6, .004}; // C = 2 zeta m omega0 = 2.
  mfem::DenseMatrix K(1), M(1);
  K(0, 0) = stiffness;
  M(0, 0) = mass;
  const Phasor load{mfem::Vector({force}), mfem::Vector({0.})};
  double peak = 0;
  for (double ratio : {0., .8, .95, peak_ratio, 1., 1.05, 1.25}) {
    const auto u = value(harmonic_response(K, M, damping, ratio * omega0, load), 0);
    const double in_phase = 1 - ratio * ratio, quadrature = 2 * zeta * ratio;
    const double expected = (force / stiffness) / std::hypot(in_phase, quadrature);
    errors.compare(u, expected, -std::atan2(quadrature, in_phase));
    if (ratio == peak_ratio)
      peak = std::abs(u);
    else
      require(std::abs(u) < (force / stiffness) / (2 * zeta * std::sqrt(1 - zeta * zeta)),
              "Harmonic amplitude exceeded the exact resonance peak");
    require(ratio == 0. ? u.imag() == 0. : u.imag() < 0., "Invalid phase lag for a positive harmonic force");
    std::cout << "Frequency ratio " << ratio << ", amplitude " << std::abs(u) << " mm, phase " << std::arg(u)
              << " rad\n";
  }
  require(std::abs(peak - (force / stiffness) / (2 * zeta * std::sqrt(1 - zeta * zeta))) <= 1e-12,
          "Harmonic resonance peak differs from the closed form");
  try {
    harmonic_response(K, M, {}, omega0, load);
    throw std::logic_error("exact undamped resonance was accepted");
  } catch (const std::runtime_error &error) {
    require(std::string_view(error.what()).find("Singular") != std::string_view::npos, error.what());
  }
  try {
    harmonic_response(K, M, {-1., 0.}, omega0, load);
    throw std::logic_error("negative damping was accepted");
  } catch (const std::invalid_argument &) {
  }
}

double coupled_modes(Errors &errors) {
  // q0 = x0+x1 and q1 = x0 diagonalize both matrices, giving
  // unit modal masses and 5 and 13 rad/s natural frequencies.
  constexpr double k0 = 25, k1 = 169;
  mfem::DenseMatrix K(2), M(2);
  M(0, 0) = 2;
  M(0, 1) = M(1, 0) = M(1, 1) = 1;
  K(0, 0) = k0 + k1;
  K(0, 1) = K(1, 0) = K(1, 1) = k0;
  constexpr RayleighDamping damping{.12, .008};
  const Phasor load{mfem::Vector({2., -1.}), mfem::Vector({.5, .7})};
  const Complex f0 = value(load, 0), f1 = value(load, 1);
  double residual = 0;
  for (double omega : {4.9, 5., 5.1, 12.8, 13., 13.2}) {
    const auto response = harmonic_response(K, M, damping, omega, load);
    const auto denominator = [&](double k) { return Complex(k - omega * omega, omega * (.12 + .008 * k)); };
    const Complex q0 = f1 / denominator(k0), q1 = (f0 - f1) / denominator(k1);
    const Complex reference[] = {q1, q0 - q1};
    for (int i = 0; i < 2; ++i) {
      errors.compare(value(response, i), std::abs(reference[i]), std::arg(reference[i]));
      Complex calculated;
      for (int j = 0; j < 2; ++j) {
        const Complex entry(K(i, j) - omega * omega * M(i, j), omega * (.12 * M(i, j) + .008 * K(i, j)));
        calculated += entry * value(response, j);
      }
      residual = std::max(residual, std::abs(calculated - value(load, i)));
    }
  }
  return residual;
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  Errors errors;
  single_mode(errors);
  const double residual = coupled_modes(errors);
  std::cout << "Maximum relative amplitude error " << errors.amplitude << ", phase error " << errors.phase
            << " rad, coupled dynamic residual " << residual << " N\n";
  require(errors.amplitude <= 1e-12 && errors.phase <= 1e-12 && residual <= 1e-11,
          "Harmonic amplitude, phase or dynamic equilibrium failed");
  std::cout << "PASS damped harmonic amplitude and phase through resonance\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
