// SPDX-License-Identifier: MIT
#include "implicit_time_step.hpp"

#include <algorithm>
#include <complex>
#include <iomanip>
#include <iostream>

namespace {
using transient::ImplicitScheme;
using transient::State;
using Complex = std::complex<double>;
constexpr double mass = 2, stiffness = 200, damping = 2.4, frequency = 9.5, forcing = 5;
constexpr double u0 = .1, v0 = .4;
const double pi = std::acos(-1.), decay = damping / (2 * mass);
const double damped_frequency = std::sqrt(stiffness / mass - decay * decay);
const Complex steady = forcing / Complex(stiffness - mass * frequency * frequency, damping * frequency);
const double A = u0 - steady.real(), B = (v0 + frequency * steady.imag() + decay * A) / damped_frequency;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

double energy(double u, double v) { return .5 * (stiffness * u * u + mass * v * v); }

struct Errors {
  double displacement = 0, energy = 0, balance = 0, phase = 0, amplitude = 0;
};

Errors run(const char *name, const ImplicitScheme &scheme, int steps_per_cycle) {
  mfem::DenseMatrix M(1), K(1);
  M(0, 0) = mass;
  K(0, 0) = stiffness;
  constexpr modal::RayleighDamping coefficients{.4, .008};
  mfem::Vector f({forcing}), end(1);
  State state = transient::initialize(M, K, coefficients, mfem::Vector({u0}), mfem::Vector({v0}), f);
  require(state.displacement[0] == u0 && state.velocity[0] == v0 &&
          std::abs(state.acceleration[0] - (forcing - damping * v0 - stiffness * u0) / mass) <= 1e-14,
          "Initial acceleration is not in damped equilibrium");
  const int steps = 8 * steps_per_cycle;
  const double dt = 2 * pi / (frequency * steps_per_cycle), initial_energy = energy(u0, v0);
  double work = 0, loss = 0;
  Complex fitted;
  Errors error;
  for (int i = 1; i <= steps; ++i) {
    const double time = i * dt;
    const auto carrier = std::polar(1., frequency * time);
    end[0] = forcing * carrier.real();
    const auto next = scheme.advance(M, K, dt, state, coefficients, f, end);
    const double u = next.displacement[0], v = next.velocity[0];
    const double c = std::cos(damped_frequency * time), s = std::sin(damped_frequency * time);
    const double envelope = std::exp(-decay * time), transient = envelope * (A * c + B * s);
    const double transient_velocity = envelope * damped_frequency * (-A * s + B * c) - decay * transient;
    const Complex particular = steady * carrier;
    const double exact_energy = energy(transient + particular.real(), transient_velocity - frequency * particular.imag());
    const double actual_energy = energy(u, v);
    error.displacement = std::max(error.displacement, std::abs(u - transient - particular.real()));
    error.energy = std::max(error.energy, std::abs(actual_energy - exact_energy) / std::max(1., exact_energy));
    const double average_velocity = .5 * (state.velocity[0] + v);
    loss += dt * damping * average_velocity * average_velocity;
    work += .5 * (f[0] + end[0]) * (u - state.displacement[0]);
    error.balance = std::max(error.balance, std::abs(actual_energy - initial_energy + loss - work));
    if (i > steps - steps_per_cycle)
      fitted += (u - transient) * std::conj(carrier);
    state = next;
    f = end;
  }
  fitted *= 2. / steps_per_cycle;
  error.phase = std::abs(std::arg(fitted / steady));
  error.amplitude = std::abs(std::abs(fitted) / std::abs(steady) - 1);
  std::cout << name << ", " << steps_per_cycle << " steps/cycle, max displacement error " << error.displacement
            << " mm, scaled energy error " << error.energy << ", work balance " << error.balance
            << " N mm, phase " << std::arg(fitted) << " rad (reference " << std::arg(steady)
            << "), phase error " << error.phase << " rad, relative amplitude error " << error.amplitude << '\n';
  return error;
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  const auto newmark = ImplicitScheme::newmark(), alpha = ImplicitScheme::generalized_alpha(.5);
  const auto coarse_n = run("Newmark", newmark, 160), fine_n = run("Newmark", newmark, 320);
  const auto coarse_a = run("Generalized-alpha", alpha, 160), fine_a = run("Generalized-alpha", alpha, 320);
  for (const auto &[coarse, fine] : {std::pair{coarse_n, fine_n}, std::pair{coarse_a, fine_a}}) {
    require(coarse.displacement / fine.displacement >= 3.8 && coarse.displacement / fine.displacement <= 4.2 &&
            fine.displacement <= 1.5e-4 && fine.energy <= .001 && fine.phase <= .001 &&
            fine.amplitude <= .001, "Forced response failed analytical refinement, energy or phase");
  }
  require(fine_n.balance <= 1e-10 && fine_a.balance <= .001 &&
          fine_a.balance < coarse_a.balance, "Transient energy did not match external work and damping");
  std::cout << "PASS forced transient initial conditions, Rayleigh energy and phase\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
