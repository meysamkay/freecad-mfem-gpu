// SPDX-License-Identifier: MIT
#include "implicit_time_step.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>

extern "C" void dgeev_(const char *, const char *, const int *, double *, const int *,
                       double *, double *, double *, const int *, double *, const int *,
                       double *, const int *, int *);

namespace {
using transient::ImplicitScheme;
using transient::State;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

double energy(const State &state, const mfem::DenseMatrix &M, const mfem::DenseMatrix &K) {
  mfem::Vector force(2);
  K.Mult(state.displacement, force);
  const double elastic = state.displacement * force;
  M.Mult(state.velocity, force);
  return .5 * (elastic + state.velocity * force);
}

struct Errors {
  double displacement = 0, velocity = 0, energy = 0;
};

Errors free_vibration(const ImplicitScheme &scheme, int steps, const char *name, bool conservative) {
  // q = (u0 + u1, u0) diagonalizes M and K into two free oscillators.
  constexpr double omega[] = {3., 7.}, initial[] = {.8, -.4}, velocity[] = {.2, .5};
  const double a[] = {-omega[0] * omega[0] * initial[0], -omega[1] * omega[1] * initial[1]};
  mfem::DenseMatrix M(2), K(2);
  M(0, 0) = 2;
  M(0, 1) = M(1, 0) = M(1, 1) = 1;
  K(0, 0) = 58;
  K(0, 1) = K(1, 0) = K(1, 1) = 9;
  State state{mfem::Vector({initial[1], initial[0] - initial[1]}),
              mfem::Vector({velocity[1], velocity[0] - velocity[1]}),
              mfem::Vector({a[1], a[0] - a[1]})};
  const double dt = 2. / steps, starting_energy = energy(state, M, K);
  Errors errors;
  for (int i = 1; i <= steps; ++i) {
    const auto next = scheme.advance(M, K, dt, state);
    if (conservative) {
      mfem::Vector force(2), inertia(2);
      K.Mult(next.displacement, force);
      M.Mult(next.acceleration, inertia);
      force += inertia;
      require(force.Normlinf() <= 1e-12, "Newmark acceleration does not satisfy equilibrium");
    }
    const double time = i * dt;
    const double q[] = {next.displacement[0] + next.displacement[1], next.displacement[0]};
    const double v[] = {next.velocity[0] + next.velocity[1], next.velocity[0]};
    for (int mode = 0; mode < 2; ++mode) {
      const double c = std::cos(time * omega[mode]), s = std::sin(time * omega[mode]);
      errors.displacement = std::max(errors.displacement, std::abs(q[mode] -
          (initial[mode] * c + velocity[mode] * s / omega[mode])));
      errors.velocity = std::max(errors.velocity, std::abs(v[mode] -
          (velocity[mode] * c - initial[mode] * omega[mode] * s)));
    }
    errors.energy = std::max(errors.energy, std::abs(energy(next, M, K) / starting_energy - 1));
    state = next;
  }
  std::cout << name << ", " << steps << " steps, max displacement error " << errors.displacement
            << " mm, velocity error " << errors.velocity << " mm/s, relative energy drift " << errors.energy << '\n';
  return errors;
}

double amplification_radius(const ImplicitScheme &method, double omega_dt) {
  mfem::DenseMatrix M(1), K(1), amplification(3);
  M(0, 0) = 1.;
  K(0, 0) = omega_dt * omega_dt;
  for (int j = 0; j < 3; ++j) {
    // dt=1 makes the basis coordinates (u, dt*v, dt²*a).
    const auto next = method.advance(M, K, 1.,
        {mfem::Vector({double(j == 0)}), mfem::Vector({double(j == 1)}), mfem::Vector({double(j == 2)})});
    amplification(0, j) = next.displacement[0];
    amplification(1, j) = next.velocity[0];
    amplification(2, j) = next.acceleration[0];
  }
  constexpr int n = 3, leading = 1, work_size = 32;
  const char no_vectors = 'N';
  double real[n], imag[n], workspace[work_size], unused_left, unused_right;
  int info = 0;
  dgeev_(&no_vectors, &no_vectors, &n, amplification.Data(), &n, real, imag, &unused_left, &leading,
         &unused_right, &leading, workspace, &work_size, &info);
  require(info == 0, "Amplification eigenvalue computation failed");
  double radius = 0;
  for (int i = 0; i < n; ++i)
    radius = std::max(radius, std::hypot(real[i], imag[i]));
  return radius;
}

void reject_singular_step() {
  mfem::DenseMatrix M(1), K(1);
  M = K = 0.;
  const State accepted{mfem::Vector({1.}), mfem::Vector({2.}), mfem::Vector({3.})};
  try {
    ImplicitScheme::newmark().advance(M, K, .01, accepted);
    throw std::logic_error("Singular effective system was accepted");
  } catch (const std::runtime_error &) {
    require(accepted.displacement[0] == 1 && accepted.velocity[0] == 2 && accepted.acceleration[0] == 3,
            "Failed time step mutated accepted state");
  }
  try {
    ImplicitScheme::generalized_alpha(1.01);
    throw std::logic_error("Out-of-range spectral radius was accepted");
  } catch (const std::invalid_argument &) {
  }
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  reject_singular_step();
  const auto newmark = ImplicitScheme::newmark(), alpha = ImplicitScheme::generalized_alpha(.5);
  const auto newmark_coarse = free_vibration(newmark, 200, "Newmark", true);
  const auto newmark_fine = free_vibration(newmark, 400, "Newmark", true);
  const auto alpha_coarse = free_vibration(alpha, 200, "Generalized-alpha", false);
  const auto alpha_fine = free_vibration(alpha, 400, "Generalized-alpha", false);
  for (const auto &[coarse, fine] : {std::pair{newmark_coarse, newmark_fine}, std::pair{alpha_coarse, alpha_fine}}) {
    const double displacement_ratio = coarse.displacement / fine.displacement;
    const double velocity_ratio = coarse.velocity / fine.velocity;
    require(displacement_ratio >= 3.8 && displacement_ratio <= 4.2 &&
            velocity_ratio >= 3.8 && velocity_ratio <= 4.2 &&
            fine.displacement <= 1.5e-3 && fine.velocity <= .01, "Free vibration did not converge at second order");
  }
  require(newmark_fine.energy <= 1e-12 && alpha_fine.energy <= 2e-4, "Low-frequency energy drift was excessive");
  require(std::abs(amplification_radius(newmark, 1e6) - 1) <= 1e-12, "Newmark damped an unresolved mode");
  for (double target : {0., .5, .9, 1.}) {
    const auto scheme = ImplicitScheme::generalized_alpha(target);
    const double low = amplification_radius(scheme, .02), high = amplification_radius(scheme, 1e6);
    require(std::abs(low - 1) <= 1e-6 && std::abs(high - target) <= 2e-3,
            "Generalized-alpha did not recover the selected high-frequency spectral radius");
    std::cout << "Target high-frequency radius " << target << ", low-frequency radius " << low
              << ", high-frequency radius " << high << '\n';
  }
  std::cout << "PASS Newmark and generalized-alpha free vibration and numerical damping\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
