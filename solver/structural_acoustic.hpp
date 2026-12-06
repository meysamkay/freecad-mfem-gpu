// SPDX-License-Identifier: MIT
#pragma once

#include "harmonic_response.hpp"

#include <complex>
#include <vector>

namespace structural_acoustic {

struct PistonTube {
  double mass_kg, stiffness_N_per_m, damping_N_s_per_m;
  double area_m2, length_m, density_kg_per_m3, sound_speed_m_per_s;
};

struct Response {
  std::complex<double> displacement_m, fluid_force_N;
  std::vector<std::complex<double>> pressure_Pa;
};

// CPU harmonic reference for a rigid piston at x=0 and a rigid wall at x=L.
// Positive piston displacement points into the tube. Phasors use exp(i omega t).
inline Response solve(const PistonTube &model, int elements, double omega,
                      std::complex<double> driving_force_N) {
  for (double value : {model.mass_kg, model.stiffness_N_per_m, model.area_m2, model.length_m,
                       model.density_kg_per_m3, model.sound_speed_m_per_s, omega})
    if (!(value > 0.) || !std::isfinite(value))
      throw std::invalid_argument("Piston/tube properties and harmonic frequency must be positive");
  if (!(model.damping_N_s_per_m >= 0.) || !std::isfinite(model.damping_N_s_per_m) ||
      !std::isfinite(driving_force_N.real()) || !std::isfinite(driving_force_N.imag()) ||
      elements < 1 || elements > std::sqrt(std::numeric_limits<int>::max()) / 2 - 2)
    throw std::invalid_argument("Invalid piston damping, drive or tube discretization");

  const int n = elements + 2; // Piston displacement, then P1 pressure at every tube node.
  mfem::DenseMatrix dynamic(2 * n);
  dynamic = 0.;
  const auto set_real = [&](int i, int j, double value) {
    dynamic(i, j) += value;
    dynamic(n + i, n + j) += value;
  };
  const double area = model.area_m2, h = model.length_m / elements;
  const double wave_number = omega / model.sound_speed_m_per_s, omega2 = omega * omega;
  const double stiffness = area / (model.density_kg_per_m3 * h);
  const double mass_term = area * h * wave_number * wave_number / (6. * model.density_kg_per_m3);
  for (int i = 1; i <= elements; ++i) {
    set_real(i, i, stiffness - 2. * mass_term);
    set_real(i + 1, i + 1, stiffness - 2. * mass_term);
    set_real(i, i + 1, -stiffness - mass_term);
    set_real(i + 1, i, -stiffness - mass_term);
  }
  set_real(0, 0, model.stiffness_N_per_m - omega2 * model.mass_kg);
  dynamic(n, 0) = omega * model.damping_N_s_per_m;
  dynamic(0, n) = -dynamic(n, 0);
  // Structural load is -A p. The fluid outward normal at the piston is -x,
  // so its pressure Neumann load divided by density is -omega² u.
  set_real(0, 1, area);
  set_real(1, 0, area * omega2);

  modal::Phasor load{mfem::Vector(n), mfem::Vector(n)};
  load.real = 0.;
  load.imag = 0.;
  load.real[0] = driving_force_N.real();
  load.imag[0] = driving_force_N.imag();
  const auto solution = modal::detail::solve_phasor_block(dynamic, load);
  Response result{{solution.real[0], solution.imag[0]}, {}, {}};
  for (int i = 1; i < n; ++i)
    result.pressure_Pa.emplace_back(solution.real[i], solution.imag[i]);
  result.fluid_force_N = -area * result.pressure_Pa.front();
  return result;
}

} // namespace structural_acoustic
