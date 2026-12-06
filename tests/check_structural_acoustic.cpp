// SPDX-License-Identifier: MIT
#include "structural_acoustic.hpp"

#include <iomanip>
#include <iostream>

namespace {
using Complex = std::complex<double>;
using structural_acoustic::PistonTube;
constexpr Complex I{0., 1.};
constexpr Complex drive{0.1, 0.035};
constexpr double tolerance = 2e-3;
constexpr int fine_elements = 192;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

struct Errors {
  double displacement = 0., pressure = 0., phase_rad = 0., force_N = 0., velocity_m_per_s = 0.,
         power_W = 0.;
};

Errors sweep(const PistonTube &tube, const std::vector<double> &frequencies_Hz, int elements) {
  Errors errors;
  const double pi = std::acos(-1.), h = tube.length_m / elements;
  double displacement_scale = 0., numerical_peak = 0., exact_peak = 0.;
  std::size_t peak_numerical_index = 0, peak_exact_index = 0;
  for (std::size_t index = 0; index < frequencies_Hz.size(); ++index) {
    const double f = frequencies_Hz[index], omega = 2. * pi * f;
    const double k = omega / tube.sound_speed_m_per_s;
    const double angle = k * tube.length_m;
    const Complex z{tube.stiffness_N_per_m - tube.mass_kg * omega * omega,
                    tube.damping_N_s_per_m * omega};

    // Standing wave p(x)=C cos(k(L-x)) with zero velocity at the far wall.
    // Eliminate C and u analytically without dividing by sin(kL).
    const double acoustic_impedance = tube.density_kg_per_m3 * tube.sound_speed_m_per_s * omega;
    const Complex denominator =
        z * std::sin(angle) + tube.area_m2 * acoustic_impedance * std::cos(angle);
    const Complex exact_u = drive * std::sin(angle) / denominator;
    const Complex exact_end_pressure = drive * acoustic_impedance / denominator;
    const auto numerical = structural_acoustic::solve(tube, elements, omega, drive);
    const auto &p = numerical.pressure_Pa;
    const auto u = numerical.displacement_m;

    displacement_scale = std::max(displacement_scale, std::abs(exact_u));
    errors.displacement = std::max(errors.displacement, std::abs(u - exact_u));
    for (int i = 0; i <= elements; ++i) {
      const auto expected = exact_end_pressure * std::cos(k * (tube.length_m - i * h));
      errors.pressure =
          std::max(errors.pressure, std::abs(p[i] - expected) / std::abs(exact_end_pressure));
    }
    if (std::abs(exact_u) > 1e-7)
      errors.phase_rad = std::max(errors.phase_rad, std::abs(std::arg(u / exact_u)));
    if (std::abs(u) > numerical_peak) {
      numerical_peak = std::abs(u);
      peak_numerical_index = index;
    }
    if (std::abs(exact_u) > exact_peak) {
      exact_peak = std::abs(exact_u);
      peak_exact_index = index;
    }

    // Recover outward pressure gradient from each end's weak balance.
    const auto end_gradient = [&](Complex end, Complex neighbor) {
      return (end - neighbor) / h - k * k * h * (2. * end + neighbor) / 6.;
    };
    const Complex fluid_velocity = end_gradient(p[0], p[1]) / (I * omega * tube.density_kg_per_m3);
    const Complex wall_velocity =
        end_gradient(p.back(), p[elements - 1]) / (I * omega * tube.density_kg_per_m3);
    const Complex piston_velocity = I * omega * u;
    errors.velocity_m_per_s =
        std::max({errors.velocity_m_per_s, std::abs(fluid_velocity - piston_velocity),
                  std::abs(wall_velocity)});
    errors.force_N = std::max({errors.force_N, std::abs(z * u - drive - numerical.fluid_force_N),
                               std::abs(numerical.fluid_force_N + tube.area_m2 * p.front())});
    const Complex power_to_fluid = 0.5 * tube.area_m2 * p.front() * std::conj(fluid_velocity);
    const Complex power_from_fluid = 0.5 * numerical.fluid_force_N * std::conj(piston_velocity);
    const double source_power = 0.5 * std::real(drive * std::conj(piston_velocity));
    const double damping_power = 0.5 * tube.damping_N_s_per_m * std::norm(piston_velocity);
    errors.power_W =
        std::max({errors.power_W, std::abs(power_to_fluid + power_from_fluid),
                  std::abs(power_to_fluid.real()), std::abs(source_power - damping_power)});
    if (index == 0)
      require((p.front() / u).real() > 0. && (numerical.fluid_force_N / u).real() < 0.,
              "Positive low-frequency compression must raise pressure and push back on the piston");
    if (std::abs(angle - pi) < 1e-12 && elements == fine_elements) {
      const double force_error = std::abs(tube.area_m2 * p.front() - drive);
      std::cout << "At " << f << " Hz closed-tube antiresonance: piston amplitude " << std::abs(u)
                << " m, pressure-force error " << force_error << " N\n";
      require(std::abs(u) < 1e-9 && force_error < 5e-5,
              "Closed-tube antiresonance did not suppress piston motion");
    }
  }

  errors.displacement /= displacement_scale;
  require(peak_numerical_index == peak_exact_index,
          "Frequency sweep found the wrong resonance bin");
  if (elements == fine_elements)
    std::cout << "Peak sampled response at " << frequencies_Hz[peak_numerical_index] << " Hz\n";
  return errors;
}
} // namespace

int main() try {
  const double pi = std::acos(-1.);
  const PistonTube tube{0.03, 0.03 * std::pow(2. * pi * 100., 2), 1.13, 0.015, 0.7, 1.2, 343.};
  const double closed_tube_Hz = tube.sound_speed_m_per_s / (2. * tube.length_m);
  const std::vector<double> frequencies{20.,
                                        80.,
                                        98.,
                                        100.,
                                        104.,
                                        108.,
                                        112.,
                                        closed_tube_Hz / 2.,
                                        160.,
                                        0.9 * closed_tube_Hz,
                                        0.99 * closed_tube_Hz,
                                        closed_tube_Hz,
                                        1.01 * closed_tube_Hz,
                                        1.1 * closed_tube_Hz};
  double old_p = 1., old_u = 1.;
  Errors fine;
  std::cout << std::setprecision(7);
  for (int elements : {24, 48, 96, fine_elements}) {
    fine = sweep(tube, frequencies, elements);
    std::cout << elements << " elements: displacement/pressure errors " << fine.displacement << '/'
              << fine.pressure << ", max phase error " << fine.phase_rad << " rad, interface force "
              << fine.force_N << " N, velocity " << fine.velocity_m_per_s << " m/s, power "
              << fine.power_W << " W\n";
    require(fine.displacement < 0.35 * old_u && fine.pressure < 0.35 * old_p,
            "Piston and tube response did not converge under mesh refinement");
    require(std::max({fine.force_N, fine.velocity_m_per_s, fine.power_W}) < 1e-10,
            "Piston/tube interface sign or power balance failed");
    old_u = fine.displacement;
    old_p = fine.pressure;
  }
  require(fine.displacement < tolerance && fine.pressure < tolerance && fine.phase_rad < tolerance,
          "Fine piston/tube response exceeds the analytical tolerance");
  try {
    structural_acoustic::solve(tube, 24, 0., drive);
    throw std::logic_error("Zero-frequency Helmholtz problem was accepted");
  } catch (const std::invalid_argument &) {
  }
  std::cout << "PASS closed-tube structural-acoustic frequency response and interface signs\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
