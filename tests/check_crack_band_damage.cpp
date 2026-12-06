// SPDX-License-Identifier: MIT
#include "crack_band_damage.hpp"

#include <iomanip>
#include <iostream>
#include <vector>

namespace {
using namespace crack_band_damage;
constexpr double E = 2000, strength = 10, Gf = .25, area = 3, length = 4; // MPa, MPa, N/mm, mm², mm.
constexpr double energy_tolerance = 1e-12; // N mm.

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

struct Sample {
  double force_N, dissipation_N_mm;
};

std::vector<Sample> check_mesh(int elements) {
  const double h = length / elements;
  const int weak = elements / 2;
  std::vector<Material> material(elements, Material(E, 1.2 * strength, Gf, h));
  material[weak] = Material(E, strength, Gf, h);
  std::vector<State> accepted(elements);
  std::vector<Sample> history;
  const double peak = length * strength / E, failure = 2 * Gf / strength;
  double previous_displacement = 0, previous_force = 0, work = 0;
  double balance_error = 0, energy_error = 0;
  for (int step = 0; step <= 64; ++step) {
    // Land on the peak so trapezoidal boundary work integrates both
    // linear branches of the force-displacement response.
    const double prescribed = step <= 16 ? peak * step / 16 : peak + (failure - peak) * (step - 16) / 48;

    // Static condensation of the serial mesh. At equilibrium the elastic
    // elements share the weak element's stress.
    double low = 0, high = prescribed / h;
    for (int i = 0; i < 60; ++i) {
      const double strain = (low + high) / 2;
      const double stress = material[weak].evaluate(strain, accepted[weak]).stress_MPa;
      if (h * strain + (length - h) * stress / E < prescribed)
        low = strain;
      else
        high = strain;
    }
    const double weak_strain = (low + high) / 2;
    const double elastic_strain = material[weak].evaluate(weak_strain, accepted[weak]).stress_MPa / E;
    std::vector<double> displacement(elements + 1), force(elements + 1);
    for (int e = 0; e < elements; ++e)
      displacement[e + 1] = displacement[e] + h * (e == weak ? weak_strain : elastic_strain);
    require(std::abs(displacement.back() - prescribed) <= 1e-13, "condensed solve missed prescribed displacement");
    displacement.back() = prescribed;

    double stored = 0, dissipated = 0;
    for (int e = 0; e < elements; ++e) {
      const auto trial = material[e].evaluate((displacement[e + 1] - displacement[e]) / h, accepted[e]);
      require(e == weak || trial.damage == 0, "damage escaped the weak element");
      accepted[e] = trial.state;
      stored += area * h * trial.stored_energy_MPa;
      dissipated += area * h * trial.dissipated_energy_MPa;
      force[e] -= area * trial.stress_MPa;
      force[e + 1] += area * trial.stress_MPa;
    }
    for (int j = 1; j < elements; ++j)
      balance_error = std::max(balance_error, std::abs(force[j]));

    const double reaction = force.back();
    work += 0.5 * (reaction + previous_force) * (prescribed - previous_displacement);
    energy_error = std::max(energy_error, std::abs(work - stored - dissipated));
    history.push_back({reaction, dissipated});
    previous_displacement = prescribed;
    previous_force = reaction;
  }
  std::cout << elements << " elements, h " << h << " mm, final dissipation " << history.back().dissipation_N_mm
            << " N mm, boundary work " << work << " N mm, maximum energy residual " << energy_error
            << " N mm, maximum interior force residual " << balance_error << " N\n";
  require(std::abs(history.back().force_N) <= 1e-11 && balance_error <= 1e-11 &&
          std::abs(history.back().dissipation_N_mm - area * Gf) <= energy_tolerance &&
          energy_error <= energy_tolerance, "mesh equilibrium or fracture energy check failed");
  return history;
}

void check_history_and_tangent() {
  const Material material(E, strength, Gf, 1);
  const auto damaged = material.evaluate(.015, {});
  const auto accepted = damaged.state;
  const auto discarded = material.evaluate(.04, accepted);
  const auto unload = material.evaluate(.008, accepted);
  const auto compress = material.evaluate(-.004, accepted);
  const auto reload = material.evaluate(.015, unload.state);
  require(discarded.damage > damaged.damage && unload.damage == damaged.damage &&
          unload.dissipated_energy_MPa == damaged.dissipated_energy_MPa &&
          compress.dissipated_energy_MPa == damaged.dissipated_energy_MPa &&
          compress.stress_MPa == -8 && reload.stress_MPa == damaged.stress_MPa &&
          accepted.max_tensile_strain == .015, "unloading or rejected trial changed damage history");
  double error = 0;
  for (double strain : {-.004, .008, .025, .07}) {
    constexpr double delta = 1e-7;
    const double numerical = (material.evaluate(strain + delta, accepted).stress_MPa -
                              material.evaluate(strain - delta, accepted).stress_MPa) / (2 * delta);
    error = std::max(error, std::abs(numerical - material.evaluate(strain, accepted).tangent_MPa));
  }
  std::cout << "Maximum smooth-branch tangent error " << error << " MPa\n";
  require(error <= 1e-7, "damage tangent disagrees with finite differences");

  bool invalid_length_rejected = false;
  try {
    Material too_coarse(E, strength, Gf, 20);
  } catch (const std::invalid_argument &) {
    invalid_length_rejected = true;
  }
  require(invalid_length_rejected, "length that eliminates the softening branch was accepted");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  const auto coarse = check_mesh(4), fine = check_mesh(8);
  double force_difference = 0, energy_difference = 0;
  for (std::size_t i = 0; i < coarse.size(); ++i) {
    force_difference = std::max(force_difference, std::abs(coarse[i].force_N - fine[i].force_N));
    energy_difference = std::max(energy_difference, std::abs(coarse[i].dissipation_N_mm - fine[i].dissipation_N_mm));
  }
  std::cout << "Maximum between-mesh force difference " << force_difference
            << " N, dissipated energy history difference " << energy_difference << " N mm\n";
  require(force_difference <= 1e-11 && energy_difference <= energy_tolerance,
          "mesh refinement changed the force or energy history");
  check_history_and_tangent();
  std::cout << "PASS crack-band damage energy regularization across two meshes\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
