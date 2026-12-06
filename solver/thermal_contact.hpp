// SPDX-License-Identifier: MIT
#pragma once

#include "job_reader.hpp"
#include "tri6_surface.hpp"

namespace thermal {

struct ContactLaw {
  double touching_W_per_mm2_K, cutoff_mm, slope_W_per_mm2_K_MPa;

  double conductance(double gap_mm, double pressure_MPa) const {
    const double fraction = std::max(0., 1. - std::max(gap_mm, 0.) / cutoff_mm);
    return touching_W_per_mm2_K * fraction + slope_W_per_mm2_K_MPa * pressure_MPa;
  }
};

struct ContactSample {
  // First-side shape functions followed by negated second-side shape functions.
  std::array<double, 12> jump;
  struct State {
    double weight_W_per_K, friction_heat_W;
  };
  std::vector<State> states;

  const State &at(int step) const { return states[states.size() == 1 ? 0 : step]; }
};

struct ContactInterface {
  std::array<int, 12> rows;
  std::vector<ContactSample> samples;
  double first_heat_fraction;

  std::array<double, 2> friction_partition(double power) const {
    return {first_heat_fraction * power, (1. - first_heat_fraction) * power};
  }

  // Equal and opposite heat from a symmetric positive-semidefinite jump operator.
  bool add_to(int step, mfem::SparseMatrix &matrix, mfem::Vector &forcing) const {
    bool conducting = false;
    for (const auto &sample : samples) {
      const auto [weight, power] = sample.at(step);
      if (power > 0.) {
        const auto [first, second] = friction_partition(power);
        for (int i = 0; i < 6; ++i) {
          forcing[rows[i]] += first * sample.jump[i];
          forcing[rows[6 + i]] -= second * sample.jump[6 + i];
        }
      }
      if (weight == 0.)
        continue;
      conducting = true;
      for (int i = 0; i < 12; ++i)
        for (int j = 0; j < 12; ++j)
          matrix.Add(rows[i], rows[j], weight * (sample.jump[i] * sample.jump[j]));
    }
    return conducting;
  }

  job_reader::json heat_flow(int step, const mfem::Vector &temperature) const {
    std::array<double, 12> outward{};
    double conductance = 0., friction_power = 0.;
    for (const auto &sample : samples) {
      const auto [weight, power] = sample.at(step);
      friction_power += power;
      if (weight == 0.)
        continue;
      double jump = 0.;
      const double reference = temperature[rows.front()];
      for (int i = 0; i < 12; ++i)
        jump += sample.jump[i] * (temperature[rows[i]] - reference);
      for (int i = 0; i < 12; ++i)
        outward[i] += weight * jump * sample.jump[i];
      conductance += weight;
    }
    const double first = std::accumulate(outward.begin(), outward.begin() + 6, 0.);
    const double second = std::accumulate(outward.begin() + 6, outward.end(), 0.);
    if (!std::isfinite(first) || !std::isfinite(second) || !std::isfinite(conductance) ||
        !std::isfinite(friction_power))
      throw std::runtime_error("Thermal contact heat flow is out of range");
    const auto [first_heat, second_heat] = friction_partition(friction_power);
    return {{"first_outward_W", first},
            {"second_outward_W", second},
            {"conductance_W_per_K", conductance},
            {"first_friction_heat_W", first_heat},
            {"second_friction_heat_W", second_heat}};
  }
};

inline ContactInterface read_contact_interface(const job_reader::json &entry,
                                               const std::vector<tri6::Vector> &points, int steps,
                                               double dt) {
  using job_reader::json;
  const auto finite = [](const json &value) {
    if (!value.is_number() || !std::isfinite(value.get<double>()))
      throw std::invalid_argument("Thermal contact data must be finite numbers");
    return value.get<double>();
  };
  const auto &law = entry.at("law");
  const ContactLaw model{finite(law.at("touching_W_per_mm2_K")), finite(law.at("cutoff_mm")),
                         finite(law.at("slope_W_per_mm2_K_MPa"))};
  if (model.touching_W_per_mm2_K < 0. || model.cutoff_mm <= 0. || model.slope_W_per_mm2_K_MPa < 0.)
    throw std::invalid_argument(
        "Thermal contact law needs a positive cutoff and nonnegative conductance coefficients");

  ContactInterface result;
  result.first_heat_fraction = finite(entry.value("first_heat_fraction", json(0.5)));
  if (result.first_heat_fraction < 0. || result.first_heat_fraction > 1.)
    throw std::invalid_argument("first_heat_fraction must be between zero and one");
  std::array<tri6::Nodes, 2> surfaces;
  std::set<std::size_t> unique;
  const auto &first = entry.at("first_tri6");
  const auto &second = entry.at("second_tri6");
  for (int side = 0; side < 2; ++side) {
    const auto rows = job_reader::connectivity<6>(side == 0 ? first : second, points.size(),
                                                  "thermal_contact face");
    for (int i = 0; i < 6; ++i) {
      result.rows[6 * side + i] = rows[i];
      surfaces[side][i] = points[rows[i]];
      if (!unique.insert(rows[i]).second)
        throw std::invalid_argument("Thermal contact requires two disjoint Tri6 faces");
    }
  }

  const auto &samples = entry.at("samples");
  if (!samples.is_array() || samples.empty())
    throw std::invalid_argument("Thermal contact needs a nonempty samples array");
  for (const auto &sample : samples) {
    ContactSample point;
    for (int side = 0; side < 2; ++side) {
      const auto &uv = sample.at(side == 0 ? "first_uv" : "second_uv");
      if (!uv.is_array() || uv.size() != 2)
        throw std::invalid_argument("Thermal contact sample needs two surface coordinates");
      const double u = finite(uv[0]), v = finite(uv[1]);
      if (u < 0. || v < 0. || u + v > 1.)
        throw std::invalid_argument("Thermal contact sample lies outside its Tri6 face");
      const auto shape = tri6::evaluate_surface(surfaces[side], u, v).shape;
      for (int i = 0; i < 6; ++i)
        point.jump[6 * side + i] = side == 0 ? shape[i] : -shape[i];
    }
    const double area = finite(sample.at("area_weight_mm2"));
    if (area <= 0.)
      throw std::invalid_argument("Thermal contact sample area must be positive");
    const auto &states = sample.at("states");
    if (!states.is_array() ||
        (states.size() != 1 && states.size() != static_cast<std::size_t>(steps)))
      throw std::invalid_argument("Thermal contact needs one state or one state per increment");
    for (const auto &state : states) {
      const double gap = finite(state.at("gap_mm")), pressure = finite(state.at("pressure_MPa"));
      if (pressure < 0. || (gap > 0. && pressure > 0.))
        throw std::invalid_argument(
            "Thermal contact pressure must be compressive and zero at a positive gap");
      const double weight = area * model.conductance(gap, pressure);
      if (!std::isfinite(weight))
        throw std::invalid_argument("Thermal contact conductance is out of range");
      const double work = finite(state.value("frictional_dissipation_N_mm_per_mm2", json(0.)));
      if (work < 0. || (work > 0. && (dt <= 0. || gap > 0. || pressure <= 0.)))
        throw std::invalid_argument("Frictional dissipation must be nonnegative and needs "
                                    "compressed contact and a positive time step");
      // Convert accepted incremental work per area to its mean power over the step.
      const double power = work > 0. ? (1e-3 * work) * area / dt : 0.;
      if (!std::isfinite(power))
        throw std::invalid_argument("Frictional heat power is out of range");
      point.states.push_back({weight, power});
    }
    result.samples.push_back(std::move(point));
  }
  return result;
}

} // namespace thermal
