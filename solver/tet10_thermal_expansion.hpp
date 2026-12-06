// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_assembly.hpp"

#include <filesystem>
#include <fstream>

namespace tet10 {

struct ThermalExpansion {
  std::vector<double> nodal_strain;
  job_reader::json transfer;

  static ThermalExpansion read(const job_reader::Job &job, const job_reader::json &node_ids,
                               const std::filesystem::path &job_path) {
    const auto &settings = job.input.at("thermal_expansion");
    if (!settings.is_object())
      throw std::runtime_error("thermal_expansion must be an object");
    const auto &path = settings.at("temperature_result");
    if (!path.is_string() || path.get_ref<const std::string &>().empty())
      throw std::runtime_error("thermal_expansion.temperature_result must be a nonempty path");
    // Relative paths refer to the mechanical job's directory.
    std::ifstream input(job_path.parent_path() / path.get<std::string>());
    if (!input)
      throw std::runtime_error("Cannot open thermal_expansion.temperature_result");
    const auto source = job_reader::json::parse(input);
    if (!source.is_object() ||
        source.value("schema", job_reader::json()) != "mfem_thermal_result_v1")
      throw std::runtime_error(
          "Thermal expansion requires an mfem_thermal_result_v1 temperature result");
    const auto &source_ids = source.at("node_ids");
    const auto &points = source.at("nodes_mm");
    const auto &frames = source.at("frames");
    if (!source_ids.is_array() || source_ids.size() != node_ids.size() || !points.is_array() ||
        points.size() != source_ids.size())
      throw std::runtime_error(
          "Temperature result must describe the same node IDs and coordinates");
    if (!frames.is_array() || frames.empty())
      throw std::runtime_error("Temperature result has no accepted frames");
    const auto frame = settings.value("frame", job_reader::json(frames.size()));
    if (!job_reader::is_nonnegative_integer(frame) || frame == 0 ||
        frame.get<std::uint64_t>() > frames.size())
      throw std::runtime_error("thermal_expansion.frame must be a 1-based accepted frame index");
    const auto &selected = frames[frame.get<std::size_t>() - 1];
    const auto &temperatures = selected.at("temperature_K");
    if (!temperatures.is_array() || temperatures.size() != source_ids.size())
      throw std::runtime_error("Temperature frame must have one temperature per node");

    const auto finite = [](const job_reader::json &value, const char *name) {
      if (!value.is_number() || !std::isfinite(value.get<double>()))
        throw std::runtime_error(std::string(name) + " must be a finite number");
      return value.get<double>();
    };
    const double time = finite(selected.at("time_s"), "Temperature frame time_s");
    const double reference =
        finite(settings.at("reference_temperature_K"), "reference_temperature_K");
    const double coefficient = finite(settings.at("coefficient_per_K"), "coefficient_per_K");
    if (time < 0. || reference < 0.)
      throw std::runtime_error(
          "Thermal expansion requires nonnegative time and absolute temperature");
    std::map<std::uint64_t, std::size_t> source_rows;
    for (std::size_t row = 0; row < source_ids.size(); ++row) {
      const auto &id = source_ids[row];
      if (!job_reader::is_nonnegative_integer(id) ||
          !source_rows.emplace(id.get<std::uint64_t>(), row).second)
        throw std::runtime_error("Temperature result node IDs must be unique nonnegative integers");
    }
    ThermalExpansion result;
    auto reordered = job_reader::json::array();
    const auto &destination = job.input.at("nodes");
    for (std::size_t row = 0; row < node_ids.size(); ++row) {
      const auto match = source_rows.find(node_ids[row].get<std::uint64_t>());
      if (match == source_rows.end() || points[match->second] != destination[row])
        throw std::runtime_error(
            "Temperature result must describe the same node IDs and coordinates");
      const double temperature = finite(temperatures[match->second], "temperature_K");
      const double strain = coefficient * (temperature - reference);
      if (temperature < 0. || !std::isfinite(strain))
        throw std::runtime_error("Invalid absolute temperature or thermal strain");
      result.nodal_strain.push_back(strain);
      reordered.push_back(temperature);
    }
    result.transfer = {{"frame", frame},
                       {"time_s", time},
                       {"reference_temperature_K", reference},
                       {"coefficient_per_K", coefficient},
                       {"temperature_K", std::move(reordered)}};
    return result;
  }

  std::array<double, 10> local_strain(const job_reader::Element &element) const {
    std::array<double, 10> strain;
    for (int i = 0; i < 10; ++i)
      strain[i] = nodal_strain[element.nodes[i].get<std::size_t>()];
    return strain;
  }
};

inline double interpolate_thermal_strain(const std::array<double, 10> &strain,
                                         const mfem::IntegrationPoint &point) {
  const auto basis = evaluate_basis(point.x, point.y, point.z);
  return std::inner_product(strain.begin(), strain.end(), basis.values.begin(), 0.);
}

// Move the eigenstrain term to the right-hand side of K u = f + f_th.
inline void add_thermal_loads(const job_reader::Job &job, const ThermalExpansion &thermal,
                              mfem::Vector &loads) {
  const auto &rule = volume_rule();
  for (const auto &element : job.elements) {
    const auto nodes = element_coordinates(job, element);
    const auto &material = job.region_materials.at(element.region.get<int>());
    const auto strain = thermal.local_strain(element);
    for (int q = 0; q < rule.GetNPoints(); ++q) {
      const auto &point = rule.IntPoint(q);
      const auto [gradients, weight] = detail::elastic_point(nodes, point);
      const double e = interpolate_thermal_strain(strain, point);
      const auto stress = material.stress({e, e, e, 0., 0., 0.});
      for (int i = 0; i < 10; ++i) {
        const int row = element.nodes[i].get<int>();
        const auto force = detail::stress_times_gradient(stress, gradients[i]);
        for (int d = 0; d < 3; ++d)
          loads(3 * row + d) += weight * force[d];
      }
    }
  }
  if (loads.CheckFinite() != 0)
    throw std::runtime_error("Combined thermal load is out of range");
}

} // namespace tet10
