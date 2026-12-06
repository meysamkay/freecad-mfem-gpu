// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_assembly.hpp"
#include "tet10_neo_hookean.hpp"
#include "tet10_thermal_expansion.hpp"

#include <set>

namespace tet10 {

inline job_reader::json result_node_ids(const job_reader::json &input) {
  const auto count = input.at("nodes").size();
  if (!input.contains("node_ids")) {
    auto ids = job_reader::json::array();
    for (std::size_t row = 0; row < count; ++row)
      ids.push_back(row);
    return ids;
  }
  const auto &ids = input.at("node_ids");
  if (!ids.is_array() || ids.size() != count)
    throw std::runtime_error("node_ids must contain one ID per node row");
  std::set<std::uint64_t> seen;
  for (const auto &id : ids) {
    if (!job_reader::is_nonnegative_integer(id))
      throw std::runtime_error("node_ids must be nonnegative integers");
    if (!seen.insert(id.get<std::uint64_t>()).second)
      throw std::runtime_error("node_ids must be unique");
  }
  return ids;
}

inline void add_stress_results(const job_reader::Job &job, const mfem::Vector &displacement,
                               job_reader::json &result, const ThermalExpansion *thermal = nullptr,
                               bool finite_strain = false) {
  using job_reader::json;
  using linear_isotropic::SymmetricTensor;
  constexpr Nodes reference_nodes = {Point{0, 0, 0},    Point{1, 0, 0},     Point{0, 1, 0},
                                     Point{0, 0, 1},    Point{0.5, 0, 0},   Point{0, 0.5, 0},
                                     Point{0, 0, 0.5},  Point{0.5, 0.5, 0}, Point{0.5, 0, 0.5},
                                     Point{0, 0.5, 0.5}};
  const auto count = job.input.at("nodes").size();
  std::vector<SymmetricTensor> nodal(count);
  std::vector<double> nodal_weights(count, 0.0);
  auto &element_stress = result["element_cauchy_stress_MPa"] = json::array();
  auto &connectivity = result["element_connectivity"] = json::array();
  auto &regions = result["element_regions"] = json::array();
  const auto &rule = volume_rule();

  for (const auto &element : job.elements) {
    const auto nodes = element_coordinates(job, element);
    const auto &material = job.region_materials.at(element.region.get<int>());
    const auto *isotropic = finite_strain ? material.isotropic() : nullptr;
    if (finite_strain && !isotropic)
      throw std::runtime_error("Neo-Hookean stress recovery requires isotropic region coefficients");
    const auto expansion = thermal ? thermal->local_strain(element) : std::array<double, 10>{};
    std::array<int, 10> rows;
    ElementVector u;
    for (int i = 0; i < 10; ++i) {
      rows[i] = element.nodes[i].get<int>();
      for (int d = 0; d < 3; ++d)
        u[i][d] = displacement(3 * rows[i] + d);
    }
    const auto sample = [&](const ElementVector &gradients, double expansion_strain) {
      return isotropic ? neo_hookean::cauchy_stress(u, gradients, *isotropic)
                       : detail::stress_from_gradients(u, gradients, material, expansion_strain);
    };

    SymmetricTensor integral{};
    double volume = 0.0;
    for (int q = 0; q < rule.GetNPoints(); ++q) {
      const auto &point = rule.IntPoint(q);
      const auto [gradients, weight] = detail::elastic_point(nodes, point);
      const auto stress = sample(gradients, thermal ? interpolate_thermal_strain(expansion, point) : 0.);
      for (int c = 0; c < 6; ++c)
        integral[c] += weight * stress[c];
      volume += weight;
    }
    if (!std::isfinite(volume) || volume <= 0.0)
      throw std::runtime_error("Tet10 stress recovery requires a finite positive volume");
    for (double &value : integral) {
      value /= volume;
      if (!std::isfinite(value))
        throw std::runtime_error("non-finite Tet10 element stress");
    }
    element_stress.push_back(integral);
    connectivity.push_back(rows);
    regions.push_back(element.region);

    for (int i = 0; i < 10; ++i) {
      mfem::IntegrationPoint point{};
      const auto &x = reference_nodes[i];
      point.Set3(x[0], x[1], x[2]);
      const auto gradients = detail::elastic_point(nodes, point).gradients;
      const auto stress = sample(gradients, expansion[i]);
      for (int c = 0; c < 6; ++c)
        nodal[rows[i]][c] += volume * stress[c];
      nodal_weights[rows[i]] += volume;
    }
  }
  auto &nodal_stress = result["nodal_cauchy_stress_MPa"] = json::array();
  for (std::size_t row = 0; row < count; ++row) {
    if (nodal_weights[row] == 0.0) {
      nodal_stress.push_back(nullptr);
      continue;
    }
    if (!std::isfinite(nodal_weights[row]))
      throw std::runtime_error("non-finite Tet10 nodal stress weight");
    for (double &value : nodal[row]) {
      value /= nodal_weights[row];
      if (!std::isfinite(value))
        throw std::runtime_error("non-finite Tet10 nodal stress");
    }
    nodal_stress.push_back(nodal[row]);
  }
}

} // namespace tet10
