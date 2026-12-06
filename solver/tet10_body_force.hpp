// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_assembly.hpp"

namespace tet10 {

// Add consistent nodal forces for constant acceleration on the reference mesh.
inline Point add_body_forces(const job_reader::Job &job, mfem::Vector &loads) {
  const auto &input = job.input.at("body_acceleration_mm_per_s2");
  if (!input.is_array() || input.size() != 3)
    throw std::runtime_error("body_acceleration_mm_per_s2 must have three components");
  Point acceleration;
  for (int d = 0; d < 3; ++d) {
    if (!input[d].is_number() || !std::isfinite(input[d].get<double>()))
      throw std::runtime_error("body_acceleration_mm_per_s2 components must be finite numbers");
    acceleration[d] = input[d].get<double>();
  }

  // kg/m³ to tonne/mm³; one tonne·mm/s² is one newton.
  constexpr double density_conversion = 1e-12;
  Point total{};
  const auto &rule = volume_rule();
  for (const auto &element : job.elements) {
    const int region = element.region.get<int>();
    const auto density = job.region_materials.at(region).density_kg_per_m3();
    if (!density)
      throw std::runtime_error("body acceleration requires density_kg_per_m3 for region " +
                               std::to_string(region));
    const auto nodes = element_coordinates(job, element);
    std::array<double, 10> nodal_volume{};
    for (int q = 0; q < rule.GetNPoints(); ++q) {
      const auto &point = rule.IntPoint(q);
      const auto basis = evaluate_basis(point.x, point.y, point.z);
      const double det = determinant(jacobian_from_basis(nodes, basis));
      if (!std::isfinite(det) || det <= 0.0)
        throw std::runtime_error("invalid Tet10 Jacobian at a body-force quadrature point");
      const double weight = point.weight * det;
      for (int i = 0; i < 10; ++i)
        nodal_volume[i] += weight * basis.values[i];
    }
    const double rho = *density * density_conversion;
    for (int i = 0; i < 10; ++i) {
      const int node = element.nodes[i].get<int>();
      for (int d = 0; d < 3; ++d) {
        const double force = nodal_volume[i] * (rho * acceleration[d]);
        total[d] += force;
        loads(3 * node + d) += force;
        if (!std::isfinite(total[d]) || !std::isfinite(loads(3 * node + d)))
          throw std::runtime_error("combined Tet10 body force is out of range");
      }
    }
  }
  return total;
}

} // namespace tet10
