// SPDX-License-Identifier: MIT
#pragma once

#include "job_reader.hpp"
#include "tri6_surface.hpp"

#include <set>

namespace tet10 {

inline tri6::Vector add_surface_forces(const job_reader::Job &job, mfem::Vector &loads) {
  const auto &entries = job.input.at("surface_loads");
  if (!entries.is_array())
    throw std::runtime_error("surface_loads must be an array");

  struct FaceLoad {
    tri6::Vector traction{};
    double pressure = 0.0;
    std::set<std::array<std::size_t, 3>> faces;
  };
  std::map<std::string, FaceLoad> by_tag;
  for (std::size_t i = 0; i < entries.size(); ++i) {
    const auto &entry = entries[i];
    const auto location = "surface_loads[" + std::to_string(i) + "]";
    if (!entry.contains("tag") || !entry.at("tag").is_number_integer())
      throw std::runtime_error(location + ".tag: expected an integer boundary face tag");
    auto &load = by_tag[entry.at("tag").dump()];
    const bool traction = entry.contains("traction_MPa");
    if (traction == entry.contains("pressure_MPa"))
      throw std::runtime_error(location + ": use exactly one of traction_MPa or pressure_MPa");
    if (traction) {
      const auto &values = entry.at("traction_MPa");
      if (!values.is_array() || values.size() != 3)
        throw std::runtime_error(location + ".traction_MPa: expected three components");
      for (int d = 0; d < 3; ++d) {
        if (!values[d].is_number() || !std::isfinite(values[d].get<double>()))
          throw std::runtime_error(location + ".traction_MPa: expected finite numbers");
        load.traction[d] += values[d].get<double>();
        if (!std::isfinite(load.traction[d]))
          throw std::runtime_error(location + ": combined traction is out of range");
      }
    } else {
      const auto &value = entry.at("pressure_MPa");
      if (!value.is_number() || !std::isfinite(value.get<double>()))
        throw std::runtime_error(location + ".pressure_MPa: expected a finite number");
      load.pressure += value.get<double>();
      if (!std::isfinite(load.pressure))
        throw std::runtime_error(location + ": combined pressure is out of range");
    }
  }

  tri6::Vector total{};
  const auto &coordinates = job.input.at("nodes");
  for (const auto &face : job.boundary_faces) {
    const auto match = by_tag.find(face.at("tag").dump());
    if (match == by_tag.end())
      continue;
    auto &load = match->second;
    const auto rows = face.at("nodes").get<job_reader::Tri6>();
    if (!load.faces.insert(job_reader::face_corners(rows)).second)
      continue; // Each tag selects a set of facets, including when a facet is listed twice.
    tri6::Nodes nodes;
    for (int i = 0; i < 6; ++i)
      nodes[i] = coordinates.at(rows[i]).get<tri6::Vector>();
    const auto forces = tri6::integrate_surface_load(nodes, load.traction, load.pressure);
    for (int i = 0; i < 6; ++i)
      for (int d = 0; d < 3; ++d) {
        const int dof = static_cast<int>(3 * rows[i] + d);
        total[d] += forces[i][d];
        loads(dof) += forces[i][d];
        if (!std::isfinite(total[d]) || !std::isfinite(loads(dof)))
          throw std::runtime_error("combined Tet10 surface force is out of range");
      }
  }
  for (const auto &[tag, load] : by_tag)
    if (load.faces.empty())
      throw std::runtime_error("surface load references unknown boundary face tag " + tag);
  return total;
}

} // namespace tet10
