// SPDX-License-Identifier: MIT
#pragma once

#include "job_reader.hpp"
#include "hex27.hpp"
#include "pyramid5.hpp"
#include "wedge6.hpp"

namespace tet10 {

inline int dof_count(const job_reader::Job &job) {
  const auto nodes = job.input.at("nodes").size();
  if (job.element_type == job_reader::ElementType::tet4 ||
      nodes > std::numeric_limits<int>::max() / 3)
    throw std::runtime_error("expected a v2 solid job with a supported DOF count");
  return static_cast<int>(3 * nodes);
}

template <std::size_t N = 10>
std::array<Point, N> element_coordinates(const job_reader::Job &job,
                                         const job_reader::Element &element) {
  const auto &coordinates = job.input.at("nodes");
  std::array<Point, N> nodes;
  for (std::size_t i = 0; i < N; ++i) {
    const auto &point = coordinates.at(element.nodes[i].get<std::size_t>());
    if (!point.is_array() || point.size() != 3)
      throw std::runtime_error("node must have three coordinates");
    for (int d = 0; d < 3; ++d) {
      if (!point[d].is_number())
        throw std::runtime_error("node coordinates must be numbers");
      nodes[i][d] = point[d].get<double>();
    }
  }
  return nodes;
}

template <std::size_t N, typename Validate, typename Tangent>
void add_element_tangent(const job_reader::Job &job, const job_reader::Element &element,
                         mfem::SparseMatrix &tangent, Validate validate, Tangent element_tangent) {
  mfem::Array<int> dofs(3 * N);
  const auto nodes = element_coordinates<N>(job, element);
  for (std::size_t i = 0; i < N; ++i) {
    const int node = element.nodes[i].get<int>();
    for (int d = 0; d < 3; ++d)
      dofs[3 * i + d] = 3 * node + d;
  }
  validate(nodes);
  const auto &material = job.region_materials.at(element.region.get<int>());
  tangent.AddSubMatrix(dofs, dofs, element_tangent(nodes, material));
}

inline mfem::SparseMatrix assemble_tangent(const job_reader::Job &job) {
  using job_reader::ElementType;
  mfem::SparseMatrix tangent(dof_count(job));
  // Keep a diagonal entry even for unused nodes so an explicit constraint can be applied there.
  for (int dof = 0; dof < tangent.Height(); ++dof)
    tangent.Set(dof, dof, 0.0);
  for (std::size_t e = 0; e < job.elements.size(); ++e) {
    const auto &element = job.elements[e];
    try {
      switch (element.type) {
      case ElementType::tet10:
        add_element_tangent<10>(job, element, tangent, validate_geometry, elastic_tangent);
        break;
      case ElementType::hex8:
        add_element_tangent<8>(job, element, tangent, hex8::validate_geometry,
                               hex8::elastic_tangent);
        break;
      case ElementType::hex27:
        add_element_tangent<27>(job, element, tangent, hex27::validate_geometry,
                                hex27::elastic_tangent);
        break;
      case ElementType::wedge6:
        add_element_tangent<6>(job, element, tangent, wedge6::validate_geometry,
                               wedge6::elastic_tangent);
        break;
      case ElementType::pyramid5:
        add_element_tangent<5>(job, element, tangent, pyramid5::validate_geometry,
                               pyramid5::elastic_tangent);
        break;
      default:
        throw std::runtime_error("unsupported assembled element type");
      }
    } catch (const std::runtime_error &error) {
      throw std::runtime_error("elements[" + std::to_string(e) + "]: " + error.what());
    }
  }
  tangent.Finalize(0);
  return tangent;
}

inline std::pair<int, double> nodal_value(const job_reader::json &entry, int size,
                                          const std::string &location) {
  const auto node = job_reader::node_reference(entry.at("node"), size / 3, location + ".node");
  if (!entry.contains("component") || !job_reader::is_nonnegative_integer(entry.at("component")) ||
      entry.at("component").get<std::uint64_t>() >= 3)
    throw std::runtime_error(location + ".component: expected 0, 1 or 2");
  if (!entry.contains("value") || !entry.at("value").is_number() ||
      !std::isfinite(entry.at("value").get<double>()))
    throw std::runtime_error(location + ".value: expected a finite number");
  return {static_cast<int>(3 * node) + entry.at("component").get<int>(),
          entry.at("value").get<double>()};
}

inline std::map<int, double> prescribed_dofs(const job_reader::Job &job) {
  const int size = dof_count(job);
  if (!job.input.contains("dirichlet"))
    return {};
  std::map<int, double> prescribed;
  const auto &entries = job.input.at("dirichlet");
  for (std::size_t i = 0; i < entries.size(); ++i) {
    const auto location = "dirichlet[" + std::to_string(i) + "]";
    const auto [dof, value] = nodal_value(entries[i], size, location);
    if (!prescribed.try_emplace(dof, value).second)
      throw std::runtime_error(location + ": duplicate prescribed DOF");
  }
  return prescribed;
}

// Retain a copy of the original system when reactions are needed after solving.
inline std::map<int, double> apply_dirichlet(const job_reader::Job &job,
                                             mfem::SparseMatrix &tangent, mfem::Vector &rhs) {
  const int size = dof_count(job);
  if (tangent.Height() != size || tangent.Width() != size || rhs.Size() != size)
    throw std::runtime_error("Tet10 system size does not match the job DOF count");
  auto prescribed = prescribed_dofs(job);
  for (const auto &[dof, value] : prescribed)
    tangent.EliminateRowCol(dof, value, rhs);
  return prescribed;
}

} // namespace tet10
