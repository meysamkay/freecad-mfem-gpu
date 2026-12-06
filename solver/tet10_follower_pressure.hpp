// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_assembly.hpp"
#include "tri6_surface.hpp"

#include <optional>
#include <set>

namespace tet10 {

struct FollowerPressure {
  mfem::Vector force;
  std::optional<mfem::SparseMatrix> tangent;
};

// Positive pressure in MPa acts inward. Both outputs enter internal-minus-external
// equilibrium with a minus sign. The caller supplies the pressure at the current load level.
inline FollowerPressure assemble_follower_pressure(const job_reader::Job &job,
                                                   const mfem::Vector &displacement,
                                                   const job_reader::json &tag, double pressure,
                                                   bool with_tangent) {
  if (job.element_type != job_reader::ElementType::tet10 || displacement.Size() != dof_count(job))
    throw std::runtime_error("follower pressure requires a Tet10 job and matching displacement");
  if (!tag.is_number_integer() || !std::isfinite(pressure))
    throw std::runtime_error("follower pressure requires an integer face tag and finite pressure");

  FollowerPressure result{mfem::Vector(displacement.Size()), std::nullopt};
  result.force = 0.0;
  if (with_tangent)
    result.tangent.emplace(displacement.Size());
  const auto *u = displacement.HostRead();
  auto *force = result.force.HostReadWrite();
  const auto &coordinates = job.input.at("nodes");
  const auto &rule = tri6::surface_rule();
  const auto tag_key = tag.dump();
  std::set<std::array<std::size_t, 3>> seen;
  for (const auto &face : job.boundary_faces) {
    if (face.at("tag").dump() != tag_key)
      continue;
    const auto rows = face.at("nodes").get<job_reader::Tri6>();
    if (!seen.insert(job_reader::face_corners(rows)).second)
      continue;
    const auto origin = coordinates.at(rows[0]).get<tri6::Vector>();
    tri6::Nodes current{};
    mfem::Array<int> dofs(18);
    for (int a = 0; a < 6; ++a) {
      const auto point = coordinates.at(rows[a]).get<tri6::Vector>();
      for (int d = 0; d < 3; ++d) {
        const int k = dofs[3 * a + d] = static_cast<int>(3 * rows[a] + d);
        current[a][d] = (point[d] - origin[d]) + (u[k] - u[3 * rows[0] + d]);
      }
    }

    mfem::DenseMatrix tangent;
    if (with_tangent) {
      tangent.SetSize(18);
      tangent = 0.0;
    }
    for (int q = 0; q < rule.GetNPoints(); ++q) {
      const auto &point = rule.IntPoint(q);
      const auto surface = tri6::evaluate_surface(current, point.x, point.y);
      const double weight = -pressure * point.weight;
      for (int a = 0; a < 6; ++a)
        for (int d = 0; d < 3; ++d)
          force[dofs[3 * a + d]] += weight * surface.shape[a] * surface.area_vector[d];
      if (!with_tangent)
        continue;

      // Differentiate x_u × x_v with respect to each nodal displacement component.
      for (int c = 0; c < 3; ++c) {
        tri6::Vector axis{};
        axis[c] = 1.0;
        const auto first = tri6::cross(axis, surface.tangent_v);
        const auto second = tri6::cross(surface.tangent_u, axis);
        for (int b = 0; b < 6; ++b)
          for (int d = 0; d < 3; ++d) {
            const double area_derivative = surface.shape_du[b] * first[d] +
                                           surface.shape_dv[b] * second[d];
            for (int a = 0; a < 6; ++a)
              tangent(3 * a + d, 3 * b + c) += weight * surface.shape[a] * area_derivative;
          }
      }
    }
    if (result.tangent)
      result.tangent->AddSubMatrix(dofs, dofs, tangent);
  }
  if (seen.empty())
    throw std::runtime_error("follower pressure references unknown boundary face tag " + tag_key);
  if (result.tangent)
    result.tangent->Finalize(0);
  return result;
}

} // namespace tet10
