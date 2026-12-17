// SPDX-License-Identifier: MIT
#pragma once

#include "contact_penalty.hpp"
#include "contact_tri6.hpp"

#include <map>

namespace contact_search {
namespace detail {

inline tri6::Nodes local_tri6(const job_reader::ContactFacet &facet,
                              const std::vector<Position> &positions, const Position &origin) {
  tri6::Nodes nodes;
  for (std::size_t a = 0; a < nodes.size(); ++a)
    nodes[a] = subtract(positions[facet.nodes[a]], origin);
  return nodes;
}

struct CurvedMaster {
  std::size_t row;
  tri6::Nodes nodes;
  double scale;

  // X is a convex combination of six quadratic Bezier controls. A fixed
  // parametric derivative D is a convex combination of its three corner
  // values. A normal projection needs (X - query).D = 0. If all 6 x 3
  // products are positive the costly closest-point search cannot contribute.
  // The three derivative directions reduce to inward edge normals on flat
  // triangles. This bound also covers curved facets and shared edges.
  struct Bound {
    Vector direction;
    double lower, norm;
  };
  std::array<std::array<Bound, 3>, 3> bounds;

  CurvedMaster(std::size_t index, const tri6::Nodes &local) : row(index), nodes(local), scale(0) {
    auto controls = nodes;
    for (int i = 0; i < 3; ++i)
      for (int d = 0; d < 3; ++d)
        controls[3 + i][d] = 2 * nodes[3 + i][d] - 0.5 * (nodes[i][d] + nodes[(i + 1) % 3][d]);
    for (const auto &node : controls) {
      const auto edge = subtract(node, nodes[0]);
      scale = std::max(scale, std::hypot(edge[0], edge[1], edge[2]));
    }
    const auto a = subtract(nodes[1], nodes[0]), b = subtract(nodes[2], nodes[0]);
    const double aa = dot3(a, a), ab = dot3(a, b), bb = dot3(b, b);
    for (int i = 0; i < 3; ++i) {
      const auto corner = tri6::evaluate_surface(nodes, i == 1, i == 2);
      for (int d = 0; d < 3; ++d) {
        const double u = corner.tangent_u[d], v = corner.tangent_v[d];
        bounds[0][i].direction[d] = bb * u - ab * v;
        bounds[1][i].direction[d] = aa * v - ab * u;
        bounds[2][i].direction[d] = (ab - bb) * u + (ab - aa) * v;
      }
      for (auto &edge : bounds) {
        auto &bound = edge[i];
        bound.norm = std::sqrt(dot3(bound.direction, bound.direction));
        bound.lower = std::numeric_limits<double>::infinity();
        for (const auto &control : controls)
          bound.lower = std::min(bound.lower, dot3(subtract(control, nodes[0]), bound.direction));
      }
    }
  }

  bool may_project(const Vector &query) const {
    const auto offset = subtract(query, nodes[0]);
    const double tolerance = 2e-10 * (scale + std::sqrt(dot3(offset, offset)));
    for (const auto &edge : bounds)
      if (std::all_of(edge.begin(), edge.end(), [&](const Bound &b) {
            return b.lower - dot3(offset, b.direction) > tolerance * b.norm;
          }))
        return false;
    return true;
  }
};

template <class Visit>
void visit_curved_contact(const job_reader::SurfaceContact &contact,
                          const std::vector<Position> &positions, const Visit &visit) {
  for (const auto &surface : contact.surfaces)
    for (const auto &facet : surface.facets)
      if (facet.nodes.size() != 6)
        throw std::runtime_error("curved contact penalty requires Tri6 facets");
  const auto candidates = broad_phase(contact, positions);
  for (std::size_t i = 0; i < contact.pairs.size(); ++i) {
    const auto &pair = contact.pairs[i];
    if (!std::isfinite(pair.penalty_N_per_mm3) || pair.penalty_N_per_mm3 <= 0)
      throw std::runtime_error("contact penalty must be finite and positive");
    const auto &slave = contact.surfaces[pair.slave].facets;
    const auto &master = contact.surfaces[pair.master].facets;
    const auto &pairs = candidates[i];
    auto begin = pairs.begin();
    while (begin != pairs.end()) {
      const auto s = begin->first;
      const auto end = std::find_if(begin, pairs.end(), [s](const FacetPair &row) { return row.first != s; });
      const auto &origin = positions[slave[s].nodes[0]];
      std::vector<CurvedMaster> facets;
      facets.reserve(end - begin);
      for (auto candidate = begin; candidate != end; ++candidate) {
        const auto row = candidate->second;
        facets.emplace_back(row, local_tri6(master[row], positions, origin));
      }
      const auto samples = curved_surface_quadrature(local_tri6(slave[s], positions, origin));
      for (std::size_t j = 0; j < samples.size(); ++j) {
        const auto &sample = samples[j];
        const auto &q = sample.surface;
        const CurvedMaster *closest = nullptr;
        Tri6Projection best{};
        for (const auto &facet : facets) {
          if (!facet.may_project(q.point))
            continue;
          const auto projection = closest_point_curved(facet.nodes, q.point);
          const auto &p = projection.surface;
          constexpr double epsilon = 64 * std::numeric_limits<double>::epsilon();
          if (!oriented_for_contact(dot3(q.normal, p.normal), pair.self_contact))
            continue;
          // Reject clamped projections with a tangential offset. This prevents
          // a master edge from attracting a sample outside its normal footprint.
          const auto offset = subtract(q.point, p.point);
          const auto tangent = tri6::cross(offset, p.normal);
          const double length = std::max(facet.scale, projection.distance_mm);
          if (std::hypot(tangent[0], tangent[1], tangent[2]) > 1e-10 * length)
            continue;
          // Candidate rows are sorted. Keep the first at a shared-edge tie.
          const double tie = epsilon * length;
          if (!closest || projection.distance_mm < best.distance_mm - tie) {
            closest = &facet;
            best = projection;
          }
        }
        // On a C0 master mesh, a crease can leave a narrow region
        // between the normal footprints of adjacent triangles. Their
        // constrained minima then coincide on the common edge. Keep one
        // projection there, but never extend an unpaired outer edge.
        if (!closest && facets.size() > 1) {
          struct EdgeProjection {
            const CurvedMaster *facet;
            Tri6Projection projection;
            double transverse;
          };
          std::map<std::size_t, EdgeProjection> edges;
          for (const auto &facet : facets) {
            const auto projection = closest_point_curved(facet.nodes, q.point);
            const auto &p = projection.surface;
            if (!oriented_for_contact(dot3(q.normal, p.normal), pair.self_contact))
              continue;
            const double barycentric[] = {1 - p.uv[0] - p.uv[1], p.uv[0], p.uv[1]};
            for (int k = 0; k < 3; ++k) {
              if (barycentric[k] > 1e-13 || barycentric[(k + 1) % 3] < 1e-13 ||
                  barycentric[(k + 2) % 3] < 1e-13)
                continue;
              const auto mid = master[facet.row].nodes[3 + (k + 1) % 3];
              const auto tangent = tri6::cross(subtract(q.point, p.point), p.normal);
              const double transverse = std::hypot(tangent[0], tangent[1], tangent[2]);
              const auto [it, first] = edges.emplace(mid, EdgeProjection{&facet, projection, transverse});
              if (first || (closest && projection.distance_mm >= best.distance_mm))
                continue;
              const auto &other = it->second;
              const auto delta = subtract(p.point, other.projection.surface.point);
              if (std::hypot(delta[0], delta[1], delta[2]) > 1e-10 * facet.scale)
                continue;
              closest = transverse < other.transverse ? &facet : other.facet;
              best = transverse < other.transverse ? projection : other.projection;
              if (best.distance_mm > 0 && best.gap_mm < 0 && other.projection.gap_mm < 0 && projection.gap_mm < 0) {
                // The normal cone at a crease contains the separation vector.
                // Using that vector makes the traction continuous on both sides.
                const auto offset = subtract(q.point, best.surface.point);
                best.gap_mm = -best.distance_mm;
                for (int d = 0; d < 3; ++d)
                  best.surface.normal[d] = offset[d] / best.gap_mm;
                const auto &uv = best.surface.uv;
                best.shared_edge = uv[0] < 1e-13 ? 1 : (uv[1] < 1e-13 ? 2 : 0);
              }
            }
          }
        }
        if (!closest || static_cast<long double>(best.gap_mm) + pair.initial_gap_offset_mm >= 0)
          continue;
        visit(ContactSampleId{i, s, closest->row, j}, slave[s], master[closest->row],
              sample, best, pair);
      }
      begin = end;
    }
  }
}

inline ContactStencil<6> curved_stencil(const job_reader::ContactFacet &facet,
                                        const std::vector<Position> &positions, const Tri6Sample &sample) {
  const auto nodes = local_tri6(facet, positions, positions[facet.nodes[0]]);
  const auto geometry = tri6::evaluate_surface(nodes, sample.uv[0], sample.uv[1]);
  return contact_stencil<6>(facet, positions, sample.shape, geometry.shape_du, geometry.shape_dv);
}

inline NormalContactSample<6> curved_normal_sample(ContactSampleId id, const job_reader::ContactFacet &slave,
                                                   const job_reader::ContactFacet &master,
                                                   const std::vector<Position> &positions,
                                                   const Tri6QuadraturePoint &sample, const Tri6Projection &projection,
                                                   const job_reader::SurfacePair &pair) {
  const auto &point = projection.surface;
  const auto u = point.uv[0], v = point.uv[1];
  const bool interior = std::min({u, v, 1 - u - v}) > 64 * std::numeric_limits<double>::epsilon();
  NormalContactSample<6> active{id, curved_stencil(slave, positions, sample.surface),
                               curved_stencil(master, positions, point), {}, {}, {},
                               projection.gap_mm, sample.area_weight_mm2, pair.penalty_N_per_mm3,
                               interior, pair.initial_gap_offset_mm};
  active.edge = projection.shared_edge;
  if (active.edge >= 0)
    active.edge_normal = wide(point.normal);
  const auto origin = wide(positions[master.nodes[0]]);
  std::array<WidePosition, 6> x{};
  for (int a = 1; a < 6; ++a)
    x[a] = difference(wide(positions[master.nodes[a]]), origin);
  for (int d = 0; d < 3; ++d) {
    active.master_uu[d] = 4 * x[1][d] - 8 * x[3][d];
    active.master_uv[d] = 4 * (x[4][d] - x[3][d] - x[5][d]);
    active.master_vv[d] = 4 * x[2][d] - 8 * x[5][d];
  }
  return active;
}

} // namespace detail

// Current-area frictionless residual for two deformable Tri6 surfaces, in N.
inline std::vector<Position> assemble_curved_penalty_residual(
    const job_reader::SurfaceContact &contact, const std::vector<Position> &positions) {
  std::vector<detail::WidePosition> residual(positions.size());
  detail::visit_curved_contact(contact, positions,
      [&](ContactSampleId, const auto &slave, const auto &master, const Tri6QuadraturePoint &sample,
          const Tri6Projection &projection, const auto &pair) {
        const auto gap = static_cast<long double>(projection.gap_mm) + pair.initial_gap_offset_mm;
        const auto magnitude = pair.penalty_N_per_mm3 * gap * sample.area_weight_mm2;
        detail::scatter_penalty<6>(residual, slave, master, sample.surface.shape, projection.surface.shape,
                                   projection.surface.normal, magnitude);
      });
  return detail::checked_penalty_residual(residual);
}

inline NormalContactState<6> refresh_curved_contact(const job_reader::SurfaceContact &contact,
                                                    const std::vector<Position> &positions) {
  using namespace detail;
  NormalContactState<6> state{positions.size(), {}};
  visit_curved_contact(contact, positions,
      [&](ContactSampleId id, const auto &slave, const auto &master, const Tri6QuadraturePoint &sample,
          const Tri6Projection &projection, const auto &pair) {
        state.active.push_back(curved_normal_sample(id, slave, master, positions, sample, projection, pair));
      });
  return state;
}

} // namespace contact_search
