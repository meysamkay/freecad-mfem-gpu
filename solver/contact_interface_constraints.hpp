// SPDX-License-Identifier: MIT
#pragma once

#include "contact_friction_transport.hpp"
#include "contact_penalty.hpp"

namespace contact_search {

struct InterfaceLink {
  std::array<std::size_t, 4> nodes; // Slave node, then three master nodes.
  std::array<double, 4> weights;
  FrictionFrame frame;
  double reference_gap_mm;
};

enum class InterfaceConstraintKind { tied, rough };

struct InterfaceConstraint {
  InterfaceLink link;
  Position direction;
  double target_mm;

  template <class Visit> void terms(const Visit &visit) const {
    for (std::size_t a = 0; a < link.nodes.size(); ++a)
      for (int d = 0; d < 3; ++d)
        visit(link.nodes[a], d, link.weights[a] * direction[d]);
  }
};

// Bind disjoint Tri3 surfaces at the reference configuration, or at the
// engagement configuration for rough contact. Each slave node has one closed
// master projection. The same material stencil is used throughout a solve.
inline std::vector<InterfaceLink> bind_interface(const job_reader::ContactSurface &slave,
                                                 const job_reader::ContactSurface &master,
                                                 const std::vector<Position> &positions,
                                                 double search_distance_mm) {
  using namespace detail;
  if (!std::isfinite(search_distance_mm) || search_distance_mm < 0)
    throw std::runtime_error("interface binding requires a finite nonnegative search distance");
  const auto nodes = [&](const job_reader::ContactSurface &surface) {
    std::set<std::size_t> rows;
    for (const auto &facet : surface.facets) {
      if (facet.nodes.size() != 3)
        throw std::runtime_error("interface binding requires Tri3 facets");
      for (const auto i : facet.nodes) {
        wide(positions.at(i));
        rows.insert(i);
      }
    }
    if (rows.empty())
      throw std::runtime_error("interface binding requires nonempty surfaces");
    return rows;
  };
  const auto slave_nodes = nodes(slave), master_nodes = nodes(master);
  std::vector<LinearFrame> frames;
  frames.reserve(master.facets.size());
  for (const auto &facet : master.facets)
    frames.push_back(contact_frame(facet, positions));

  std::vector<InterfaceLink> result;
  result.reserve(slave_nodes.size());
  for (const auto node : slave_nodes) {
    if (master_nodes.count(node))
      throw std::runtime_error("interface binding requires disjoint slave and master node rows");
    const auto point = wide(positions[node]);
    std::size_t match = frames.size();
    long double gap = std::numeric_limits<long double>::infinity();
    WidePosition weights{};
    for (std::size_t i = 0; i < frames.size(); ++i) {
      WidePosition candidate;
      long double distance;
      if (normal_projection(frames[i], point, candidate, distance) &&
          std::abs(distance) <= search_distance_mm && std::abs(distance) < std::abs(gap)) {
        match = i;
        gap = distance;
        weights = candidate;
      }
    }
    if (match == frames.size())
      throw std::runtime_error("interface slave node " + std::to_string(node) + " has no master projection in range");
    const auto &face = master.facets[match].nodes;
    const auto &frame = frames[match];
    const auto tangent = [&](int a) {
      const auto length = norm(frame.offsets[a]);
      return Position{static_cast<double>(frame.offsets[a][0] / length),
                      static_cast<double>(frame.offsets[a][1] / length),
                      static_cast<double>(frame.offsets[a][2] / length)};
    };
    result.push_back({{node, face[0], face[1], face[2]},
                      {1, -static_cast<double>(weights[0]), -static_cast<double>(weights[1]),
                          -static_cast<double>(weights[2])},
                      make_friction_frame(tangent(1), tangent(2)), static_cast<double>(gap)});
  }
  return result;
}

// C u = target. A tied interface is bilateral. For rough contact the caller
// supplies the active normal set and releases rows if the normal reaction is
// tensile. The rough rows are ordered normal, then two tangents per active node.
inline std::vector<InterfaceConstraint> interface_constraints(
    const std::vector<InterfaceLink> &links, InterfaceConstraintKind kind,
    const std::vector<bool> &closed = {}) {
  if (kind == InterfaceConstraintKind::rough && closed.size() != links.size())
    throw std::runtime_error("rough interface requires one active flag per slave node");
  std::vector<InterfaceConstraint> rows;
  for (std::size_t i = 0; i < links.size(); ++i) {
    const auto &link = links[i];
    if (kind == InterfaceConstraintKind::tied) {
      constexpr Position axes[] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
      for (const auto &axis : axes)
        rows.push_back({link, axis, 0});
    } else if (closed[i]) {
      rows.push_back({link, link.frame.normal, -link.reference_gap_mm});
      rows.push_back({link, link.frame.u, 0});
      rows.push_back({link, link.frame.v, 0});
    }
  }
  return rows;
}

} // namespace contact_search
