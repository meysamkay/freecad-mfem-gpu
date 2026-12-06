// SPDX-License-Identifier: MIT
#pragma once

#include "job_reader.hpp"

#include <tuple>

namespace contact_search {

using Position = std::array<double, 3>;
using FacetPair = std::pair<std::size_t, std::size_t>; // Slave and master facet rows within their sets.

namespace detail {

struct Bounds {
  std::array<long double, 3> lower, upper;
};

inline Bounds facet_bounds(const job_reader::ContactFacet &facet,
                           const std::vector<Position> &positions) {
  const auto size = facet.nodes.size();
  if (size != 3 && size != 6)
    throw std::runtime_error("broad phase requires Tri3 or Tri6 facets");
  std::array<std::array<long double, 3>, 6> points;
  for (std::size_t a = 0; a < size; ++a) {
    const auto node = facet.nodes[a];
    if (node >= positions.size())
      throw std::runtime_error("facet node is outside the current coordinate array");
    for (int d = 0; d < 3; ++d) {
      points[a][d] = positions[node][d];
      if (!std::isfinite(points[a][d]))
        throw std::runtime_error("non-finite current contact coordinate");
    }
  }
  if (size == 6) {
    // A quadratic triangle lies inside its Bernstein control hull. Midside samples
    // alone can miss an edge extremum, so replace them by the three edge controls.
    for (int a = 0; a < 3; ++a)
      for (int d = 0; d < 3; ++d) {
        const auto mid = points[3 + a][d];
        points[3 + a][d] = mid + (mid - points[a][d]) / 2 +
                                (mid - points[(a + 1) % 3][d]) / 2;
        if (!std::isfinite(points[3 + a][d]))
          throw std::runtime_error("Tri6 contact bound exceeds the numeric range");
      }
  }
  Bounds box{points[0], points[0]};
  for (std::size_t a = 1; a < size; ++a)
    for (int d = 0; d < 3; ++d) {
      box.lower[d] = std::min(box.lower[d], points[a][d]);
      box.upper[d] = std::max(box.upper[d], points[a][d]);
    }
  return box;
}

template <class Accept>
std::vector<FacetPair> sweep(const std::vector<Bounds> &slave, const std::vector<Bounds> &master,
                            long double padding, const Accept &accept) {
  if (slave.empty() || master.empty())
    return {};
  Bounds span = slave.front();
  for (const auto *side : {&slave, &master})
    for (const auto &box : *side)
      for (int d = 0; d < 3; ++d) {
        span.lower[d] = std::min(span.lower[d], box.lower[d]);
        span.upper[d] = std::max(span.upper[d], box.upper[d]);
      }
  int axis = 0;
  for (int d = 1; d < 3; ++d)
    if (span.upper[d] - span.lower[d] > span.upper[axis] - span.lower[axis])
      axis = d;

  struct Event {
    long double coordinate;
    bool end, slave;
    std::size_t facet;
  };
  std::vector<Event> events;
  for (std::size_t i = 0; i < slave.size(); ++i) {
    events.push_back({slave[i].lower[axis] - padding, false, true, i});
    events.push_back({slave[i].upper[axis] + padding, true, true, i});
  }
  for (std::size_t i = 0; i < master.size(); ++i) {
    events.push_back({master[i].lower[axis], false, false, i});
    events.push_back({master[i].upper[axis], true, false, i});
  }
  // Process starts before ends at equal coordinates to retain touching bounds.
  std::sort(events.begin(), events.end(), [](const Event &a, const Event &b) {
    return std::tie(a.coordinate, a.end, a.slave, a.facet) <
           std::tie(b.coordinate, b.end, b.slave, b.facet);
  });

  std::set<std::size_t> active_slave, active_master;
  std::vector<FacetPair> candidates;
  for (const auto &event : events) {
    auto &same = event.slave ? active_slave : active_master;
    if (event.end) {
      same.erase(event.facet);
      continue;
    }
    const auto &opposite = event.slave ? active_master : active_slave;
    for (const auto other : opposite) {
      const auto s = event.slave ? event.facet : other;
      const auto m = event.slave ? other : event.facet;
      bool overlap = true;
      for (int d = 0; d < 3; ++d)
        if (d != axis)
          overlap &= slave[s].lower[d] - padding <= master[m].upper[d] &&
                     master[m].lower[d] <= slave[s].upper[d] + padding;
      if (overlap && accept(s, m))
        candidates.emplace_back(s, m);
    }
    same.insert(event.facet);
  }
  std::sort(candidates.begin(), candidates.end());
  return candidates;
}

inline bool shares_node(const job_reader::ContactFacet &a, const job_reader::ContactFacet &b) {
  for (const auto node : a.nodes)
    if (std::find(b.nodes.begin(), b.nodes.end(), node) != b.nodes.end())
      return true;
  return false;
}

inline bool oriented_for_contact(long double alignment, bool self_contact) {
  constexpr auto tolerance = 64 * std::numeric_limits<double>::epsilon();
  return self_contact ? alignment < -tolerance : alignment <= tolerance;
}

inline long double contact_search_padding(const job_reader::SurfacePair &pair) {
  if (!std::isfinite(pair.search_distance_mm) || pair.search_distance_mm < 0)
    throw std::runtime_error("broad-phase search padding must be finite and nonnegative");
  if (!std::isfinite(pair.initial_gap_offset_mm))
    throw std::runtime_error("initial_gap_offset_mm must be finite");
  // Virtual interference can close a positive geometric gap.
  const long double padding = static_cast<long double>(pair.search_distance_mm) +
                              std::max(0.0, -pair.initial_gap_offset_mm);
  if (!std::isfinite(padding))
    throw std::runtime_error("contact search padding exceeds the numeric range");
  return padding;
}

} // namespace detail

// Rebuild bounds from the supplied deformed positions. Return an ordered candidate set
// for each configured interface, with one search padding applied across each axis.
inline std::vector<std::vector<FacetPair>> broad_phase(const job_reader::SurfaceContact &contact,
                                                      const std::vector<Position> &positions) {
  std::vector<std::vector<detail::Bounds>> surfaces;
  surfaces.reserve(contact.surfaces.size());
  for (const auto &surface : contact.surfaces) {
    auto &boxes = surfaces.emplace_back();
    boxes.reserve(surface.facets.size());
    for (const auto &facet : surface.facets)
      boxes.push_back(detail::facet_bounds(facet, positions));
  }
  std::vector<std::vector<FacetPair>> result;
  result.reserve(contact.pairs.size());
  for (const auto &pair : contact.pairs) {
    const auto padding = detail::contact_search_padding(pair);
    if (pair.self_contact != (pair.slave == pair.master))
      throw std::runtime_error("self_contact requires the same surface in both roles");
    const auto &facets = contact.surfaces.at(pair.slave).facets;
    // One directed evaluation per nonadjacent pair of facets in this surface.
    const auto accept = [&](std::size_t s, std::size_t m) {
      return !pair.self_contact || (s < m && !detail::shares_node(facets[s], facets[m]));
    };
    result.push_back(detail::sweep(surfaces.at(pair.slave), surfaces.at(pair.master), padding, accept));
  }
  return result;
}

} // namespace contact_search
