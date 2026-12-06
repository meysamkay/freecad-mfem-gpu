// SPDX-License-Identifier: MIT
#pragma once

#include "contact_friction_transport.hpp"
#include "contact_penalty.hpp"

#include <map>

namespace tet4_friction {
using contact_search::FrictionFrame;
using contact_search::Position;
using contact_search::TangentialHistory;
using contact_search::TangentialVector;
using job_reader::json;

// A slave quadrature point keeps its history across a change of master facet.
using Sample = std::array<std::size_t, 3>; // Interface, slave facet, quadrature slot.
struct Anchor {
  std::size_t master;
  std::array<double, 3> shape;
  double gap_mm;
};
struct Point {
  std::optional<Anchor> anchor;
  TangentialHistory slip;
};
using History = std::map<Sample, Point>;

inline bool enabled(const std::optional<job_reader::SurfaceContact> &contact) {
  return contact && std::any_of(contact->pairs.begin(), contact->pairs.end(),
                                [](const auto &pair) { return pair.friction.has_value(); });
}

inline FrictionFrame frame(const job_reader::ContactFacet &facet, const std::vector<Position> &positions) {
  const auto linear = contact_search::detail::contact_frame(facet, positions);
  const auto &u = linear.offsets[1], &v = linear.offsets[2];
  return contact_search::make_friction_frame({double(u[0]), double(u[1]), double(u[2])},
                                              {double(v[0]), double(v[1]), double(v[2])});
}

struct Force {
  Point point;
  Position slave_N;
};

struct Prepared {
  FrictionFrame chart;
  TangentialHistory slip;
  TangentialVector increment;
};

inline Prepared prepare(const Point &committed, const Anchor &current, const job_reader::ContactFacet &slave,
                        const long double (&slave_shape)[3], const job_reader::ContactSurface &master,
                        const std::vector<Position> &positions) {
  const auto chart = frame(master.facets[current.master], positions);
  auto slip = committed.slip;
  TangentialVector increment{};
  if (const auto &anchor = committed.anchor) {
    const auto &old_facet = master.facets[anchor->master];
    const auto old_chart = anchor->master == current.master ? chart : frame(old_facet, positions);
    if (anchor->master != current.master)
      slip = contact_search::transport_tangential_history(slip, old_chart, chart);

    // Follow the old projected material point. Remove the old normal gap
    // carried into the current material frame before measuring tangential motion.
    Position relative{};
    const auto &origin = positions[old_facet.nodes[0]];
    for (int d = 0; d < 3; ++d) {
      long double separation = -anchor->gap_mm * old_chart.normal[d];
      for (int a = 0; a < 3; ++a)
        separation += slave_shape[a] * (static_cast<long double>(positions[slave.nodes[a]][d]) - origin[d])
                    - anchor->shape[a] * (static_cast<long double>(positions[old_facet.nodes[a]][d]) - origin[d]);
      relative[d] = static_cast<double>(separation);
    }
    increment = contact_search::friction_to_local(chart, relative);
  }
  return {chart, slip, increment};
}

inline Force evaluate(const Prepared &prepared, const Anchor &current, const job_reader::SurfacePair::Coulomb &law,
                      double pressure, double area) {
  const auto trial = contact_search::update_coulomb(prepared.slip, prepared.increment, pressure, law.coefficient,
                                                    law.tangential_stiffness_MPa_per_mm);
  auto force = contact_search::friction_to_global(prepared.chart, trial.slave_traction_MPa);
  for (auto &value : force)
    value *= area;
  return {{current, trial.history}, force};
}

inline json save(const History &history) {
  auto rows = json::array();
  for (const auto &[id, point] : history) {
    json row = {{"sample", id}, {"elastic_slip_mm", point.slip.elastic_slip_mm},
                {"accumulated_slip_mm", point.slip.accumulated_slip_mm}};
    if (const auto &anchor = point.anchor)
      row["anchor"] = {{"master", anchor->master}, {"shape", anchor->shape}, {"gap_mm", anchor->gap_mm}};
    rows.push_back(std::move(row));
  }
  return rows;
}

inline History restore(const json &rows, const job_reader::SurfaceContact &contact) {
  const auto check = [](bool valid) {
    if (!valid)
      throw std::runtime_error("Invalid checkpoint contact_friction state");
  };
  const auto index = [&](const json &value, std::size_t size) {
    check(job_reader::is_nonnegative_integer(value) && value.get<std::uint64_t>() < size);
    return value.get<std::size_t>();
  };
  const auto real = [&](const json &value) {
    check(value.is_number() && std::isfinite(value.get<double>()));
    return value.get<double>();
  };
  History history;
  check(rows.is_array());
  for (const auto &row : rows) {
    const auto &id = row.at("sample"), &elastic = row.at("elastic_slip_mm");
    check(id.is_array() && id.size() == 3 && elastic.is_array() && elastic.size() == 2);
    const auto i = index(id[0], contact.pairs.size());
    const auto &pair = contact.pairs[i];
    check(pair.friction.has_value());
    const auto &slave = contact.surfaces[pair.slave].facets;
    const auto &master = contact.surfaces[pair.master].facets;
    const Sample key{i, index(id[1], slave.size()), index(id[2], 3)};
    Point point{std::nullopt, {{real(elastic[0]), real(elastic[1])}, real(row.at("accumulated_slip_mm"))}};
    check(point.slip.accumulated_slip_mm >= 0);
    if (const auto anchor = row.find("anchor"); anchor != row.end()) {
      const auto m = index(anchor->at("master"), master.size());
      check(!pair.self_contact || (key[1] < m && !contact_search::detail::shares_node(slave[key[1]], master[m])));
      const auto &shape = anchor->at("shape");
      check(shape.is_array() && shape.size() == 3);
      const std::array<double, 3> weights{real(shape[0]), real(shape[1]), real(shape[2])};
      check(*std::min_element(weights.begin(), weights.end()) >= 0 &&
            std::abs(weights[0] + weights[1] + weights[2] - 1) <= 1e-12);
      point.anchor = Anchor{m, weights, real(anchor->at("gap_mm"))};
    } else {
      check(point.slip.elastic_slip_mm == TangentialVector{});
    }
    check(history.emplace(key, point).second);
  }
  return history;
}

inline History restore_checkpoint(const json &snapshot, const std::optional<job_reader::SurfaceContact> &contact) {
  const auto rows = snapshot.find("contact_friction");
  if (enabled(contact) != (rows != snapshot.end()))
    throw std::runtime_error("Checkpoint contact_friction state does not match the job");
  return rows == snapshot.end() ? History{} : restore(*rows, *contact);
}
} // namespace tet4_friction
