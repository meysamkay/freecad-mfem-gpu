// SPDX-License-Identifier: MIT
#pragma once

#include "contact_mortar.hpp"
#include "job_reader.hpp"
#include "tri6_surface.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace force_contact {
using Point = std::array<double, 3>;

inline Point difference(const Point &a, const Point &b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline double dot(const Point &a, const Point &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

struct Plane {
  std::size_t body;
  Point origin, normal;
  double area;
};

// A face set must belong to a single connected solid. Include the midside
// nodes in the plane check so a curved Tri6 is never flattened here.
inline std::optional<Plane> plane(const job_reader::Job &job,
                                  const job_reader::ContactSurface &surface,
                                  const std::vector<Point> &x,
                                  const std::vector<std::size_t> &body) {
  if (surface.facets.empty())
    return std::nullopt;
  const auto first = surface.facets.front().nodes[0];
  Plane p{body[first], x[first], {}, 0};
  for (const auto &face : surface.facets) {
    const auto &n = face.nodes;
    const auto &a = x[n[0]];
    Point normal = tri6::cross(difference(x[n[1]], a), difference(x[n[2]], a));
    const double size = std::sqrt(dot(normal, normal));
    if (!(size > 0))
      return std::nullopt;
    const auto opposite = job.elements[face.element].nodes[face.face].get<std::size_t>();
    const double orient = dot(normal, difference(x[opposite], a)) > 0 ? -1.0 : 1.0;
    for (auto &v : normal)
      v *= orient / size;
    if (!p.area)
      p.normal = normal;
    if (dot(normal, p.normal) < 1 - 1e-12)
      return std::nullopt;
    p.area += size * 0.5;
  }
  for (const auto &face : surface.facets)
    for (auto node : face.nodes)
      if (body[node] != p.body ||
          std::abs(dot(p.normal, difference(x[node], p.origin))) > 1e-10 * std::sqrt(p.area))
        return std::nullopt;
  return p;
}

// Estimate the loaded area from the intersection of the projected corner
// triangles. A small normal gap alone does not imply any lateral overlap.
// The full contact law still projects the actual Tri3/Tri6 geometry.
inline double overlap_area(const job_reader::SurfaceContact &contact,
                           const job_reader::SurfacePair &pair, const Plane &plane,
                           const std::vector<Point> &x,
                           const std::vector<contact_search::FacetPair> &candidates) {
  using namespace contact_search::mortar_detail;
  int axis = 0;
  for (int d = 1; d < 3; ++d)
    if (std::abs(plane.normal[d]) > std::abs(plane.normal[axis]))
      axis = d;
  const auto project = [&](const job_reader::ContactFacet &face) {
    Triangle t{};
    for (int i = 0; i < 3; ++i) {
      const auto dx = difference(x[face.nodes[i]], plane.origin);
      t.points[i] = {dx[(axis + 1) % 3], dx[(axis + 2) % 3]};
    }
    if (orient(t.points[0], t.points[1], t.points[2]) < 0)
      std::swap(t.points[1], t.points[2]);
    return t;
  };
  long double area = 0;
  for (const auto &[a, b] : candidates) {
    const auto polygon = overlap(project(contact.surfaces[pair.slave].facets[a]),
                                 project(contact.surfaces[pair.master].facets[b]));
    for (std::size_t i = 2; i < polygon.size(); ++i)
      area += std::abs(orient(polygon[0], polygon[i - 1], polygon[i]));
  }
  return static_cast<double>(area / (2 * std::abs(plane.normal[axis])));
}

struct Body {
  Point force{};
  std::array<bool, 3> fixed{};
  int interfaces = 0;
};

struct Approach {
  std::string id;
  Point n;
  double gap, area, load, penalty;
  std::vector<std::size_t> nodes;
  std::vector<Point> spin;
  double inertia = 0;
};

struct Start {
  std::vector<Approach> parts;

  std::string guidance() const {
    for (const auto &part : parts)
      if (!part.spin.empty())
        return " A frictionless body can slide or spin. Add transverse displacement guides on "
               "the loaded body and leave the compression direction free.";
    return {};
  }

  // A force on a freely translating solid cannot be balanced by an open
  // interface. Start Newton on the compressive branch. This changes only the
  // trial iterate, never the reference mesh, gap, applied loads or restraints.
  job_reader::json predict(double factor, mfem::Vector &u) const {
    auto seeds = job_reader::json::array();
    if (parts.empty() || factor <= 0 || u.Normlinf() != 0)
      return seeds;
    auto *displacement = u.HostReadWrite();
    for (const auto &part : parts) {
      const double load = factor * part.load;
      // Limit the first pressure estimate. Newton determines the actual stress.
      const double approach =
          part.gap + std::min(load / (part.penalty * part.area), 0.01 * std::sqrt(part.area));
      for (auto i : part.nodes)
        for (int d = 0; d < 3; ++d)
          displacement[3 * i + d] = approach * part.n[d];
      seeds.push_back({{"id", part.id},
                       {"gap_mm", part.gap},
                       {"approach_mm", approach},
                       {"normal_load_N", load},
                       {"free_in_plane", !part.spin.empty()}});
    }
    return seeds;
  }
};

// A frictionless plane leaves two translations and one spin undetermined on
// a completely free solid. Penalize only these components of the Newton
// *correction*. There is no regularization in the physical residual, line
// search, convergence check, reported reactions or saved displacement.
class Correction final : public mfem::Operator {
public:
  Correction(const mfem::Operator &physical, const Start &start)
      : Operator(physical.Height()), tangent(physical), initial(start) {}
  mfem::MemoryClass GetMemoryClass() const override { return tangent.GetMemoryClass(); }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    tangent.Mult(x, y);
    for (const auto &part : initial.parts) {
      if (part.spin.empty())
        continue;
      const auto *dx = x.HostRead();
      auto *dy = y.HostReadWrite();
      Point mean{};
      double spin = 0;
      const auto count = part.nodes.size();
      for (std::size_t i = 0; i < count; ++i)
        for (int d = 0; d < 3; ++d) {
          const double v = dx[3 * part.nodes[i] + d];
          mean[d] += v;
          spin += part.spin[i][d] * v;
        }
      const double normal = dot(mean, part.n);
      for (int d = 0; d < 3; ++d)
        mean[d] = (mean[d] - normal * part.n[d]) / count;
      spin /= part.inertia;
      const double stiffness = part.penalty * part.area / count;
      for (std::size_t i = 0; i < count; ++i)
        for (int d = 0; d < 3; ++d)
          dy[3 * part.nodes[i] + d] += stiffness * (mean[d] + spin * part.spin[i][d]);
    }
  }

private:
  const mfem::Operator &tangent;
  const Start &initial;
};

template <class Fixed>
Start prepare(const job_reader::Job &job, const mfem::Vector &external, const Fixed &fixed) {
  Start start;
  if (!job.surface_contact || external.Normlinf() == 0)
    return start;
  for (const auto &bc : job.input.at("dirichlet"))
    if (bc.at("value").get<double>() != 0)
      return start;
  const auto &contact = *job.surface_contact;
  const auto x = job.input.at("nodes").get<std::vector<Point>>();
  std::vector<std::size_t> body(x.size());
  std::iota(body.begin(), body.end(), 0);
  const auto root = [&](std::size_t i) {
    while (body[i] != i) {
      body[i] = body[body[i]];
      i = body[i];
    }
    return i;
  };
  for (const auto &element : job.elements) {
    const auto base = root(element.nodes.front().get<std::size_t>());
    for (const auto &n : element.nodes)
      body[root(n.get<std::size_t>())] = base;
  }
  const auto *force = external.HostRead();
  std::map<std::size_t, Body> bodies;
  for (std::size_t i = 0; i < x.size(); ++i) {
    auto &part = bodies[body[i] = root(i)];
    for (int d = 0; d < 3; ++d) {
      part.force[d] += force[3 * i + d];
      if (fixed(3 * i + d))
        part.fixed[d] = true;
    }
  }
  // Do not choose between competing contacts on the same free solid.
  for (const auto &pair : contact.pairs)
    for (auto side : {pair.slave, pair.master}) {
      std::set<std::size_t> owners;
      for (const auto &face : contact.surfaces[side].facets)
        owners.insert(body[face.nodes.front()]);
      for (auto owner : owners)
        ++bodies[owner].interfaces;
    }

  std::optional<std::vector<std::vector<contact_search::FacetPair>>> candidates;
  for (std::size_t index = 0; index < contact.pairs.size(); ++index) {
    const auto &pair = contact.pairs[index];
    if (pair.self_contact || pair.initial_gap_offset_mm != 0)
      continue;
    const auto a = plane(job, contact.surfaces[pair.slave], x, body);
    const auto b = plane(job, contact.surfaces[pair.master], x, body);
    if (!a || !b || a->body == b->body || dot(a->normal, b->normal) > -1 + 1e-12)
      continue;
    const double gap = dot(difference(b->origin, a->origin), a->normal);
    const double scale = std::min(a->area, b->area);
    const double tol = 1e-10 * std::sqrt(scale);
    if (gap < -tol || gap > pair.search_distance_mm + tol)
      continue;
    for (const Plane *moving : {&*a, &*b}) {
      const auto &part = bodies[moving->body];
      const auto &other = bodies[moving == &*a ? b->body : a->body];
      const auto &n = moving->normal;
      const double load = dot(part.force, n);
      if (part.interfaces != 1 || !(load > 1e-12 * std::sqrt(dot(part.force, part.force))))
        continue;
      bool free = true;
      for (int d = 0; d < 3; ++d)
        if (std::abs(n[d]) > 1e-12 && (part.fixed[d] || !other.fixed[d]))
          free = false;
      if (!free)
        continue;
      if (!candidates)
        candidates = contact_search::broad_phase(contact, x);
      const double area = overlap_area(contact, pair, *a, x, (*candidates)[index]);
      if (!(area > 1e-12 * scale))
        continue;
      Approach part_start{pair.id, n, std::max(gap, 0.0), area, load, pair.penalty_N_per_mm3,
                          {},      {}};
      Point center{};
      for (std::size_t i = 0; i < x.size(); ++i)
        if (body[i] == moving->body) {
          part_start.nodes.push_back(i);
          for (int d = 0; d < 3; ++d)
            center[d] += x[i][d];
        }
      for (int d = 0; d < 3; ++d) {
        center[d] /= part_start.nodes.size();
        if (part.fixed[d])
          part_start.n[d] = 0;
      }
      if (!pair.friction && !part.fixed[0] && !part.fixed[1] && !part.fixed[2]) {
        double torque = 0;
        for (auto i : part_start.nodes) {
          auto spin = tri6::cross(n, difference(x[i], center));
          part_start.spin.push_back(spin);
          part_start.inertia += dot(spin, spin);
          for (int d = 0; d < 3; ++d)
            torque += force[3 * i + d] * spin[d];
        }
        // Only a balanced, normal load admits this choice of frame.
        for (int d = 0; d < 3; ++d)
          if (std::abs(part.force[d] - n[d] * load) > 1e-10 * load)
            part_start.spin.clear();
        if (std::abs(torque) > 1e-10 * load * std::sqrt(area) || !(part_start.inertia > 0))
          part_start.spin.clear();
      }
      start.parts.push_back(std::move(part_start));
    }
  }
  return start;
}
} // namespace force_contact
