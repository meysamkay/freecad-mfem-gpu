// SPDX-License-Identifier: MIT
#pragma once

#include "contact_penalty.hpp"

#include <mfem.hpp>

namespace contact_search {

struct MortarNormalCoupling {
  mfem::SparseMatrix gap_action; // Multiplier rows by node-major displacement columns.
  mfem::Vector initial_gap;     // Integrated gap with the same multiplier tests.
  std::vector<std::size_t> slave_nodes;
};

namespace mortar_detail {

using XY = std::array<long double, 2>;
struct Triangle {
  std::array<XY, 3> points;
  std::array<std::size_t, 3> nodes;
  long double twice_area;
};

inline long double orient(const XY &a, const XY &b, const XY &p) {
  return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
}

inline std::vector<XY> overlap(const Triangle &slave, const Triangle &master) {
  std::vector<XY> polygon(slave.points.begin(), slave.points.end()), clipped;
  for (int i = 0; i < 3 && !polygon.empty(); ++i) {
    const auto &a = master.points[i], &b = master.points[(i + 1) % 3];
    auto from = polygon.back();
    auto left = orient(a, b, from);
    clipped.clear();
    for (const auto &to : polygon) {
      const auto right = orient(a, b, to);
      if ((left < 0) != (right < 0)) {
        const auto t = left / (left - right);
        clipped.push_back({from[0] + t * (to[0] - from[0]), from[1] + t * (to[1] - from[1])});
      }
      if (right >= 0)
        clipped.push_back(to);
      from = to;
      left = right;
    }
    polygon.swap(clipped);
  }
  return polygon;
}

inline std::array<long double, 3> basis(const Triangle &face, const XY &q) {
  return {orient(face.points[1], face.points[2], q) / face.twice_area,
          orient(face.points[2], face.points[0], q) / face.twice_area,
          orient(face.points[0], face.points[1], q) / face.twice_area};
}

} // namespace mortar_detail

// P1 single mortar on opposing planar Tri3 patches, with a uniform reference
// separation and a fully covered slave surface. The fixed active interface
// has weak gap initial_gap + gap_action * u. A positive pressure multiplier
// gives physical nodal forces gap_action^T * pressure.
inline MortarNormalCoupling assemble_normal_mortar(const job_reader::ContactSurface &slave,
                                                   const job_reader::ContactSurface &master,
                                                   const std::vector<Position> &positions) {
  using namespace detail;
  using namespace mortar_detail;
  if (positions.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / 3))
    throw std::runtime_error("mortar displacement dimension exceeds sparse index range");
  const auto gather = [&](const job_reader::ContactSurface &surface) {
    if (surface.facets.empty())
      throw std::runtime_error("mortar requires nonempty surfaces");
    std::set<std::size_t> nodes;
    for (const auto &face : surface.facets) {
      if (face.nodes.size() != 3)
        throw std::runtime_error("mortar requires Tri3 facets");
      for (const auto node : face.nodes) {
        wide(positions.at(node));
        nodes.insert(node);
      }
    }
    return nodes;
  };
  const auto s_nodes = gather(slave), m_nodes = gather(master);
  for (const auto node : s_nodes)
    if (m_nodes.count(node))
      throw std::runtime_error("mortar requires disjoint slave and master node rows");
  const auto frame = contact_frame(master.facets.front(), positions);
  auto u = frame.offsets[1];
  const auto length = norm(u);
  for (auto &d : u)
    d /= length;
  const auto v = cross(frame.normal, u);
  const auto offset = [&](std::size_t node) { return difference(wide(positions[node]), frame.origin); };
  const auto gap = dot(offset(*s_nodes.begin()), frame.normal);
  long double extent = 0;
  for (const auto *side : {&s_nodes, &m_nodes})
    for (const auto node : *side)
      extent = std::max(extent, norm(offset(node)));
  const auto project = [&](const job_reader::ContactSurface &surface, bool slave_side) {
    std::vector<Triangle> triangles;
    for (const auto &face : surface.facets) {
      const auto alignment = dot(contact_frame(face, positions).normal, frame.normal);
      if ((slave_side ? -alignment : alignment) < 1 - 1e-12L)
        throw std::runtime_error("mortar requires opposing planar faces with consistent winding");
      Triangle triangle{};
      for (int a = 0; a < 3; ++a) {
        const auto node = face.nodes[a];
        const auto dx = offset(node);
        if (std::abs(dot(dx, frame.normal) - (slave_side ? gap : 0)) > 1e-12L * extent)
          throw std::runtime_error("mortar requires a uniform reference separation");
        triangle.nodes[a] = node;
        triangle.points[a] = {dot(dx, u), dot(dx, v)};
      }
      triangle.twice_area = orient(triangle.points[0], triangle.points[1], triangle.points[2]);
      if (triangle.twice_area < 0) {
        std::swap(triangle.nodes[1], triangle.nodes[2]);
        std::swap(triangle.points[1], triangle.points[2]);
        triangle.twice_area = -triangle.twice_area;
      }
      if (!(triangle.twice_area > 0))
        throw std::runtime_error("mortar projected face is degenerate");
      triangles.push_back(triangle);
    }
    return triangles;
  };
  const auto s_faces = project(slave, true), m_faces = project(master, false);
  const int rows = static_cast<int>(s_nodes.size()), cols = static_cast<int>(3 * positions.size());
  MortarNormalCoupling result{mfem::SparseMatrix(rows, cols), mfem::Vector(rows),
                              {s_nodes.begin(), s_nodes.end()}};
  result.initial_gap = 0.0;
  std::map<std::size_t, int> row_number;
  for (int i = 0; i < rows; ++i)
    row_number.emplace(result.slave_nodes[i], i);
  // A three-point degree-two rule integrates products of the two P1 traces.
  constexpr long double weights[3][3]{{2.L / 3, 1.L / 6, 1.L / 6},
                                      {1.L / 6, 2.L / 3, 1.L / 6},
                                      {1.L / 6, 1.L / 6, 2.L / 3}};
  for (const auto &s : s_faces) {
    long double covered = 0;
    for (const auto &m : m_faces) {
      const auto polygon = overlap(s, m);
      for (std::size_t k = 2; k < polygon.size(); ++k) {
        const auto &a = polygon[0], &b = polygon[k - 1], &c = polygon[k];
        const auto area2 = orient(a, b, c);
        if (area2 <= 0)
          continue;
        covered += area2;
        for (const auto &w : weights) {
          const XY q{w[0] * a[0] + w[1] * b[0] + w[2] * c[0], w[0] * a[1] + w[1] * b[1] + w[2] * c[1]};
          const auto ns = basis(s, q), nm = basis(m, q);
          for (int i = 0; i < 3; ++i) {
            const auto row = row_number.at(s.nodes[i]);
            const auto test = area2 / 6 * ns[i];
            result.initial_gap[row] += test * gap;
            for (int d = 0; d < 3; ++d) {
              const auto measure = test * frame.normal[d];
              if (measure == 0)
                continue;
              for (int j = 0; j < 3; ++j) {
                result.gap_action.Add(row, 3 * s.nodes[j] + d, measure * ns[j]);
                result.gap_action.Add(row, 3 * m.nodes[j] + d, -measure * nm[j]);
              }
            }
          }
        }
      }
    }
    if (std::abs(covered - s.twice_area) > 1e-10L * s.twice_area)
      throw std::runtime_error("mortar slave face must be fully covered exactly once by the master patch");
  }
  result.gap_action.Finalize();
  return result;
}

} // namespace contact_search
