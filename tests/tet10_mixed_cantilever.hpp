// SPDX-License-Identifier: MIT
#pragma once

#include "tet10_assembly.hpp"

namespace mixed_test {

using tet10::Point;

struct Beam {
  job_reader::Job job;
  mfem::Array<int> clamp;
  mfem::Vector load;
};

inline Beam cantilever(int n) {
  auto mesh = mfem::Mesh::MakeCartesian3D(4 * n, n, n, mfem::Element::TETRAHEDRON, 4, 1, 1);
  using job_reader::json;
  std::vector<Point> points;
  auto elements = json::array();
  for (int i = 0; i < mesh.GetNV(); ++i) {
    const auto *v = mesh.GetVertex(i);
    points.push_back({v[0], v[1], v[2]});
  }
  std::map<std::pair<int, int>, int> midsides;
  mfem::Array<int> corners;
  for (int e = 0; e < mesh.GetNE(); ++e) {
    mesh.GetElementVertices(e, corners);
    std::vector<int> cell(corners.begin(), corners.end());
    for (int a = 0; a < 4; ++a)
      for (int b = a + 1; b < 4; ++b) {
        const auto edge = std::minmax(corners[a], corners[b]);
        const auto [entry, inserted] = midsides.try_emplace(edge, static_cast<int>(points.size()));
        if (inserted) {
          const auto &x = points[edge.first], &y = points[edge.second];
          points.push_back({(x[0] + y[0]) / 2, (x[1] + y[1]) / 2, (x[2] + y[2]) / 2});
        }
        cell.push_back(entry->second);
      }
    elements.push_back({{"type", "tet10"}, {"nodes", cell}, {"region", 7}});
  }
  Beam beam{job_reader::read({{"schema_version", 2},
                             {"units", "mm_N_MPa"},
                             {"nodes", points},
                             {"elements", std::move(elements)},
                             {"material", {{"young_modulus", 1000}, {"poisson_ratio", 0.499999}}}}),
            {}, mfem::Vector(3 * static_cast<int>(points.size()))};
  beam.load = 0.0;
  for (int i = 0; i < static_cast<int>(points.size()); ++i)
    if (points[i][0] == 0.0)
      for (int d = 0; d < 3; ++d)
        beam.clamp.Append(3 * i + d);
  for (const auto &element : beam.job.elements) {
    int tip[4], count = 0;
    for (int a = 0; a < 4; ++a) {
      const int node = element.nodes[a].get<int>();
      if (points[node][0] == 4.0)
        tip[count++] = node;
    }
    if (count != 3)
      continue;
    // Each end triangle has area 1/(2*n²). A -1 MPa shear traction on a planar
    // quadratic triangle adds -area/3 at its three midsides and zero at the corners.
    for (int a = 0; a < 3; ++a) {
      const auto edge = std::minmax(tip[a], tip[(a + 1) % 3]);
      beam.load(3 * midsides.at(edge) + 2) -= 1.0 / (6 * n * n);
    }
  }
  return beam;
}

} // namespace mixed_test
