// SPDX-License-Identifier: MIT
#include <mfem.hpp>

#include <iomanip>
#include <iostream>

int main() {
  std::cout << std::setprecision(17);
  for (const auto family : {mfem::Geometry::TETRAHEDRON, mfem::Geometry::TRIANGLE}) {
    const auto &rule = mfem::IntRules.Get(family, family == mfem::Geometry::TETRAHEDRON ? 5 : 10);
    for (int i = 0; i < rule.GetNPoints(); ++i) {
      const auto &point = rule.IntPoint(i);
      std::cout << family << ' ' << point.x << ' ' << point.y << ' ' << point.z << ' ' << point.weight << '\n';
    }
  }
}
