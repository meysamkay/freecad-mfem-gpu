// SPDX-License-Identifier: MIT
#pragma once

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace fracture {

using Point2 = std::array<double, 2>;

struct ElasticField2D {
  std::array<Point2, 2> displacement_gradient; // [displacement component][coordinate]
  std::array<double, 3> stress_MPa;            // xx, yy, xy
};

// Signed linear-elastic J per unit thickness (N/mm). The contour runs
// counterclockwise about the tip, from one traction-free crack flank to the other.
// Sample stress and displacement gradient in the same frame as the contour.
// The caller chooses a path in the homogeneous region free of loads and eigenstrain.
template <typename Evaluate>
double j_integral(const std::vector<Point2> &contour_mm, int subdivisions, const Evaluate &field,
                  Point2 advance = {1., 0.}) {
  const double length = std::hypot(advance[0], advance[1]);
  if (contour_mm.size() < 2 || subdivisions < 1 || !(length > 0.) || !std::isfinite(length))
    throw std::invalid_argument("J-integral requires a path, positive quadrature subdivisions and "
                                "a finite crack direction");
  advance[0] /= length;
  advance[1] /= length;

  constexpr double gauss_points[] = {0.21132486540518711775, 0.78867513459481288225};
  double integral = 0.;
  for (std::size_t i = 1; i < contour_mm.size(); ++i) {
    const auto &start = contour_mm[i - 1];
    const auto &end = contour_mm[i];
    const double dx = end[0] - start[0], dy = end[1] - start[1];
    const double segment = std::hypot(dx, dy);
    if (!(segment > 0.) || !std::isfinite(segment))
      throw std::invalid_argument("J-integral path has a zero-length or nonfinite segment");

    // For the CCW path, n ds = (dy, -dx) dt over the segment.
    const Point2 normal_weight{0.5 * (dy / subdivisions), -0.5 * (dx / subdivisions)};
    const double advance_weight = normal_weight[0] * advance[0] + normal_weight[1] * advance[1];
    for (int sub = 0; sub < subdivisions; ++sub)
      for (double gauss : gauss_points) {
        const double t = (sub + gauss) / subdivisions;
        const auto sample = field(Point2{start[0] + t * dx, start[1] + t * dy});
        const auto &[ux, uy] = sample.displacement_gradient;
        const auto &[xx, yy, xy] = sample.stress_MPa;
        const double energy = 0.5 * (xx * ux[0] + yy * uy[1] + xy * (ux[1] + uy[0]));
        const Point2 traction_weight{xx * normal_weight[0] + xy * normal_weight[1],
                                     xy * normal_weight[0] + yy * normal_weight[1]};
        const double integrand = energy * advance_weight -
                                 traction_weight[0] * (ux[0] * advance[0] + ux[1] * advance[1]) -
                                 traction_weight[1] * (uy[0] * advance[0] + uy[1] * advance[1]);
        integral += integrand;
        if (!std::isfinite(integral))
          throw std::runtime_error(
              "J-integral stress, gradient or accumulated work is out of range");
      }
  }
  return integral;
}

} // namespace fracture
