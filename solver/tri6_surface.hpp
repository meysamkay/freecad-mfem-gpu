// SPDX-License-Identifier: MIT
#pragma once

#include <array>
#include <cmath>
#include <mfem.hpp>
#include <stdexcept>

namespace tri6 {

using Vector = std::array<double, 3>;
using Nodes = std::array<Vector, 6>;

struct SurfacePoint {
  std::array<double, 6> shape;
  std::array<double, 6> shape_du, shape_dv;
  Vector tangent_u, tangent_v;
  Vector area_vector;
  double area_scale;
};

inline Vector cross(const Vector &a, const Vector &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

inline const mfem::IntegrationRule &surface_rule() {
  return mfem::IntRules.Get(mfem::Geometry::TRIANGLE, 10);
}

// Supply the outward corner order (a,b,c), then midsides (ab,bc,ca).
inline SurfacePoint evaluate_surface(const Nodes &nodes, double u, double v) {
  const double lambda[3] = {1.0 - u - v, u, v};
  constexpr double du[3] = {-1.0, 1.0, 0.0};
  constexpr double dv[3] = {-1.0, 0.0, 1.0};
  SurfacePoint surface{};
  for (int i = 0; i < 3; ++i) {
    surface.shape[i] = lambda[i] * (2.0 * lambda[i] - 1.0);
    surface.shape_du[i] = (4.0 * lambda[i] - 1.0) * du[i];
    surface.shape_dv[i] = (4.0 * lambda[i] - 1.0) * dv[i];
    const int j = (i + 1) % 3;
    surface.shape[3 + i] = 4.0 * lambda[i] * lambda[j];
    surface.shape_du[3 + i] = 4.0 * (du[i] * lambda[j] + lambda[i] * du[j]);
    surface.shape_dv[3 + i] = 4.0 * (dv[i] * lambda[j] + lambda[i] * dv[j]);
  }

  for (int i = 1; i < 6; ++i)
    for (int d = 0; d < 3; ++d) {
      const double offset = nodes[i][d] - nodes[0][d];
      surface.tangent_u[d] += offset * surface.shape_du[i];
      surface.tangent_v[d] += offset * surface.shape_dv[i];
    }
  surface.area_vector = cross(surface.tangent_u, surface.tangent_v);
  const auto &[x, y, z] = surface.area_vector;
  surface.area_scale = std::hypot(x, y, z);
  if (!std::isfinite(surface.area_scale) || surface.area_scale == 0.0)
    throw std::runtime_error("degenerate or non-finite Tri6 surface Jacobian");
  return surface;
}

// Reference-geometry dead loads. Positive pressure acts against the outward normal.
inline std::array<Vector, 6> integrate_surface_load(const Nodes &nodes, const Vector &traction,
                                                    double pressure) {
  std::array<Vector, 6> forces{};
  const auto &rule = surface_rule();
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto &p = rule.IntPoint(q);
    const auto surface = evaluate_surface(nodes, p.x, p.y);
    Vector weighted_traction;
    for (int d = 0; d < 3; ++d)
      weighted_traction[d] =
          p.weight * (traction[d] * surface.area_scale - pressure * surface.area_vector[d]);
    for (int i = 0; i < 6; ++i)
      for (int d = 0; d < 3; ++d)
        forces[i][d] += surface.shape[i] * weighted_traction[d];
  }
  return forces;
}

inline std::array<Vector, 6> integrate_constant_traction(const Nodes &nodes,
                                                         const Vector &traction) {
  return integrate_surface_load(nodes, traction, 0.0);
}

} // namespace tri6
