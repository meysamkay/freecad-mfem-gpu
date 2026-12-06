// SPDX-License-Identifier: MIT
#pragma once

#include "contact_broad_phase_cuda.cuh"

#include <cfloat>

namespace contact_search::device {

struct SurfaceCoordinates { double u, v; }; // Corner weights are (1-u-v, u, v).
struct ProjectionQuery { Index facet; Point point; };
enum class ProjectionStatus { ok, invalid_input, degenerate, no_convergence };
struct Projection {
  ProjectionStatus status;
  SurfaceCoordinates uv;
  Point point, normal;
  double gap_mm, distance_mm;
};

namespace projection_detail {

using UV = SurfaceCoordinates;

__host__ __device__ inline Point operator+(Point a, Point b) {
  return {{a.xyz[0] + b.xyz[0], a.xyz[1] + b.xyz[1], a.xyz[2] + b.xyz[2]}};
}
__host__ __device__ inline Point operator-(Point a, Point b) {
  return {{a.xyz[0] - b.xyz[0], a.xyz[1] - b.xyz[1], a.xyz[2] - b.xyz[2]}};
}
__host__ __device__ inline Point operator*(double s, Point a) {
  return {{s * a.xyz[0], s * a.xyz[1], s * a.xyz[2]}};
}
__host__ __device__ inline Point operator/(Point a, double s) {
  return {{a.xyz[0] / s, a.xyz[1] / s, a.xyz[2] / s}};
}
__host__ __device__ inline double dot(Point a, Point b) {
  return a.xyz[0] * b.xyz[0] + a.xyz[1] * b.xyz[1] + a.xyz[2] * b.xyz[2];
}
__host__ __device__ inline Point cross(Point a, Point b) {
  return {{a.xyz[1] * b.xyz[2] - a.xyz[2] * b.xyz[1], a.xyz[2] * b.xyz[0] - a.xyz[0] * b.xyz[2],
           a.xyz[0] * b.xyz[1] - a.xyz[1] * b.xyz[0]}};
}
__host__ __device__ inline bool finite(Point a) {
  return isfinite(a.xyz[0]) && isfinite(a.xyz[1]) && isfinite(a.xyz[2]);
}

// The normalized map is u*du + v*dv + u²*uu + uv*mix + v²*vv.
struct Patch {
  Point du, dv, uu, mix, vv;
  __host__ __device__ Point at(UV p) const {
    return p.u * (du + p.u * uu + p.v * mix) + p.v * (dv + p.v * vv);
  }
  __host__ __device__ Point tangent_u(UV p) const { return du + (2 * p.u) * uu + p.v * mix; }
  __host__ __device__ Point tangent_v(UV p) const { return dv + p.u * mix + (2 * p.v) * vv; }
};

struct Minimum {
  UV uv{};
  double squared = HUGE_VAL;
  __host__ __device__ void offer(UV p, Point delta) {
    const double d = dot(delta, delta);
    if (d < squared) {
      uv = p;
      squared = d;
    }
  }
};

__host__ __device__ inline void search_edge(const Patch &patch, Point target, UV start, UV end,
                                            Minimum &best) {
  const double u = end.u - start.u, v = end.v - start.v;
  const Point offset = patch.at(start) - target;
  const Point b = u * patch.tangent_u(start) + v * patch.tangent_v(start);
  const Point a = (u * u) * patch.uu + (u * v) * patch.mix + (v * v) * patch.vv;
  // The distance derivative is cubic. Its turning points split [0,1] into
  // monotone intervals.
  const double c0 = dot(offset, b), c1 = dot(b, b) + 2 * dot(offset, a);
  const double c2 = 3 * dot(a, b), c3 = 2 * dot(a, a);
  const auto offer = [&](double t) {
    const UV p{start.u + t * u, start.v + t * v};
    best.offer(p, patch.at(p) - target);
  };
  if (c3 == 0) {
    offer(c1 > 0 ? fmin(1.0, fmax(0.0, -c0 / c1)) : 0);
    return;
  }
  double cuts[4] = {0};
  int count = 1;
  const double discriminant = c2 * c2 - 3 * c3 * c1;
  if (discriminant >= 0) {
    const double q = -(c2 + copysign(sqrt(discriminant), c2));
    const double r = q / (3 * c3), s = q != 0 ? c1 / q : 0;
    if (fmin(r, s) > 0 && fmin(r, s) < 1)
      cuts[count++] = fmin(r, s);
    if (fmax(r, s) > 0 && fmax(r, s) < 1)
      cuts[count++] = fmax(r, s);
  }
  cuts[count++] = 1;
  const auto derivative = [=](double t) { return ((c3 * t + c2) * t + c1) * t + c0; };
  for (int i = 0; i < count; ++i)
    offer(cuts[i]);
  for (int i = 1; i < count; ++i) {
    double lo = cuts[i - 1], hi = cuts[i];
    const double left = derivative(lo), right = derivative(hi);
    if (left == 0 || right == 0 || (left < 0) == (right < 0))
      continue;
    for (int j = 0; j < 54; ++j) {
      const double mid = (lo + hi) * 0.5;
      const double value = derivative(mid);
      if (value == 0) {
        lo = hi = mid;
        break;
      }
      if ((value < 0) == (left < 0))
        lo = mid;
      else
        hi = mid;
    }
    offer((lo + hi) * 0.5);
  }
}

__host__ __device__ inline bool interior(UV p) {
  return p.u > 0 && p.v > 0 && p.u + p.v < 1;
}

__host__ __device__ inline double search_interior(const Patch &patch, Point target, UV uv,
                                                  Minimum &best) {
  double distance = HUGE_VAL;
  for (int i = 0; i < 40; ++i) {
    const Point delta = patch.at(uv) - target;
    const Point u = patch.tangent_u(uv), v = patch.tangent_v(uv);
    const double gu = dot(delta, u), gv = dot(delta, v), gradient = hypot(gu, gv);
    distance = dot(delta, delta);
    if (gradient <= 5e-14) {
      best.offer(uv, delta);
      break;
    }
    double a = dot(u, u) + 2 * dot(delta, patch.uu), b = dot(u, v) + dot(delta, patch.mix);
    double c = dot(v, v) + 2 * dot(delta, patch.vv), det = a * c - b * b;
    if (!(a > 0 && det > 0)) {
      a = dot(u, u);
      b = dot(u, v);
      c = dot(v, v);
      const Point normal = cross(u, v);
      det = dot(normal, normal);
      if (!(det > 0))
        break;
    }
    double fraction = 1;
    for (; fraction >= 1e-10; fraction *= 0.5) {
      const UV next{uv.u + fraction * (b * gv - c * gu) / det,
                    uv.v + fraction * (b * gu - a * gv) / det};
      if (!interior(next))
        continue;
      const Point trial = patch.at(next) - target;
      const double d = dot(trial, trial);
      const double g = hypot(dot(trial, patch.tangent_u(next)), dot(trial, patch.tangent_v(next)));
      if (d < distance || (d <= distance + 8 * DBL_EPSILON * distance && g < gradient)) {
        uv = next;
        break;
      }
    }
    if (fraction < 1e-10)
      break;
  }
  return distance;
}

} // namespace projection_detail

// Closed-face Euclidean projection on a linear triangle or a regular quadratic
// patch. The signed gap is (query - point) along the winding-based unit normal.
__host__ __device__ inline Projection project_one(const Point *positions, Index position_count,
                                                  const Facet *facets, Index facet_count,
                                                  ProjectionQuery query) {
  using namespace projection_detail;
  if (query.facet >= facet_count)
    return {ProjectionStatus::invalid_input};
  const auto &facet = facets[query.facet];
  if ((facet.count != 3 && facet.count != 6) || facet.nodes[0] >= position_count)
    return {ProjectionStatus::invalid_input};
  const Point origin = positions[facet.nodes[0]];
  Point local[6]{};
  double scale = 0;
  for (int a = 1; a < facet.count; ++a) {
    if (facet.nodes[a] >= position_count)
      return {ProjectionStatus::invalid_input};
    local[a] = positions[facet.nodes[a]] - origin;
    if (!finite(local[a]))
      return {ProjectionStatus::invalid_input};
    for (double x : local[a].xyz)
      scale = fmax(scale, fabs(x));
  }
  if (!(scale > 0))
    return {ProjectionStatus::degenerate};
  const Point target = (query.point - origin) / scale;
  if (!finite(target))
    return {ProjectionStatus::invalid_input};
  for (int a = 1; a < facet.count; ++a)
    local[a] = local[a] / scale;
  Patch patch{local[1], local[2], {}, {}, {}};
  if (facet.count == 6) {
    const Point ab = 4 * (local[3] - 0.5 * local[1]);
    const Point bc = 4 * (local[4] - 0.5 * (local[1] + local[2]));
    const Point ca = 4 * (local[5] - 0.5 * local[2]);
    patch = {local[1] + ab, local[2] + ca, -1 * ab, bc - ab - ca, -1 * ca};
  }
  Minimum best;
  search_edge(patch, target, {0, 0}, {1, 0}, best);
  search_edge(patch, target, {1, 0}, {0, 1}, best);
  search_edge(patch, target, {0, 1}, {0, 0}, best);
  if (facet.count == 3) {
    const Point area = cross(patch.du, patch.dv);
    const double area2 = dot(area, area);
    if (!(area2 > 0))
      return {ProjectionStatus::degenerate};
    const UV uv{dot(cross(target, patch.dv), area) / area2,
                dot(cross(patch.du, target), area) / area2};
    if (interior(uv))
      best.offer(uv, patch.at(uv) - target);
  } else {
    double interior2 = search_interior(patch, target, {1.0 / 3, 1.0 / 3}, best);
    for (int i = 1; i < 5; ++i)
      for (int j = 1; i + j < 5; ++j)
        interior2 = fmin(interior2, search_interior(patch, target, {i / 5.0, j / 5.0}, best));
    if (interior2 + 1e-13 * fmax(1.0, best.squared) < best.squared)
      return {ProjectionStatus::no_convergence};
  }
  if (!isfinite(best.squared))
    return {ProjectionStatus::no_convergence};
  const Point area = cross(patch.tangent_u(best.uv), patch.tangent_v(best.uv));
  const double area_scale = hypot(hypot(area.xyz[0], area.xyz[1]), area.xyz[2]);
  if (!(area_scale > 0))
    return {ProjectionStatus::degenerate};
  const Point point = patch.at(best.uv), normal = area / area_scale;
  const double gap = scale * dot(target - point, normal), distance = scale * sqrt(best.squared);
  const Point world = origin + scale * point;
  if (!finite(world) || !isfinite(gap) || !isfinite(distance))
    return {ProjectionStatus::invalid_input};
  return {ProjectionStatus::ok, best.uv, world, normal, gap, distance};
}

namespace projection_detail {
static __global__ void project_batch(const Point *positions, Index position_count, const Facet *facets,
                                      Index facet_count, const ProjectionQuery *queries, Index size,
                                      Projection *output) {
  const Count stride = gridDim.x * blockDim.x;
  for (Count i = blockIdx.x * blockDim.x + threadIdx.x; i < size; i += stride)
    output[i] = project_one(positions, position_count, facets, facet_count, queries[i]);
}
} // namespace projection_detail

// Inputs and results stay on the supplied stream's device. Each encounter has
// its own status so an invalid face does not silently become a valid contact.
inline cudaError_t project(const Point *positions, Index position_count, const Facet *facets,
                           Index facet_count, const ProjectionQuery *queries, Index query_count,
                           Projection *output, cudaStream_t stream = nullptr) {
  if (query_count == 0)
    return cudaSuccess;
  projection_detail::project_batch<<<detail::blocks(query_count), detail::block_size, 0, stream>>>(
      positions, position_count, facets, facet_count, queries, query_count, output);
  return cudaGetLastError();
}

} // namespace contact_search::device
