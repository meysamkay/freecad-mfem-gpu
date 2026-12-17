// SPDX-License-Identifier: MIT
#pragma once

#include "contact_projection_cuda.cuh"

namespace contact_search::device {

struct ContactRulePoint { SurfaceCoordinates uv; double weight; };
struct NormalContactBatch {
  const Point *positions;
  Index position_count;
  const Facet *facets;
  Index facet_count;
  Interface pair;
  Index interface;
  const ContactRulePoint *rule;
  Index rule_count;
  double penalty;
  bool use_selected_facet = false; // one-sided tangent at shared edges
};
constexpr Index inactive_master = ~Index{0};
struct ActiveContact {
  Index master = inactive_master; // Row local to the master surface.
  SurfaceCoordinates uv{};
  double gap = 0;
  int edge = -1;
};

namespace normal_detail {
using namespace projection_detail;

struct Geometry {
  Point point, u, v;
  double shape[6], du[6], dv[6];
};

__host__ __device__ inline double length(Point p) {
  return hypot(hypot(p.xyz[0], p.xyz[1]), p.xyz[2]);
}

__host__ __device__ inline Geometry geometry(const NormalContactBatch &b, const Facet &facet, UV uv) {
  const double lambda[3] = {1 - uv.u - uv.v, uv.u, uv.v};
  constexpr double du[3] = {-1, 1, 0}, dv[3] = {-1, 0, 1};
  Geometry g{};
  for (int i = 0; i < 3; ++i) {
    const int j = (i + 1) % 3;
    g.shape[i] = lambda[i] * (2 * lambda[i] - 1);
    g.du[i] = (4 * lambda[i] - 1) * du[i];
    g.dv[i] = (4 * lambda[i] - 1) * dv[i];
    g.shape[3 + i] = 4 * lambda[i] * lambda[j];
    g.du[3 + i] = 4 * (du[i] * lambda[j] + lambda[i] * du[j]);
    g.dv[3 + i] = 4 * (dv[i] * lambda[j] + lambda[i] * dv[j]);
  }
  const Point origin = b.positions[facet.nodes[0]];
  Point offset{};
  for (int a = 1; a < 6; ++a) {
    const Point x = b.positions[facet.nodes[a]] - origin;
    offset = offset + g.shape[a] * x;
    g.u = g.u + g.du[a] * x;
    g.v = g.v + g.dv[a] * x;
  }
  g.point = origin + offset;
  return g;
}

__host__ __device__ inline bool select(const NormalContactBatch &b, Index slave, Index q,
                                      const Candidate *candidates, Count count, ActiveContact &active) {
  const auto &face = b.facets[b.pair.slave_begin + slave];
  if (face.count != 6 || !isfinite(b.penalty) || b.penalty <= 0)
    return false;
  const auto s = geometry(b, face, b.rule[q].uv);
  const auto area = cross(s.u, s.v);
  const double area_scale = length(area);
  if (!(area_scale > 0) || !isfinite(area_scale))
    return false;
  Projection best{};
  Index row = inactive_master;
  double best_scale = 0;
  constexpr double epsilon = 64 * DBL_EPSILON;
  for (Count i = 0; i < count; ++i) {
    const auto &candidate = candidates[i];
    if (candidate.interface != b.interface || candidate.slave != slave)
      continue;
    const Index id = b.pair.master_begin + candidate.master;
    const auto &master = b.facets[id];
    if (master.count != 6)
      return false;
    const auto p = project_one(b.positions, b.position_count, b.facets, b.facet_count, {id, s.point});
    if (p.status != ProjectionStatus::ok)
      return false;
    if (dot(area / area_scale, p.normal) > epsilon)
      continue;
    double scale = p.distance_mm;
    for (int a = 1; a < 6; ++a)
      scale = fmax(scale, length(b.positions[master.nodes[a]] - b.positions[master.nodes[0]]));
    if (length(cross(s.point - p.point, p.normal)) > 1e-10 * scale)
      continue;
    const double delta = p.distance_mm - best.distance_mm;
    const double tie = epsilon * fmax(scale, best_scale);
    if (row == inactive_master || delta < -tie || (fabs(delta) <= tie && candidate.master < row)) {
      row = candidate.master;
      best = p;
      best_scale = scale;
    }
  }
  if (row != inactive_master && best.gap_mm < 0)
    active = {row, best.uv, best.gap_mm};
  return true;
}

__host__ __device__ inline Point interpolate(const Point *direction, const Facet &facet, const double *shape) {
  Point result{};
  for (int a = 0; a < 6; ++a)
    result = result + shape[a] * direction[facet.nodes[a]];
  return result;
}

struct Contribution { Point slave[6], master[6]; };

__host__ __device__ inline bool evaluate(const NormalContactBatch &b, const Facet &sf, const Facet &mf,
                                        Index q, const ActiveContact &active, const Point *direction,
                                        Contribution &result) {
  const auto s = geometry(b, sf, b.rule[q].uv);
  const auto m = geometry(b, mf, active.uv);
  const Point sa = cross(s.u, s.v), ma = cross(m.u, m.v);
  const double js = length(sa), jm = length(ma);
  if (!(js > 0 && jm > 0))
    return false;
  const double gap = active.gap, scale = b.penalty * b.rule[q].weight * js;
  const Point n = active.edge >= 0 ? (s.point - m.point) / gap : ma / jm;
  Point force = (scale * gap) * n;
  Point shape_force{};
  double u = 0, v = 0;
  if (direction) {
    if (!b.use_selected_facet && fmin(active.uv.u, fmin(active.uv.v, 1 - active.uv.u - active.uv.v)) <= 64 * DBL_EPSILON)
      return false;
    const auto relative = interpolate(direction, sf, s.shape) - interpolate(direction, mf, m.shape);
    const auto mu = interpolate(direction, mf, m.du), mv = interpolate(direction, mf, m.dv);
    Point x[6]{};
    for (int a = 1; a < 6; ++a)
      x[a] = b.positions[mf.nodes[a]] - b.positions[mf.nodes[0]];
    const Point uu = 4 * x[1] - 8 * x[3], uv = 4 * (x[4] - x[3] - x[5]), vv = 4 * x[2] - 8 * x[5];
    // Linearize (x_slave - x_master) · x_master,i = 0.
    const double a = dot(m.u, m.u) - gap * dot(n, uu), h = dot(m.u, m.v) - gap * dot(n, uv);
    const double c = dot(m.v, m.v) - gap * dot(n, vv), det = a * c - h * h;
    if (!(a > 0 && det > 0) || !isfinite(det))
      return false;
    const double ru = dot(m.u, relative) + gap * dot(n, mu), rv = dot(m.v, relative) + gap * dot(n, mv);
    u = (c * ru - h * rv) / det;
    v = (a * rv - h * ru) / det;
    if (active.edge >= 0) {
      const double x = active.edge == 1 ? 0 : 1, y = active.edge == 2 ? 0 : -1;
      const double dt = (x * ru + y * rv) / (x * x * a + 2 * x * y * h + y * y * c);
      u = x * dt;
      v = y * dt;
    }
    const Point dma = cross(mu + u * uu + v * uv, m.v) + cross(m.u, mv + u * uv + v * vv);
    const Point dn = active.edge >= 0
        ? (relative - u * m.u - v * m.v - dot(n, relative) * n) / gap
        : (dma - dot(n, dma) * n) / jm;
    const Point dsa = cross(interpolate(direction, sf, s.du), s.v) +
                      cross(s.u, interpolate(direction, sf, s.dv));
    shape_force = force;
    force = scale * ((dot(n, relative) + gap * dot(sa, dsa) / (js * js)) * n + gap * dn);
  }
  for (int a = 0; a < 6; ++a) {
    result.slave[a] = s.shape[a] * force;
    result.master[a] = -m.shape[a] * force - (m.du[a] * u + m.dv[a] * v) * shape_force;
    if (!finite(result.slave[a]) || !finite(result.master[a]))
      return false;
  }
  return true;
}

static __global__ void select_batch(NormalContactBatch b, const Candidate *candidates, Count capacity,
                                     const Count *required, ActiveContact *active, int *error) {
  const Count size = static_cast<Count>(b.pair.slave_count) * b.rule_count;
  const Count stride = gridDim.x * blockDim.x;
  for (Count i = blockIdx.x * blockDim.x + threadIdx.x; i < size; i += stride) {
    active[i] = {};
    if (*required > capacity || !select(b, i / b.rule_count, i % b.rule_count, candidates, *required, active[i]))
      atomicExch(error, 1);
  }
}

static __global__ void apply_batch(NormalContactBatch b, const ActiveContact *active,
                                    const Point *direction, Point *output, int *error) {
  const Count size = static_cast<Count>(b.pair.slave_count) * b.rule_count;
  const Count stride = gridDim.x * blockDim.x;
  for (Count i = blockIdx.x * blockDim.x + threadIdx.x; i < size; i += stride) {
    if (active[i].master == inactive_master)
      continue;
    const auto &s = b.facets[b.pair.slave_begin + i / b.rule_count];
    const auto &m = b.facets[b.pair.master_begin + active[i].master];
    Contribution contribution;
    if (!evaluate(b, s, m, i % b.rule_count, active[i], direction, contribution)) {
      atomicExch(error, 1);
      continue;
    }
    for (int a = 0; a < 6; ++a)
      for (int d = 0; d < 3; ++d) {
        atomicAdd(&output[s.nodes[a]].xyz[d], contribution.slave[a].xyz[d]);
        atomicAdd(&output[m.nodes[a]].xyz[d], contribution.master[a].xyz[d]);
      }
  }
}
} // namespace normal_detail

// Work on validated Tri6 connectivity and device-resident broad-phase output.
// The caller initializes error and the nodal accumulator to zero. A nonzero
// error invalidates the operation. Active storage is slave_count * rule_count.
inline cudaError_t refresh_normal_contact(NormalContactBatch b, const Candidate *candidates, Count capacity,
                                         const Count *required, ActiveContact *active, int *error,
                                         cudaStream_t stream = nullptr) {
  const Count size = static_cast<Count>(b.pair.slave_count) * b.rule_count;
  if (size == 0)
    return cudaSuccess;
  normal_detail::select_batch<<<detail::blocks(size), detail::block_size, 0, stream>>>(
      b, candidates, capacity, required, active, error);
  return cudaGetLastError();
}

// Use the same geometry as refresh. A null direction accumulates the residual,
// and a supplied direction accumulates the smooth-branch tangent action.
inline cudaError_t apply_normal_contact(NormalContactBatch b, const ActiveContact *active,
                                       const Point *direction, Point *output, int *error,
                                       cudaStream_t stream = nullptr) {
  const Count size = static_cast<Count>(b.pair.slave_count) * b.rule_count;
  if (size == 0)
    return cudaSuccess;
  normal_detail::apply_batch<<<detail::blocks(size), detail::block_size, 0, stream>>>(
      b, active, direction, output, error);
  return cudaGetLastError();
}

} // namespace contact_search::device
