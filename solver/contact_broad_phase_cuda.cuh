// SPDX-License-Identifier: MIT
#pragma once

#include <cuda_runtime.h>

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace contact_search::device {

using Count = unsigned long long;
using Index = std::uint32_t;
struct Point { double xyz[3]; };
struct Facet { Index nodes[6]; int count; };
struct Bounds { Point lower, upper; };
struct Interface {
  Index slave_begin, slave_count, master_begin, master_count;
  double padding;
};
struct Candidate { Index interface, slave, master; };

namespace detail {

__host__ __device__ inline Bounds facet_bounds(const Point *positions, const Facet &facet) {
  constexpr double infinity = HUGE_VAL;
  Bounds box{positions[facet.nodes[0]], positions[facet.nodes[0]]};
  for (int a = 1; a < facet.count; ++a)
    for (int d = 0; d < 3; ++d) {
      const double x = positions[facet.nodes[a]].xyz[d];
      double lower = x, upper = x;
      if (a >= 3) {
        const int edge = a - 3;
        const double left = positions[facet.nodes[edge]].xyz[d] * 0.5;
        const double right = positions[facet.nodes[(edge + 1) % 3]].xyz[d] * 0.5;
        // Enclose the Bernstein control 2*mid - (left + right). Expand each
        // rounding stage so close comparisons can retain uncertain candidates.
        const double sum_lo =
            nextafter(nextafter(left, -infinity) + nextafter(right, -infinity), -infinity);
        const double sum_hi =
            nextafter(nextafter(left, infinity) + nextafter(right, infinity), infinity);
        lower = nextafter(fma(2.0, x, -sum_hi), -infinity);
        upper = nextafter(fma(2.0, x, -sum_lo), infinity);
      }
      box.lower.xyz[d] = fmin(box.lower.xyz[d], lower);
      box.upper.xyz[d] = fmax(box.upper.xyz[d], upper);
    }
  return box;
}

__host__ __device__ inline bool overlaps(const Bounds &slave, const Bounds &master, double padding) {
  constexpr double infinity = HUGE_VAL;
  for (int d = 0; d < 3; ++d)
    if (nextafter(slave.lower.xyz[d] - padding, -infinity) > master.upper.xyz[d] ||
        master.lower.xyz[d] > nextafter(slave.upper.xyz[d] + padding, infinity))
      return false;
  return true;
}

constexpr unsigned block_size = 128;

static __global__ void make_bounds(const Point *positions, const Facet *facets, Bounds *bounds, Count size) {
  const Count stride = gridDim.x * blockDim.x;
  for (Count i = blockIdx.x * blockDim.x + threadIdx.x; i < size; i += stride)
    bounds[i] = facet_bounds(positions, facets[i]);
}

static __global__ void append_candidates(const Bounds *bounds, Interface pair, Index interface,
                                         Candidate *output, Count capacity, Count *required) {
  const Count size = static_cast<Count>(pair.slave_count) * pair.master_count;
  const Count stride = gridDim.x * blockDim.x;
  for (Count i = blockIdx.x * blockDim.x + threadIdx.x; i < size; i += stride) {
    const auto slave = static_cast<Index>(i / pair.master_count);
    const auto master = static_cast<Index>(i % pair.master_count);
    if (overlaps(bounds[pair.slave_begin + slave], bounds[pair.master_begin + master], pair.padding)) {
      const Count slot = atomicAdd(required, 1ULL);
      if (slot < capacity)
        output[slot] = {interface, slave, master};
    }
  }
}

inline unsigned blocks(Count size) {
  const Count count = (size - 1) / block_size + 1;
  return static_cast<unsigned>(count < 65535 ? count : 65535);
}

} // namespace detail

// Inputs and workspace are device-resident. Facets contain validated Tri3/Tri6
// rows into finite current positions. Output rows are local to each interface.
// After stream completion, required > capacity means discard the unordered prefix
// and retry with sufficient space. Zero capacity supports a count-only launch.
inline cudaError_t generate(const Point *positions, const Facet *facets, Index facet_count,
                            const std::vector<Interface> &interfaces, Bounds *bounds,
                            Candidate *output, Count capacity, Count *required, cudaStream_t stream = nullptr) {
  if (interfaces.size() > std::numeric_limits<Index>::max())
    return cudaErrorInvalidValue;
  Count maximum = 0;
  for (const auto &pair : interfaces) {
    const Count combinations = static_cast<Count>(pair.slave_count) * pair.master_count;
    if (static_cast<Count>(pair.slave_begin) + pair.slave_count > facet_count ||
        static_cast<Count>(pair.master_begin) + pair.master_count > facet_count ||
        !std::isfinite(pair.padding) || pair.padding < 0 ||
        combinations > std::numeric_limits<Count>::max() - maximum)
      return cudaErrorInvalidValue;
    maximum += combinations;
  }
  auto status = cudaMemsetAsync(required, 0, sizeof(*required), stream);
  if (status != cudaSuccess || maximum == 0)
    return status;
  detail::make_bounds<<<detail::blocks(facet_count), detail::block_size, 0, stream>>>(
      positions, facets, bounds, facet_count);
  status = cudaGetLastError();
  if (status != cudaSuccess)
    return status;
  for (Index i = 0; i < interfaces.size(); ++i) {
    const auto &pair = interfaces[i];
    const Count combinations = static_cast<Count>(pair.slave_count) * pair.master_count;
    if (combinations == 0)
      continue;
    detail::append_candidates<<<detail::blocks(combinations), detail::block_size, 0, stream>>>(
        bounds, pair, i, output, capacity, required);
    status = cudaGetLastError();
    if (status != cudaSuccess)
      return status;
  }
  return cudaSuccess;
}

} // namespace contact_search::device
