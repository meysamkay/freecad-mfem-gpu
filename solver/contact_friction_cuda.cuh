// SPDX-License-Identifier: MIT
#pragma once

#include "contact_broad_phase_cuda.cuh"
#include "contact_friction_linearization.hpp"

namespace contact_search::device {

using FrictionHistory = friction_detail::State;

struct FrictionInput {
  FrictionPointParameters parameters;
  double gap_mm;
  double increment_mm[2];
};

struct FrictionEvaluation {
  Point slave_force_N; // Normal, then the two components in the supplied frame.
  double plastic_increment_mm[2];
  FrictionStatus status;
};

namespace friction_cuda_detail {

__host__ __device__ inline bool evaluate(const FrictionInput &point, const FrictionHistory &committed,
                                        FrictionHistory &trial, FrictionEvaluation &output) {
  using namespace friction_detail;
  const auto &p = point.parameters;
  if (!finite(point.gap_mm) || !finite(p.area_mm2) || p.area_mm2 <= 0 ||
      !finite(p.normal_stiffness_MPa_per_mm) || p.normal_stiffness_MPa_per_mm <= 0)
    return false;
  const double pressure = point.gap_mm < 0 ? -p.normal_stiffness_MPa_per_mm * point.gap_mm : 0;
  Trial result;
  if (coulomb(committed, point.increment_mm, pressure, p.coefficient,
              p.tangential_stiffness_MPa_per_mm, result) != Error::none)
    return false;
  const Point force{{p.area_mm2 * pressure, p.area_mm2 * result.traction[0], p.area_mm2 * result.traction[1]}};
  if (!finite(force.xyz[0]) || !finite(force.xyz[1]) || !finite(force.xyz[2]))
    return false;
  trial = result.history;
  output = {force, {result.plastic_increment[0], result.plastic_increment[1]}, result.status};
  return true;
}

static __global__ void evaluate_batch(const FrictionInput *points, const FrictionHistory *committed,
                                       FrictionHistory *trial, FrictionEvaluation *output, Index size, int *error) {
  const Count stride = gridDim.x * blockDim.x;
  for (Count i = blockIdx.x * blockDim.x + threadIdx.x; i < size; i += stride)
    if (!evaluate(points[i], committed[i], trial[i], output[i]))
      atomicExch(error, 1);
}

} // namespace friction_cuda_detail

// All buffers reside on the device. Initialize error to zero. After the stream
// completes, promote the separate trial buffer only for an accepted step with
// error == 0. Discarding a trial leaves committed history intact.
inline cudaError_t evaluate_friction_batch(const FrictionInput *points, const FrictionHistory *committed,
                                           FrictionHistory *trial, FrictionEvaluation *output,
                                           Index size, int *error, cudaStream_t stream = nullptr) {
  if (size == 0)
    return cudaSuccess;
  if (!points || !committed || !trial || committed == trial || !output || !error)
    return cudaErrorInvalidValue;
  friction_cuda_detail::evaluate_batch<<<detail::blocks(size), detail::block_size, 0, stream>>>(
      points, committed, trial, output, size, error);
  return cudaGetLastError();
}

} // namespace contact_search::device
