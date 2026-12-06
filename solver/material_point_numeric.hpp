// SPDX-License-Identifier: MIT
#pragma once

#include <cmath>

#ifdef __CUDACC__
#define MFEM_MATERIAL_HD __host__ __device__
#else
#define MFEM_MATERIAL_HD
#endif

namespace material_point_numeric {

MFEM_MATERIAL_HD inline bool finite(double value) {
#ifdef __CUDA_ARCH__
  return ::isfinite(value);
#else
  return std::isfinite(value);
#endif
}

} // namespace material_point_numeric
