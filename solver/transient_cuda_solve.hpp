// SPDX-License-Identifier: MIT
#pragma once

#include "implicit_time_step.hpp"

#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
#include <cublas_v2.h>

#include <algorithm>

namespace transient {

// Dense reference solve on CUDA. Assembly and Newmark updates remain on
// the host. A fresh effective matrix and RHS are transferred per invocation.
class CudaAccelerationSolve {
public:
  CudaAccelerationSolve() { check(cublasCreate(&handle_)); }
  ~CudaAccelerationSolve() { cublasDestroy(handle_); }
  CudaAccelerationSolve(const CudaAccelerationSolve &) = delete;
  CudaAccelerationSolve &operator=(const CudaAccelerationSolve &) = delete;

  void operator()(const mfem::DenseMatrix &matrix, mfem::Vector &rhs, const char *singular) const {
    const int n = rhs.Size();
    if (n <= 0 || n > std::sqrt(std::numeric_limits<int>::max()) || matrix.Height() != n || matrix.Width() != n ||
        !mfem::Device::Allows(mfem::Backend::CUDA) || matrix.CheckFinite() != 0 || rhs.CheckFinite() != 0)
      throw std::runtime_error("CUDA acceleration solve requires CUDA and a finite effective system");
    mfem::Vector factors(n * n), solution(rhs);
    std::copy_n(matrix.Data(), factors.Size(), factors.HostWrite());
    auto *device_factors = factors.ReadWrite(), *device_solution = solution.ReadWrite();
    verify_device(device_factors);
    verify_device(device_solution);
    mfem::Array<double *> factor_batch(1), solution_batch(1);
    mfem::Array<const double *> const_factors(1);
    factor_batch.HostWrite()[0] = device_factors;
    const_factors.HostWrite()[0] = device_factors;
    solution_batch.HostWrite()[0] = device_solution;
    mfem::Array<int> pivots(n), factor_status(1);
    check(cublasDgetrfBatched(handle_, n, factor_batch.Read(), n, pivots.Write(), factor_status.Write(), 1));
    if (factor_status.HostRead()[0] != 0)
      throw std::runtime_error(singular);
    int solve_status = 0;
    check(cublasDgetrsBatched(handle_, CUBLAS_OP_N, n, 1, const_factors.Read(), n, pivots.Read(),
                             solution_batch.Read(), n, &solve_status, 1));
    if (solve_status != 0 || cudaDeviceSynchronize() != cudaSuccess)
      throw std::runtime_error("CUDA acceleration solve failed");
    std::copy_n(solution.HostRead(), n, rhs.HostWrite());
    if (rhs.CheckFinite() != 0)
      throw std::runtime_error("CUDA acceleration is out of range");
    ++solves_;
  }

  int solves() const { return solves_; }

private:
  static void check(cublasStatus_t status) {
    if (status != CUBLAS_STATUS_SUCCESS)
      throw std::runtime_error("cuBLAS acceleration factorization or solve failed");
  }

  static void verify_device(const double *pointer) {
    cudaPointerAttributes attributes{};
    if (cudaPointerGetAttributes(&attributes, pointer) != cudaSuccess || attributes.type != cudaMemoryTypeDevice)
      throw std::runtime_error("cuBLAS acceleration system is not CUDA resident");
  }

  cublasHandle_t handle_{};
  mutable int solves_ = 0;
};

} // namespace transient
#endif
