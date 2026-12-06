// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <mfem.hpp>
#include <stdexcept>
#include <utility>
#include <vector>

namespace modal {

namespace detail {
extern "C" void dsygv_(const int *itype, const char *jobz, const char *uplo, const int *n,
                       double *a, const int *lda, double *b, const int *ldb, double *w,
                       double *work, const int *lwork, int *info);
} // namespace detail

struct Mode {
  double angular_frequency_rad_per_s;
  mfem::Vector shape;
};

// Dense CPU reference for the constrained K phi = omega² M phi problem.
// The LP64 double-precision LAPACK driver mass-normalizes the returned
// shapes. Roundoff-level eigenvalues are returned as zero-frequency modes.
inline std::vector<Mode> first_modes(const mfem::DenseMatrix &K, const mfem::DenseMatrix &M, int count) {
  const int n = K.Height();
  if (n <= 0 || n > std::numeric_limits<int>::max() / 3 || count <= 0 ||
      K.Width() != n || M.Height() != n || M.Width() != n || K.CheckFinite() != 0 || M.CheckFinite() != 0)
    throw std::invalid_argument("Modal analysis requires matching finite square matrices and a positive mode count");
  const double epsilon = std::numeric_limits<double>::epsilon();
  for (const auto *matrix : {&K, &M}) {
    const double roundoff = 64 * epsilon * matrix->MaxMaxNorm();
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < i; ++j)
        if (std::abs((*matrix)(i, j) - (*matrix)(j, i)) > roundoff)
          throw std::invalid_argument("Modal analysis requires symmetric stiffness and mass");
  }
  mfem::DenseMatrix elastic(K), mass(M);
  const int type = 1, workspace_size = 3 * n;
  const char vectors = 'V', upper = 'U';
  int status = 0;
  std::vector<double> squared(n), workspace(workspace_size);
  detail::dsygv_(&type, &vectors, &upper, &n, elastic.Data(), &n, mass.Data(), &n,
                 squared.data(), workspace.data(), &workspace_size, &status);
  if (status > n)
    throw std::invalid_argument("Modal mass matrix must be positive definite");
  if (status != 0 || !std::all_of(squared.begin(), squared.end(), [](double value) { return std::isfinite(value); }))
    throw std::runtime_error("Modal eigensolve failed");
  const double zero = n * epsilon * std::max(std::abs(squared.front()), std::abs(squared.back()));
  if (squared.front() < -zero)
    throw std::invalid_argument("Modal stiffness has a negative eigenvalue");
  std::vector<Mode> modes;
  for (int i = 0; i < std::min(n, count); ++i) {
    const double omega = squared[i] > zero ? std::sqrt(squared[i]) : 0.;
    mfem::Vector shape(n);
    std::copy_n(elastic.GetColumn(i), n, shape.HostWrite());
    modes.push_back({omega, std::move(shape)});
  }
  return modes;
}

} // namespace modal
