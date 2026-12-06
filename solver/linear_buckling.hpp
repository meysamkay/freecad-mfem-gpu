// SPDX-License-Identifier: MIT
#pragma once

#include "shell_kinematics.hpp"

#include <algorithm>
#include <utility>
#include <vector>

// Reference CPU eigensolve uses the LP64 double-precision LAPACK driver.
extern "C" void dsygv_(const int *itype, const char *jobz, const char *uplo, const int *n,
                       double *a, const int *lda, double *b, const int *ldb, double *w,
                       double *work, const int *lwork, int *info);

namespace linear_buckling {

// Positive compression contributes -G to the tangent. Cubic Hermite
// ordering is (w0, dw0/dx, w1, dw1/dx) for one beam bending plane.
inline mfem::DenseMatrix beam_geometric_stiffness(double length_mm, double compression_N) {
  if (!std::isfinite(length_mm) || length_mm <= 0 || !std::isfinite(compression_N))
    throw std::invalid_argument("Beam geometric stiffness requires positive finite length and finite force");
  mfem::DenseMatrix G(4);
  G = 0.;
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 4);
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto &point = rule.IntPoint(q);
    const double x = point.x, d = 6 * x * (1 - x) / length_mm;
    const double slope[] = {-d, (1 - x) * (1 - 3 * x), d, x * (3 * x - 2)};
    const double weight = compression_N * length_mm * point.weight;
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        G(i, j) += weight * slope[i] * slope[j];
  }
  if (G.CheckFinite() != 0)
    throw std::invalid_argument("Beam geometric stiffness is out of range");
  return G;
}

// Constant (Cxx, Cyy, Cxy) membrane compression resultants in N/mm, in
// the FlatTri6 local frame. Only the six transverse translations enter.
inline mfem::DenseMatrix plate_geometric_stiffness(
    const std::array<tri6::Vector, 3> &corners, const std::array<double, 3> &compression) {
  const shell_kinematics::FlatTri6 shell(corners);
  const auto &[xx, yy, xy] = compression;
  if (!std::isfinite(xx) || !std::isfinite(yy) || !std::isfinite(xy))
    throw std::invalid_argument("Plate compression resultants must be finite");
  tri6::Vector ab{}, ac{};
  for (int d = 0; d < 3; ++d) {
    ab[d] = corners[1][d] - corners[0][d];
    ac[d] = corners[2][d] - corners[0][d];
  }
  const auto normal = tri6::cross(ab, ac);
  const double jacobian = std::hypot(normal[0], normal[1], normal[2]);
  mfem::DenseMatrix G(6);
  G = 0.;
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, 2);
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto &point = rule.IntPoint(q);
    const auto B = shell.strain_operator(point.x, point.y);
    for (int i = 0; i < 6; ++i) {
      const double dx = B(6, 5 * i + 2), dy = B(7, 5 * i + 2);
      for (int j = 0; j < 6; ++j) {
        const double ex = B(6, 5 * j + 2), ey = B(7, 5 * j + 2);
        G(i, j) += point.weight * jacobian * (xx * dx * ex + yy * dy * ey + xy * (dx * ey + dy * ex));
      }
    }
  }
  if (G.CheckFinite() != 0)
    throw std::invalid_argument("Plate geometric stiffness is out of range");
  return G;
}

struct Mode {
  double load_factor;
  mfem::Vector shape;
};

// K must be positive definite after homogeneous constraints. Solve
// G phi = mu K phi so the geometric matrix can be singular or indefinite.
// Positive 1/mu are the load factors of (K - lambda G) phi = 0.
inline std::vector<Mode> first_modes(const mfem::DenseMatrix &K, const mfem::DenseMatrix &G, int count) {
  const int n = K.Height();
  if (n <= 0 || n > std::numeric_limits<int>::max() / 3 || count <= 0 ||
      K.Width() != n || G.Height() != n || G.Width() != n || K.CheckFinite() != 0 || G.CheckFinite() != 0)
    throw std::invalid_argument("Buckling requires matching finite square matrices and a positive mode count");
  const double epsilon = std::numeric_limits<double>::epsilon();
  for (const auto *matrix : {&K, &G}) {
    const double roundoff = 64 * epsilon * matrix->MaxMaxNorm();
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < i; ++j)
        if (std::abs((*matrix)(i, j) - (*matrix)(j, i)) > roundoff)
          throw std::invalid_argument("Buckling requires symmetric stiffness matrices");
  }
  mfem::DenseMatrix elastic(K), geometric(G);
  const int type = 1, workspace_size = 3 * n;
  const char vectors = 'V', upper = 'U';
  int status = 0;
  std::vector<double> mu(n), workspace(workspace_size);
  dsygv_(&type, &vectors, &upper, &n, geometric.Data(), &n, elastic.Data(), &n,
         mu.data(), workspace.data(), &workspace_size, &status);
  if (status > n)
    throw std::invalid_argument("Constrained elastic stiffness must be positive definite for buckling");
  if (status != 0)
    throw std::runtime_error("Buckling eigensolve failed");
  if (!std::all_of(mu.begin(), mu.end(), [](double value) { return std::isfinite(value); }))
    throw std::runtime_error("Buckling spectrum is out of range");
  const double zero = n * epsilon * std::max(std::abs(mu.front()), std::abs(mu.back()));
  std::vector<Mode> modes;
  for (int i = n - 1; i >= 0 && i >= n - count && mu[i] > zero; --i) {
    const double factor = 1 / mu[i];
    if (!std::isfinite(factor))
      throw std::runtime_error("Buckling load factor is out of range");
    mfem::Vector shape(n);
    std::copy_n(geometric.GetColumn(i), n, shape.HostWrite());
    modes.push_back({factor, std::move(shape)});
  }
  return modes;
}

} // namespace linear_buckling
