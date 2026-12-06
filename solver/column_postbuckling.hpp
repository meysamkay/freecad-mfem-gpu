// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <cmath>
#include <mfem.hpp>
#include <stdexcept>

namespace column_postbuckling {

// Normalize a constrained mode to a signed displacement at a non-nodal
// transverse DOF. All other displacements and slopes retain the modal ratios.
inline mfem::Vector modal_imperfection(const mfem::Vector &mode, int transverse_dof, double amplitude_mm) {
  if (transverse_dof < 0 || transverse_dof >= mode.Size() || !std::isfinite(amplitude_mm) ||
      mode.CheckFinite() != 0)
    throw std::invalid_argument("Invalid buckling mode, reference DOF or imperfection amplitude");
  const double pivot = mode.HostRead()[transverse_dof];
  if (pivot == 0)
    throw std::invalid_argument("Imperfection reference DOF has zero modal displacement");
  mfem::Vector result(mode);
  result *= amplitude_mm / pivot;
  if (result.CheckFinite() != 0)
    throw std::invalid_argument("Modal imperfection is out of range");
  return result;
}

// Plane extensible Euler–Bernoulli column with von Karman axial strain.
// K and G are the constrained bending stiffness and the geometric stiffness
// per unit axial compression, respectively. The imperfect shape is stress-free.
// State is additional transverse displacement/slopes followed by the multiplier
// for a prescribed end shortening. The axial field is eliminated in equilibrium.
class ExtensibleColumn {
public:
  ExtensibleColumn(const mfem::DenseMatrix &K, const mfem::DenseMatrix &G, const mfem::Vector &imperfection,
                   double axial_stiffness_N_per_mm, double reference_shortening_mm)
      : K_(K), G_(G), imperfection_slope_(imperfection.Size()),
        axial_(axial_stiffness_N_per_mm), shortening_(reference_shortening_mm) {
    const int n = imperfection.Size();
    if (n == 0 || K.Height() != n || K.Width() != n || G.Height() != n || G.Width() != n ||
        K.CheckFinite() != 0 || G.CheckFinite() != 0 || imperfection.CheckFinite() != 0 ||
        !positive(axial_) || !positive(shortening_))
      throw std::invalid_argument("Column requires matching finite operators and positive axial stiffness and shortening");
    G_.Mult(imperfection.HostRead(), imperfection_slope_.HostWrite());
  }

  double compression_N(const mfem::Vector &state) const { return axial_state(state).compression; }

  void operator()(const mfem::Vector &state, mfem::Vector &residual, mfem::DenseMatrix &jacobian) const {
    const auto [q, slope, compression] = axial_state(state);
    const int n = q.Size();
    if (residual.Size() != n || jacobian.Height() != n || jacobian.Width() != n + 1)
      throw std::invalid_argument("Column callback requires matching residual and Jacobian storage");
    K_.Mult(q, residual);
    residual.Add(-compression, slope);
    // dP/dq = -axial * G(w0+q), dP/dlambda = axial * shortening.
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j)
        jacobian(i, j) = K_(i, j) - compression * G_(i, j) + axial_ * slope[i] * slope[j];
      jacobian(i, n) = -axial_ * shortening_ * slope[i];
    }
  }

private:
  struct AxialState {
    mfem::Vector q, slope;
    double compression;
  };

  AxialState axial_state(const mfem::Vector &state) const {
    const int n = K_.Height();
    if (state.Size() != n + 1 || state.CheckFinite() != 0)
      throw std::invalid_argument("Invalid extensible column state");
    AxialState result{mfem::Vector(n), mfem::Vector(n), 0};
    const auto *values = state.HostRead();
    std::copy_n(values, n, result.q.HostWrite());
    G_.Mult(result.q, result.slope);
    // Change in the integral of 1/2 (w')² relative to the stress-free shape.
    const double bow_shortening = .5 * (result.q * result.slope) + result.q * imperfection_slope_;
    result.compression = axial_ * (shortening_ * values[n] - bow_shortening);
    result.slope += imperfection_slope_;
    if (!std::isfinite(result.compression))
      throw std::invalid_argument("Column compression is out of range");
    return result;
  }

  static bool positive(double x) { return std::isfinite(x) && x > 0; }

  mfem::DenseMatrix K_, G_;
  mfem::Vector imperfection_slope_;
  double axial_, shortening_;
};

} // namespace column_postbuckling
