// SPDX-License-Identifier: MIT
#pragma once

#include "tri6_surface.hpp"

#include <algorithm>

namespace thermal {

inline constexpr double stefan_boltzmann_W_per_mm2_K4 = 5.670374419e-14;

struct FaceBoundary {
  double inward_flux_W_per_mm2 = 0.;
  double convection_W_per_mm2_K = 0.;
  double ambient_K = 0.;
  double emissivity = 0.;
  double surroundings_K = 0.;
};

struct FaceTerms {
  mfem::Vector residual_W;
  mfem::DenseMatrix tangent_W_per_K;
};

namespace detail {
inline bool valid_boundary(const FaceBoundary &data) {
  const auto [flux, h, ambient, emissivity, surroundings] = data;
  const auto nonnegative = [](double x) { return std::isfinite(x) && x >= 0.; };
  return std::isfinite(flux) && nonnegative(h) && nonnegative(ambient) &&
         nonnegative(emissivity) && emissivity <= 1. && nonnegative(surroundings);
}

struct BoundaryFlux {
  double outward, derivative;
};

MFEM_HOST_DEVICE inline BoundaryFlux boundary_flux(double temperature, const FaceBoundary &data) {
  BoundaryFlux flux{data.convection_W_per_mm2_K * (temperature - data.ambient_K) - data.inward_flux_W_per_mm2,
                    data.convection_W_per_mm2_K};
  if (data.emissivity > 0.) {
    const double scale = data.emissivity * stefan_boltzmann_W_per_mm2_K4, surroundings = data.surroundings_K;
    flux.outward += scale * (temperature - surroundings) * (temperature + surroundings) *
                    (temperature * temperature + surroundings * surroundings);
    flux.derivative += 4 * scale * temperature * temperature * temperature;
  }
  return flux;
}
} // namespace detail

// Scalar flux is positive into the body. The residual is the outward heat
// flow moved to the left-hand side. Convection and gray-body radiation
// exchange heat with fixed ambient and surroundings temperatures in K.
// The tangent differentiates temperature at fixed supplied face geometry.
inline FaceTerms boundary_terms(const tri6::Nodes &nodes, const std::array<double, 6> &temperature_K,
                                 const FaceBoundary &boundary) {
  if (!detail::valid_boundary(boundary) ||
      !std::all_of(temperature_K.begin(), temperature_K.end(), [](double x) { return std::isfinite(x); }))
    throw std::invalid_argument("Invalid Tri6 thermal boundary data");
  FaceTerms result{mfem::Vector(6), mfem::DenseMatrix(6)};
  result.residual_W = 0.;
  result.tangent_W_per_K = 0.;
  const auto &rule = tri6::surface_rule();
  for (int q = 0; q < rule.GetNPoints(); ++q) {
    const auto &p = rule.IntPoint(q);
    const auto surface = tri6::evaluate_surface(nodes, p.x, p.y);
    double temperature = 0.;
    for (int i = 0; i < 6; ++i)
      temperature += surface.shape[i] * temperature_K[i];
    if (boundary.emissivity > 0. && !(temperature >= 0.))
      throw std::invalid_argument("Radiation needs nonnegative absolute temperature at each quadrature point");
    const auto [outward, derivative] = detail::boundary_flux(temperature, boundary);
    const double weight = p.weight * surface.area_scale;
    const double weighted_flux = weight * outward, weighted_tangent = weight * derivative;
    for (int i = 0; i < 6; ++i) {
      result.residual_W[i] += weighted_flux * surface.shape[i];
      for (int j = 0; j < 6; ++j)
        result.tangent_W_per_K(i, j) += weighted_tangent * (surface.shape[i] * surface.shape[j]);
    }
  }
  if (result.residual_W.CheckFinite() != 0 || result.tangent_W_per_K.CheckFinite() != 0)
    throw std::runtime_error("Tri6 thermal boundary term is out of range");
  return result;
}

} // namespace thermal
