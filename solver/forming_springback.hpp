// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace forming {

struct Layer {
  double plastic_strain, slope_per_mm; // Axial strain at the layer midpoint and its slope.
};

struct SectionState {
  std::vector<double> edges_mm;
  std::vector<Layer> layers;
};

struct PlasticMoments {
  double integral_mm, first_moment_mm2; // First moment about the section midpoint.
};

struct Kinematics {
  double axial_strain, curvature_per_mm; // Axial strain at the section midpoint.
};

namespace detail {

inline double thickness(const std::vector<double> &edges) {
  if (edges.size() < 2 || !std::isfinite(edges.front()))
    throw std::invalid_argument("Forming section requires finite thickness edges");
  for (std::size_t i = 1; i < edges.size(); ++i) {
    const double length = edges[i] - edges[i - 1];
    if (!std::isfinite(length) || length <= 0.)
      throw std::invalid_argument("Forming section edges must be finite and strictly increasing");
  }
  const double length = edges.back() - edges.front();
  if (!std::isfinite(length))
    throw std::invalid_argument("Forming section thickness is out of range");
  return length;
}

inline double validate(const SectionState &state) {
  const double length = thickness(state.edges_mm);
  if (state.layers.size() != state.edges_mm.size() - 1)
    throw std::invalid_argument("Forming section requires one state per layer");
  for (const auto &[value, slope] : state.layers)
    if (!std::isfinite(value) || !std::isfinite(slope))
      throw std::invalid_argument("Forming plastic strain and slope must be finite");
  return length;
}

// Integrate the linear donor field over one overlap about the given origin.
inline void add_moments(PlasticMoments &total, const Layer &layer, double donor_midpoint,
                        double lower, double upper, double origin) {
  const double length = upper - lower, center = lower + 0.5 * length;
  const double value = std::fma(layer.slope_per_mm, center - donor_midpoint, layer.plastic_strain);
  total.integral_mm += length * value;
  total.first_moment_mm2 +=
      length * ((center - origin) * value + (layer.slope_per_mm * length) * (length / 12.));
}

struct BendingLaw {
  double curvature, center, limit;
};

inline BendingLaw bending_law(const std::vector<double> &edges_mm, double curvature_per_mm,
                              double young_MPa, double yield_MPa) {
  const double length = detail::thickness(edges_mm);
  if (!std::isfinite(curvature_per_mm) || !std::isfinite(young_MPa) || young_MPa <= 0. ||
      !std::isfinite(yield_MPa) || yield_MPa <= 0.)
    throw std::invalid_argument(
        "Forming requires finite curvature and positive elastic and yield data");
  const double limit = yield_MPa / young_MPa;
  if (!std::isfinite(limit) || limit <= 0. || !std::isfinite(curvature_per_mm * (0.5 * length)))
    throw std::invalid_argument("Forming strain is out of range");
  return {curvature_per_mm, edges_mm.front() + 0.5 * length, limit};
}

#ifdef __CUDACC__
__host__ __device__
#endif
    inline double edge_plastic_strain(BendingLaw law, double edge) {
  const double strain = law.curvature * (edge - law.center);
  const double elastic =
      strain < -law.limit ? -law.limit : (strain > law.limit ? law.limit : strain);
  return strain - elastic;
}

#ifdef __CUDACC__
__host__ __device__
#endif
    inline Layer form_layer(BendingLaw law, double left, double right) {
  const double a = edge_plastic_strain(law, left), b = edge_plastic_strain(law, right);
  return {0.5 * a + 0.5 * b, (b - a) / (right - left)};
}

} // namespace detail

// Monotonic elastic-perfectly plastic bending of a virgin rectangular strip.
// Interpolating the frozen axial plastic strain resolves the yield front.
inline SectionState form_to_curvature(const std::vector<double> &edges_mm, double curvature_per_mm,
                                      double young_MPa, double yield_MPa) {
  const auto law = detail::bending_law(edges_mm, curvature_per_mm, young_MPa, yield_MPa);
  SectionState result{edges_mm, {}};
  result.layers.reserve(edges_mm.size() - 1);
  for (std::size_t i = 1; i < edges_mm.size(); ++i)
    result.layers.push_back(detail::form_layer(law, edges_mm[i - 1], edges_mm[i]));
  detail::validate(result);
  return result;
}

// Overlap projection to linear receiver layers. Matching bounds keep all
// donor volume. Each receiver preserves its zeroth and first moments.
inline SectionState remap(const SectionState &source, const std::vector<double> &target_edges_mm) {
  detail::validate(source);
  detail::thickness(target_edges_mm);
  const auto &edges = source.edges_mm;
  if (edges.front() != target_edges_mm.front() || edges.back() != target_edges_mm.back())
    throw std::invalid_argument("Conservative forming remap requires identical section bounds");

  SectionState result{target_edges_mm, {}};
  std::size_t donor = 0;
  for (std::size_t receiver = 1; receiver < target_edges_mm.size(); ++receiver) {
    const double first = target_edges_mm[receiver - 1], last = target_edges_mm[receiver];
    const double length = last - first, midpoint = first + 0.5 * length;
    PlasticMoments moments{};
    for (double left = first; left < last;) {
      const double right = std::min(last, edges[donor + 1]);
      const double donor_midpoint = edges[donor] + 0.5 * (edges[donor + 1] - edges[donor]);
      detail::add_moments(moments, source.layers[donor], donor_midpoint, left, right, midpoint);
      left = right;
      if (right == edges[donor + 1])
        ++donor;
    }
    result.layers.push_back({moments.integral_mm / length,
                             (12. * (moments.first_moment_mm2 / length) / length) / length});
  }
  detail::validate(result);
  return result;
}

inline PlasticMoments plastic_moments(const SectionState &state) {
  const double length = detail::validate(state);
  const auto &edges = state.edges_mm;
  const double origin = edges.front() + 0.5 * length;
  PlasticMoments result{};
  for (std::size_t i = 0; i < state.layers.size(); ++i) {
    const double center = edges[i] + 0.5 * (edges[i + 1] - edges[i]);
    detail::add_moments(result, state.layers[i], center, edges[i], edges[i + 1], origin);
  }
  if (!std::isfinite(result.integral_mm) || !std::isfinite(result.first_moment_mm2))
    throw std::runtime_error("Forming moments are out of range");
  return result;
}

// Tool release for a homogeneous rectangular section. Hold plastic strain
// fixed and solve for zero axial force and bending moment during elastic unloading.
inline Kinematics release_tools(const SectionState &state) {
  const auto moments = plastic_moments(state);
  const double length = state.edges_mm.back() - state.edges_mm.front();
  const double strain = moments.integral_mm / length;
  const double curvature = (12. * (moments.first_moment_mm2 / length) / length) / length;
  if (!std::isfinite(strain) || !std::isfinite(curvature))
    throw std::runtime_error("Released section kinematics are out of range");
  return {strain, curvature};
}

} // namespace forming
