// SPDX-License-Identifier: MIT
#pragma once

#include "initial_modes.hpp"

namespace modal {

enum class SpectrumCombination { srss, cqc };

struct SpectrumPoint {
  double period_s, pseudo_acceleration_mm_per_s2;
};

struct ModalParticipation {
  double factor, effective_mass_tonne;
};

struct SpectrumResponse {
  std::vector<ModalParticipation> participation;
  double directional_mass_tonne;
  mfem::Vector displacement_envelope_mm;
};

namespace detail {
inline double interpolate_acceleration(const std::vector<SpectrumPoint> &curve, double period) {
  if (period < curve.front().period_s || period > curve.back().period_s || !std::isfinite(period))
    throw std::invalid_argument("Mode period is outside the supplied spectrum");
  const auto hi = std::lower_bound(curve.begin(), curve.end(), period,
                                   [](const auto &point, double value) { return point.period_s < value; });
  if (hi->period_s == period)
    return hi->pseudo_acceleration_mm_per_s2;
  const auto lo = hi - 1;
  const double fraction = (period - lo->period_s) / (hi->period_s - lo->period_s);
  return (1 - fraction) * lo->pseudo_acceleration_mm_per_s2 + fraction * hi->pseudo_acceleration_mm_per_s2;
}

inline double cqc_correlation(double a, double b, double damping) {
  if (a == b)
    return 1.;
  const double ratio = std::min(a, b) / std::max(a, b), root = std::sqrt(ratio);
  const double term = 2 * damping * root;
  const double fraction = term / std::hypot(1 - ratio, term);
  return fraction * fraction * (2 * root / (1 + ratio));
}
} // namespace detail

// Single uniform base-excitation direction on the free DOFs. Modes must be
// M-orthonormal and flexible. The mass action can run on the active backend;
// participation, linear period interpolation and combination run on the host.
// CQC assumes equal positive modal damping matching the supplied spectrum.
inline SpectrumResponse response_spectrum(const mfem::Operator &mass, const mfem::Vector &influence,
                                          const std::vector<Mode> &modes, const std::vector<SpectrumPoint> &curve,
                                          SpectrumCombination combination, double damping = 0) {
  const int n = influence.Size();
  const bool cqc = combination == SpectrumCombination::cqc;
  if (n <= 0 || mass.Height() != n || mass.Width() != n || modes.empty() || curve.size() < 2 ||
      influence.CheckFinite() != 0 || (cqc && !(damping > 0 && damping < 1)))
    throw std::invalid_argument("Invalid spectrum operators, modes, curve or CQC damping");
  double previous = -1;
  for (const auto &[period, acceleration] : curve) {
    if (!std::isfinite(period) || period < 0 || period <= previous ||
        !std::isfinite(acceleration) || acceleration < 0)
      throw std::invalid_argument("Spectrum needs increasing nonnegative periods and finite nonnegative acceleration");
    previous = period;
  }

  mfem::Vector weighted(n);
  mass.Mult(influence, weighted);
  const auto *direction = influence.HostRead(), *weighted_direction = weighted.HostRead();
  double total = 0;
  for (int i = 0; i < n; ++i)
    total += direction[i] * weighted_direction[i];
  if (!std::isfinite(total) || total <= 0.)
    throw std::invalid_argument("Directional mass must be positive and finite");
  SpectrumResponse result{{}, total, mfem::Vector(n)};
  result.participation.reserve(modes.size());
  std::vector<double> displacement;
  std::vector<const mfem::real_t *> shapes;
  const double two_pi = 2 * std::acos(-1.);
  for (const auto &[omega, shape] : modes) {
    if (!std::isfinite(omega) || omega <= 0 || shape.Size() != n || shape.CheckFinite() != 0)
      throw std::invalid_argument("Spectrum requires finite flexible modes of matching size");
    const double acceleration = detail::interpolate_acceleration(curve, two_pi / omega);
    const auto *values = shape.HostRead();
    double gamma = 0;
    for (int i = 0; i < n; ++i)
      gamma += values[i] * weighted_direction[i];
    const double effective_mass = gamma * gamma;
    const double amplitude = gamma * ((acceleration / omega) / omega);
    if (!std::isfinite(effective_mass) || !std::isfinite(amplitude))
      throw std::runtime_error("Spectrum modal contribution is out of range");
    result.participation.push_back({gamma, effective_mass});
    displacement.push_back(amplitude);
    shapes.push_back(values);
  }

  std::vector<std::vector<double>> correlation;
  if (cqc) {
    correlation.resize(modes.size());
    for (std::size_t i = 0; i < modes.size(); ++i)
      for (std::size_t j = 0; j < i; ++j)
        correlation[i].push_back(detail::cqc_correlation(modes[i].angular_frequency_rad_per_s,
                                                         modes[j].angular_frequency_rad_per_s, damping));
  }
  for (int dof = 0; dof < n; ++dof) {
    long double diagonal = 0, cross = 0;
    for (std::size_t i = 0; i < modes.size(); ++i) {
      const long double a = static_cast<long double>(shapes[i][dof]) * displacement[i];
      diagonal += a * a;
      if (cqc)
        for (std::size_t j = 0; j < i; ++j)
          cross += 2 * correlation[i][j] * a * shapes[j][dof] * displacement[j];
    }
    const long double variance = diagonal + cross;
    const long double roundoff = 64 * std::numeric_limits<double>::epsilon() * diagonal * modes.size();
    const double envelope = std::sqrt(std::max(0.L, variance));
    if (!std::isfinite(envelope) || !std::isfinite(variance) || variance < -roundoff)
      throw std::runtime_error("Invalid combined spectrum displacement");
    result.displacement_envelope_mm[dof] = envelope;
  }
  return result;
}

} // namespace modal
