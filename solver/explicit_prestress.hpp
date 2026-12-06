// SPDX-License-Identifier: MIT
#pragma once

#include "checkpoint.hpp"
#include "explicit_contact_dynamics.hpp"

namespace transient {

// Transfer an elastic displacement from a converged static load case. The
// operator and held forces must include the full equilibrium at release.
// The explicit initializer then reconstructs half-step velocity under the
// released forces, while retaining the elastic strain in the saved displacement.
inline ExplicitContactState release_prestress(const std::filesystem::path &path,
    const checkpoint::Fingerprint &model, const std::vector<load_steps::Increment> &schedule,
    const mfem::SparseMatrix &stiffness, const mfem::Vector &held_force, const mfem::Vector &release_velocity,
    const ExplicitContactDynamics &dynamics, double tolerance_N) {
  const int size = held_force.Size();
  if (size <= 0 || stiffness.Height() != size || stiffness.Width() != size || held_force.CheckFinite() != 0 ||
      !std::isfinite(tolerance_N) || !(tolerance_N > 0.))
    throw std::invalid_argument("Prestress transfer requires matching stiffness, static load and equilibrium tolerance");
  const auto saved = checkpoint::validate(path, model, schedule);
  const auto values = checkpoint::validate_state(saved, size, schedule, false);
  mfem::Vector displacement(size), residual(size);
  std::copy(values.begin(), values.end(), displacement.HostWrite());
  stiffness.Mult(displacement, residual);
  const auto *internal = residual.HostRead(), *load = held_force.HostRead();
  for (int i = 0; i < size; ++i) {
    const double error = internal[i] - load[i];
    if (!std::isfinite(error) || std::abs(error) > tolerance_N)
      throw std::runtime_error("Saved prestress is not in static equilibrium");
  }
  return dynamics.initialize(displacement, release_velocity);
}

} // namespace transient
