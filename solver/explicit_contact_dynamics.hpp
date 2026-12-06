// SPDX-License-Identifier: MIT
#pragma once

#include "central_difference.hpp"
#include "contact_augmented_normal.hpp"

namespace transient {

struct ExplicitContactState {
  mfem::Vector displacement, half_velocity;
};

struct ImpactEnergy {
  double kinetic_N_mm, internal_N_mm, contact_N_mm, max_penetration_mm;
  contact_search::Position momentum_N_s;
};

// CPU small-displacement, frictionless reference with fixed contact rows,
// a constant linear elastic stiffness and no damping or external work.
// Each mesh node has three translations and one physical lumped mass.
class ExplicitContactDynamics {
public:
  ExplicitContactDynamics(const mfem::SparseMatrix &stiffness, const mfem::Vector &nodal_mass,
                          const std::vector<contact_search::InterfaceLink> &links,
                          double penalty_N_per_mm, double dt)
      : stiffness_(stiffness), mass_(vector_mass(nodal_mass)), step_(mass_, dt),
        contact_(links, penalty_N_per_mm), multipliers_(links.size(), 0.), penalty_(penalty_N_per_mm), dt_(dt) {
    if (!stiffness_.Finalized() || stiffness_.Height() != mass_.Size() || stiffness_.Width() != mass_.Size())
      throw std::invalid_argument("Explicit contact requires finalized stiffness matching the nodal masses");
  }

  ExplicitContactState initialize(const mfem::Vector &displacement, const mfem::Vector &velocity) const {
    const auto frame = evaluate(displacement);
    if (velocity.Size() != mass_.Size() || velocity.CheckFinite() != 0)
      throw std::invalid_argument("Invalid initial explicit contact velocity");
    return {displacement, step_.previous_half_velocity(frame.force, velocity)};
  }

  void advance(ExplicitContactState &state) const {
    const auto frame = evaluate(state.displacement);
    step_.advance(frame.force, state.displacement, state.half_velocity);
  }

  ImpactEnergy energy(const ExplicitContactState &state) const {
    const auto frame = evaluate(state.displacement);
    if (state.half_velocity.Size() != mass_.Size())
      throw std::invalid_argument("Invalid explicit contact half-step velocity");
    const auto *half = state.half_velocity.HostRead(), *force = frame.force.HostRead(), *mass = mass_.HostRead();
    ImpactEnergy result{0., frame.internal_N_mm, frame.contact_N_mm, frame.penetration_mm, {}};
    for (int i = 0; i < mass_.Size(); ++i) {
      // Synchronize kinetic energy and momentum to the displacement time.
      const double velocity = half[i] + .5 * dt_ * force[i] / mass[i];
      result.kinetic_N_mm += .5 * mass[i] * velocity * velocity;
      result.momentum_N_s[i % 3] += mass[i] * velocity;
    }
    if (!std::isfinite(result.kinetic_N_mm))
      throw std::runtime_error("Explicit contact kinetic energy is out of range");
    return result;
  }

private:
  struct Frame {
    mfem::Vector force;
    double internal_N_mm, contact_N_mm, penetration_mm;
  };

  static mfem::Vector vector_mass(const mfem::Vector &nodal_mass) {
    if (nodal_mass.Size() > std::numeric_limits<int>::max() / 3)
      throw std::invalid_argument("Too many explicit contact nodes");
    mfem::Vector result(3 * nodal_mass.Size());
    const auto *mass = nodal_mass.HostRead();
    auto *out = result.HostWrite();
    for (int i = 0; i < nodal_mass.Size(); ++i)
      for (int d = 0; d < 3; ++d)
        out[3 * i + d] = mass[i];
    return result;
  }

  Frame evaluate(const mfem::Vector &displacement) const {
    if (displacement.Size() != mass_.Size() || displacement.CheckFinite() != 0)
      throw std::invalid_argument("Invalid explicit contact displacement");
    std::vector<contact_search::Position> positions(mass_.Size() / 3);
    const auto *u = displacement.HostRead();
    for (std::size_t n = 0; n < positions.size(); ++n)
      std::copy_n(u + 3 * n, 3, positions[n].begin());
    const auto contact = contact_.evaluate(positions, multipliers_);
    Frame frame{mfem::Vector(mass_.Size()), 0., 0., contact.max_penetration_mm};
    stiffness_.Mult(displacement, frame.force);
    u = displacement.HostRead();
    const auto *internal = frame.force.HostRead();
    for (int i = 0; i < mass_.Size(); ++i)
      frame.internal_N_mm += .5 * u[i] * internal[i];
    auto *net = frame.force.HostReadWrite();
    for (std::size_t n = 0; n < positions.size(); ++n)
      for (int d = 0; d < 3; ++d)
        net[3 * n + d] = -net[3 * n + d] - contact.residual_N[n][d];
    for (double pressure : contact.projected_force_N)
      frame.contact_N_mm += .5 * pressure * (pressure / penalty_);
    if (!std::isfinite(frame.internal_N_mm) || !std::isfinite(frame.contact_N_mm) || frame.force.CheckFinite() != 0)
      throw std::runtime_error("Explicit contact force or stored energy is out of range");
    return frame;
  }

  const mfem::SparseMatrix &stiffness_;
  mfem::Vector mass_;
  LumpedCentralDifference step_;
  contact_search::AugmentedNormalContact contact_;
  std::vector<double> multipliers_;
  double penalty_, dt_;
};

} // namespace transient
