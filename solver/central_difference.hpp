// SPDX-License-Identifier: MIT
#pragma once

#include <mfem.hpp>
#include <general/forall.hpp>

#include <cmath>
#include <stdexcept>

namespace transient {

// Fixed-step central differences on free translational or generalized DOFs.
// Supply a positive diagonal mass and a stable dt. Forces are already
// assembled at the integer time. Store velocity at the preceding half step.
class LumpedCentralDifference {
public:
  LumpedCentralDifference(const mfem::Vector &mass, double dt) : dt_(dt), kick_(mass.Size()) {
    if (!(dt_ > 0.) || !std::isfinite(dt_) || mass.Size() == 0)
      throw std::invalid_argument("Central difference requires a finite positive step and nonempty mass");
    const auto *diagonal = mass.HostRead();
    auto *scale = kick_.HostWrite();
    for (int i = 0; i < mass.Size(); ++i) {
      if (!(diagonal[i] > 0.) || !std::isfinite(diagonal[i]))
        throw std::invalid_argument("Central difference requires positive finite lumped mass");
      scale[i] = dt_ / diagonal[i];
      if (!(scale[i] > 0.) || !std::isfinite(scale[i]))
        throw std::invalid_argument("Central difference inverse-mass update is out of range");
    }
  }

  mfem::Vector previous_half_velocity(const mfem::Vector &force_at_zero, const mfem::Vector &velocity_at_zero) const {
    check_size(force_at_zero, velocity_at_zero);
    mfem::Vector half(kick_.Size());
    const auto *scale = kick_.Read(), *force = force_at_zero.Read(), *velocity = velocity_at_zero.Read();
    auto *output = half.Write();
    mfem::forall(kick_.Size(), [=] MFEM_HOST_DEVICE(int i) {
      output[i] = velocity[i] - .5 * scale[i] * force[i];
    });
    return half;
  }

  void advance(const mfem::Vector &force, mfem::Vector &displacement, mfem::Vector &half_velocity) const {
    check_size(force, displacement);
    check_size(force, half_velocity);
    const auto *f = force.Read(), *scale = kick_.Read();
    const auto *old_u = displacement.Read(), *old_v = half_velocity.Read();
    if (f == old_u || f == old_v || old_u == old_v)
      throw std::invalid_argument("Central difference requires distinct force, displacement and velocity buffers");
    auto *u = displacement.ReadWrite(), *v = half_velocity.ReadWrite();
    const double dt = dt_;
    mfem::forall(kick_.Size(), [=] MFEM_HOST_DEVICE(int i) {
      const mfem::real_t next_v = v[i] + scale[i] * f[i];
      v[i] = next_v;
      u[i] += dt * next_v;
    });
  }

private:
  void check_size(const mfem::Vector &a, const mfem::Vector &b) const {
    if (a.Size() != kick_.Size() || b.Size() != kick_.Size())
      throw std::invalid_argument("Central difference force and state must match the lumped mass");
  }

  double dt_;
  mfem::Vector kick_;
};

} // namespace transient
