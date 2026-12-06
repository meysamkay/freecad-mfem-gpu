// SPDX-License-Identifier: MIT
#include "contact_augmented_normal.hpp"
#include "nonlinear_newmark.hpp"
#include "small_strain_j2.hpp"

#include <iomanip>
#include <iostream>

namespace {
constexpr double m = .05, incoming = 30, L = 10, area = 5, volume = area * L;
constexpr double young = 2600, poisson = .3, shear = 1000, yield = 20, hardening = 100, penalty = 200;
constexpr double initial_energy = .5 * m * incoming * incoming;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

small_strain_j2::State unpack(const double *values) {
  small_strain_j2::State state;
  std::copy_n(values, 6, state.plastic_strain.begin());
  state.equivalent_plastic_strain = values[6];
  return state;
}

class Rebound {
public:
  Rebound() : contact_({{{0, 1, 1, 1}, {1, -1, 0, 0},
                        contact_search::make_friction_frame({0, 1, 0}, {0, 0, -1}), 0}}, penalty) {}

  void operator()(const mfem::Vector &u, material_state::View<const mfem::real_t> history,
                  material_state::State::Trial &trial, mfem::Vector &force, mfem::DenseMatrix &K) const {
    const auto committed = unpack(history.point(0, 0));
    const small_strain_j2::SymmetricTensor strain{0, 0, 0, (u[0] - u[1]) / (2 * L), 0, 0};
    const auto response = material_.evaluate(strain, committed);
    const auto tangent = material_.tangent_action(strain, committed, {0, 0, 0, 1 / (2 * L), 0, 0});
    auto *values = trial.edit(false).point(0, 0);
    std::copy(response.state.plastic_strain.begin(), response.state.plastic_strain.end(), values);
    values[6] = response.state.equivalent_plastic_strain;
    const auto wall = contact_.evaluate({{u[1], 0, 0}, {0, 0, 0}}, {0.});
    const auto wall_tangent = contact_.tangent(wall, {{1, 0, 0}, {0, 0, 0}});
    force[0] = area * response.stress_MPa[3];
    force[1] = wall.residual_N[0][0] - force[0];
    K(0, 0) = area * tangent[3];
    K(0, 1) = K(1, 0) = -K(0, 0);
    K(1, 1) = K(0, 0) + wall_tangent[0][0];
  }

private:
  const small_strain_j2::Material material_{young, poisson, yield, hardening};
  const contact_search::AugmentedNormalContact contact_;
};

double peak_plastic_reference() {
  // At the turning point kinetic energy vanishes. Equilibrium in series
  // links wall compression to the shear stress at the current yield radius.
  const auto total = [](double alpha) {
    const double tau = (yield + hardening * alpha) / std::sqrt(3.);
    return .5 * volume * tau * tau / shear + .5 * area * area * tau * tau / penalty +
           volume * (.5 * hardening * alpha * alpha + yield * alpha);
  };
  double lo = 0, hi = initial_energy / (volume * yield);
  require(total(lo) < initial_energy && total(hi) > initial_energy, "Invalid impact energy for plastic rebound");
  for (int i = 0; i < 60; ++i) {
    const double mid = .5 * (lo + hi);
    if (total(mid) < initial_energy)
      lo = mid;
    else
      hi = mid;
  }
  return .5 * (lo + hi);
}

bool same(const transient::State &a, const transient::State &b) {
  for (int i = 0; i < 2; ++i)
    if (a.displacement[i] != b.displacement[i] || a.velocity[i] != b.velocity[i] ||
        a.acceleration[i] != b.acceleration[i])
      return false;
  return true;
}

struct Check { double budget = 0, speed = 0, plastic = 0; };

Check rebound(double dt, double expected_alpha, double expected_speed) {
  const Rebound model;
  material_state::State material({1}, small_strain_j2::state_components);
  transient::State motion{mfem::Vector({-.1, -.1}), mfem::Vector({incoming, incoming}), mfem::Vector({0., 0.})};
  mfem::DenseMatrix mass(2);
  mass = 0.;
  mass(0, 0) = m;
  const mfem::Vector load({0., 0.});
  double time = 0, max_penetration = 0, max_budget = 0, alpha = 0, kinetic = 0, plastic_loss = 0, stored = 0;
  bool rejected = false, open = false;
  for (int i = 0; i < 2000 && !open; ++i) {
    if (!rejected && motion.displacement[1] > .26 && alpha == 0.) {
      // Intentionally try a larger step. Its Newton predictor writes a
      // plastic trial before the zero-update budget rejects the step.
      const auto saved = material.serialize();
      const auto before = motion;
      bool wrote_plastic_trial = false;
      const auto probe = [&](const auto &u, auto committed, auto &trial, auto &force, auto &K) {
        model(u, committed, trial, force, K);
        wrote_plastic_trial = trial.edit(false).point(0, 0)[6] > committed.point(0, 0)[6];
      };
      try {
        transient::advance_nonlinear_newmark(mass, 12 * dt, load, motion, material, probe, 0);
        throw std::logic_error("Expected transient Newton rejection");
      } catch (const nonlinear::NewtonFailure &failure) {
        require(failure.kind == nonlinear::NewtonFailureKind::iteration_limit && wrote_plastic_trial,
                "Rejected transient step did not exercise a plastic trial");
      }
      require(same(before, motion) && saved == material.serialize(), "Rejected transient step changed accepted state");
      material_state::State clean({1}, small_strain_j2::state_components);
      clean.restore(saved);
      auto reference = before;
      transient::advance_nonlinear_newmark(mass, dt, load, reference, clean, model, 16, 1e-8);
      transient::advance_nonlinear_newmark(mass, dt, load, motion, material, model, 16, 1e-8);
      require(same(reference, motion) && clean.serialize() == material.serialize(),
              "Transient retry differed from a clean attempt");
      rejected = true;
    } else {
      try {
        transient::advance_nonlinear_newmark(mass, dt, load, motion, material, model, 16, 1e-8);
      } catch (...) {
        std::cerr << "Rebound failed at time " << time << " s, contact tip " << motion.displacement[1] << " mm\n";
        throw;
      }
    }
    time += dt;
    const auto state = unpack(material.accepted(false).point(0, 0));
    require(state.equivalent_plastic_strain >= alpha, "Accepted accumulated plastic strain decreased");
    alpha = state.equivalent_plastic_strain;
    const double penetration = std::max(0., motion.displacement[1]);
    max_penetration = std::max(max_penetration, penetration);
    const double elastic_strain = (motion.displacement[0] - motion.displacement[1]) / L -
                                  2 * state.plastic_strain[3];
    kinetic = .5 * m * motion.velocity[0] * motion.velocity[0];
    plastic_loss = volume * yield * alpha;
    stored = .5 * volume * hardening * alpha * alpha;
    const double total = kinetic + plastic_loss + stored + .5 * volume * shear * elastic_strain * elastic_strain +
                         .5 * penalty * penetration * penetration;
    max_budget = std::max(max_budget, std::abs(total - initial_energy));
    open = motion.displacement[1] < -.01 && motion.velocity[0] < 0.;
    if (open)
      require(std::abs(elastic_strain) <= 1e-10, "Rebound retained elastic contact force after separation");
  }
  require(open && rejected && max_penetration > .25 && alpha > 0, "Rebound did not close, yield, reject and reopen");
  const double speed = -motion.velocity[0];
  std::cout << "dt " << dt << " s, separation " << time << " s, rebound speed " << speed << " mm/s"
            << " (reference " << expected_speed << "), alpha " << alpha << " (reference " << expected_alpha << ")\n"
            << "Initial " << initial_energy << ", final kinetic " << kinetic << ", plastic loss " << plastic_loss
            << ", hardening " << stored << ", max budget error " << max_budget << " N mm\n";
  return {max_budget, std::abs(speed - expected_speed), std::abs(alpha - expected_alpha)};
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  const double alpha = peak_plastic_reference();
  const double speed = std::sqrt(2 * (initial_energy - volume * (yield * alpha + .5 * hardening * alpha * alpha)) / m);
  const auto coarse = rebound(.0004, alpha, speed), fine = rebound(.0002, alpha, speed);
  require(fine.budget < coarse.budget && fine.budget <= .005 && fine.speed <= .005 && fine.plastic <= 5e-6,
          "Rebound energy budget or analytical turning point failed");
  std::cout << "PASS transient contact rebound and material rollback\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
