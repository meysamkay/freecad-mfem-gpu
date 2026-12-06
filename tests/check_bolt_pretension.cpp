// SPDX-License-Identifier: MIT
#include "bolt_pretension.hpp"
#include "contact_augmented_normal.hpp"
#include "load_steps.hpp"

#include <iomanip>
#include <iostream>
#include <numeric>

namespace {
using namespace contact_search;
namespace mpc = multipoint_constraints;
using bolt_pretension::Bolt;

constexpr int nodes = 8, adjustment = 3 * nodes, dofs = adjustment + 1;
constexpr int lower = 2, upper = 3 * 7 + 2;
constexpr double gap_mm = .02, bolt_k = 2000, lower_k = 8000, upper_k = 6000, contact_k = 60000;
constexpr double target_N = 100, service_N = 80;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

std::vector<InterfaceLink> interfaces() {
  const std::vector<Position> points{{0, 0, -1}, {0, 0, 0}, {2, 0, 0}, {0, 2, 0},
                                    {0, 0, gap_mm}, {2, 0, gap_mm}, {0, 2, gap_mm}, {0, 0, 1}};
  const job_reader::ContactSurface slave{"upper", {{1, 0, {4, 6, 5}}}},
                                   master{"lower", {{0, 0, {1, 2, 3}}}};
  return bind_interface(slave, master, points, .05);
}

struct Joint {
  const Bolt bolt{0, 21, adjustment, {0, 0, 1}, bolt_k};
  const AugmentedNormalContact contact{interfaces(), contact_k / 3};
  const std::vector<double> multipliers{0, 0, 0}; // Plain unilateral penalty.
  mfem::DenseMatrix stiffness{dofs};
  AugmentedNormalTrial trial;

  Joint() {
    stiffness = 0.;
    bolt.add_stiffness(stiffness);
    for (int i = 1; i <= 3; ++i) {
      spring(lower, 3 * i + 2, lower_k / 3);
      spring(upper, 3 * (i + 3) + 2, upper_k / 3);
    }
  }

  void spring(int a, int b, double k) {
    stiffness(a, a) += k;
    stiffness(b, b) += k;
    stiffness(a, b) -= k;
    stiffness(b, a) -= k;
  }

  void cache(const mfem::Vector &u) {
    std::vector<Position> position(nodes);
    for (int i = 0; i < nodes; ++i)
      position[i][2] = u[3 * i + 2];
    trial = contact.evaluate(position, multipliers);
  }

  void equilibrate(mfem::Vector &u, const mfem::Vector &load, const mpc::Equation *lock) {
    std::vector<mpc::Equation> constraints{{lower, {}}};
    for (int i = 0; i < nodes; ++i)
      for (int d = 0; d < 2; ++d)
        constraints.push_back({3 * i + d, {}});
    if (lock) {
      u[lock->dependent] = lock->value;
      constraints.push_back({lock->dependent, {}}); // Zero correction at the locked cut.
    } else if (u[upper] == 0) {
      // Seed the closed branch for the first force-controlled increment.
      // The force-driven cut has a rigid mode until the joint closes.
      for (int i = 4; i < nodes; ++i)
        u[3 * i + 2] = -gap_mm - 1e-4;
    }
    mpc::Elimination elimination(dofs, constraints);
    mfem::Vector rhs(dofs);
    for (int iteration = 0; iteration < 8; ++iteration) {
      cache(u);
      stiffness.Mult(u, rhs);
      for (int i = 0; i < nodes; ++i)
        rhs[3 * i + 2] += trial.residual_N[i][2];
      rhs.Neg();
      rhs += load;
      double error = 0;
      for (int row : elimination.free_dofs())
        error = std::max(error, std::abs(rhs[row]));
      if (error <= 1e-10)
        return;
      auto tangent = stiffness;
      for (int j = 0; j < nodes; ++j) {
        std::vector<Position> direction(nodes);
        direction[j][2] = 1;
        const auto action = contact.tangent(trial, direction);
        for (int i = 0; i < nodes; ++i)
          tangent(3 * i + 2, 3 * j + 2) += action[i][2];
      }
      const auto system = elimination.reduce(tangent, rhs);
      mfem::Vector correction(system.load.Size());
      mfem::DenseMatrixInverse(system.stiffness, true).Mult(system.load, correction);
      u += elimination.expand(correction);
    }
    throw std::runtime_error("bolt contact equilibrium failed");
  }
};

struct Errors {
  double force = 0, displacement = 0, balance = 0;

  void check(const Joint &joint, const mfem::Vector &u, double tension, double clamp,
             double service, double locked_mm) {
    const auto &rows = joint.trial.projected_force_N;
    const double actual_clamp = std::accumulate(rows.begin(), rows.end(), 0.);
    const double actual_bolt = joint.bolt.tension_N(u);
    mfem::Vector elastic(dofs);
    joint.stiffness.Mult(u, elastic);
    const double support = elastic[lower];
    double action_reaction = 0;
    for (const auto &r : joint.trial.residual_N)
      action_reaction += r[2];
    force = std::max({force, std::abs(actual_bolt - tension), std::abs(actual_clamp - clamp)});
    balance = std::max({balance, std::abs(actual_bolt - actual_clamp - service),
                        std::abs(support + service), std::abs(action_reaction)});
    displacement = std::max(displacement, std::abs(u[adjustment] - locked_mm));
    const double top = tension / bolt_k - locked_mm;
    displacement = std::max(displacement, std::abs(u[upper] - top));
    for (int i = 1; i <= 3; ++i) {
      displacement = std::max(displacement, std::abs(u[3 * i + 2] + clamp / lower_k));
      displacement = std::max(displacement, std::abs(u[3 * (i + 3) + 2] - (top + clamp / upper_k)));
    }
    std::cout << "Service " << service << " N, bolt " << actual_bolt << " N, clamp " << actual_clamp
              << " N, tightening " << u[adjustment] << " mm\n";
  }
};

struct Rejected {};

void reject_trial(Joint &joint, nonlinear::IncrementState &state, const mpc::Equation *lock) {
  const mfem::Vector before(state.displacement());
  const int count = state.accepted_increments();
  const double factor = state.load_factor();
  const auto pressure = joint.trial.projected_force_N;
  try {
    state.advance(joint, -2, [&](mfem::Vector &u) {
      mfem::Vector load(dofs);
      load = 0.;
      if (lock)
        load[upper] = 320;
      else
        joint.bolt.add_preload(load, 140);
      joint.equilibrate(u, load, lock);
      require(joint.trial.projected_force_N != pressure, "rejected trial did not change contact");
      throw Rejected{};
    });
    throw std::runtime_error("rejected bolt increment returned normally");
  } catch (const Rejected &) {
    for (int i = 0; i < dofs; ++i)
      require(state.displacement()[i] == before[i], "rejection changed accepted bolt state");
    require(state.accepted_increments() == count && state.load_factor() == factor &&
            joint.trial.projected_force_N == pressure, "rejection changed accepted load or contact");
  }
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  Joint joint;
  nonlinear::IncrementState state(dofs);
  try {
    joint.bolt.lock(state);
    throw std::runtime_error("lock accepted before equilibrium");
  } catch (const std::invalid_argument &) {
  }
  constexpr double compliance = 1 / lower_k + 1 / upper_k + 1 / contact_k;
  constexpr double setting = gap_mm + target_N * (1 / bolt_k + compliance);
  const auto program = job_reader::json::parse(R"({"load_steps":[
      {"increments":4,"curve":[[0,0],[1,1]]},
      {"increments":4,"curve":[[0,1],[0.25,1],[0.5,0],[0.75,-3],[1,1]]}
    ]})");
  Errors errors;
  mpc::Equation lock{};
  for (const auto &inc : load_steps::schedule(program, {})) {
    const bool preload = inc.load_step == 1;
    const double applied = preload ? 0 : service_N * (1 - inc.factor);
    const double requested = preload ? target_N * inc.factor : 0;
    state.advance(joint, inc.factor, [&](mfem::Vector &u) {
      mfem::Vector load(dofs);
      load = 0.;
      load[upper] = applied;
      if (preload)
        joint.bolt.add_preload(load, requested);
      joint.equilibrate(u, load, preload ? nullptr : &lock);
    });
    const double clamp = preload ? requested : std::max(0., target_N - applied / (1 + bolt_k * compliance));
    const double expected_setting = preload ? gap_mm + requested * (1 / bolt_k + compliance) : setting;
    errors.check(joint, state.displacement(), clamp + applied, clamp, applied, expected_setting);
    if (preload && inc.increment == 4) {
      reject_trial(joint, state, nullptr);
      lock = joint.bolt.lock(state);
    }
    if (!preload) {
      require(state.displacement()[adjustment] == lock.value, "service load changed locked bolt adjustment");
      if (inc.increment == 1)
        reject_trial(joint, state, &lock);
    }
  }
  require(state.accepted_increments() == 8 && errors.force <= 1e-9 &&
          errors.balance <= 1e-9 && errors.displacement <= 1e-12, "bolt joint analytical comparison failed");
  std::cout << "Maximum force error " << errors.force << " N, displacement error " << errors.displacement
            << " mm, force balance " << errors.balance << " N\n"
            << "PASS bolted contact preload, locked service increments and rollback\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
