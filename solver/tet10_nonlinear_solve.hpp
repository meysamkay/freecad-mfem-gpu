// SPDX-License-Identifier: MIT
#pragma once

#include "checkpoint.hpp"
#include "force_contact_start.hpp"
#include "increment_state.hpp"
#include "linear_solver.hpp"
#include "newton_cutback.hpp"
#include "tet10_body_force.hpp"
#include "tet10_curved_contact.hpp"
#include "tet10_neo_hookean_device.hpp"
#include "tet10_results.hpp"
#include "tet10_surface_load.hpp"

#include <csignal>
#include <iostream>
#include <sstream>

namespace tet10::neo_hookean {

struct RestartState {
  std::vector<mfem::real_t> displacement;
  curved_contact::History friction;
};

inline RestartState restart_values(const job_reader::Job &job, const job_reader::json &snapshot,
                                   const std::vector<load_steps::Increment> &schedule) {
  auto values = checkpoint::validate_state(snapshot, dof_count(job), schedule, job.input.contains("load_steps"));
  const double factor = snapshot.at("load_factor").get<double>();
  for (const auto &[dof, value] : prescribed_dofs(job))
    if (values[dof] != factor * value)
      throw std::runtime_error("Checkpoint displacement does not satisfy prescribed DOFs");
  mfem::Vector restored(values.data(), static_cast<int>(values.size()));
  assemble(job, restored, false);
  const auto settings = job.input.value("solver", job_reader::json::object());
  if (settings.value("record_accepted_subincrements", false)) {
    const auto &trace = snapshot.at("accepted_subincrements");
    if (!trace.is_array() || trace.empty())
      throw std::runtime_error("Checkpoint subincrement trace is empty or invalid");
    const auto &last = trace.back();
    if (last.at("step") != snapshot.at("accepted_increments") ||
        last.at("load_factor") != snapshot.at("load_factor") ||
        last.at("displacement_mm") != snapshot.at("displacement"))
      throw std::runtime_error("Checkpoint subincrement trace does not reach the accepted state");
  }
  return {std::move(values), curved_contact::restore(snapshot, job.surface_contact)};
}

namespace detail {
struct UncachedOperator {
  void cache(const mfem::Vector &) {} // Hyperelastic force is evaluated from displacement.
};

struct Equilibrium {
  Assembly solid;
  curved_contact::Positions positions;
  std::optional<curved_contact::Evaluation> contact;
};

// Let MFEM finish the current iteration and release its Krylov vectors.
// The caller checks the signal before using the returned correction.
class StopOnCancel final : public mfem::IterativeSolverMonitor {
public:
  explicit StopOnCancel(const volatile std::sig_atomic_t &cancelled) : cancelled_(cancelled) {}

  void MonitorResidual(int, mfem::real_t, const mfem::Vector &, bool) override {
    if (cancelled_)
      converged = true;
  }

private:
  const volatile std::sig_atomic_t &cancelled_;
};

inline void add_forces(job_reader::json &row, const mfem::Vector &residual, const mfem::Vector &external,
                       const std::map<int, double> &fixed, double factor) {
  Point reaction{}, applied{};
  const auto *forces = residual.HostRead(), *loads = external.HostRead();
  for (const auto &[dof, value] : fixed)
    reaction[dof % 3] += forces[dof];
  for (int i = 0; i < external.Size(); ++i)
    applied[i % 3] += factor * loads[i];
  row["support_reaction_N"] = reaction;
  row["applied_force_N"] = applied;
}
} // namespace detail

inline job_reader::json solve_nonlinear(const job_reader::Job &job, const volatile std::sig_atomic_t &cancelled,
                                        const std::filesystem::path &checkpoint_path,
                                        const std::filesystem::path &restart_path, bool device_bulk = false,
                                        curved_contact::NormalAssembly *normal_assembly = nullptr,
                                        curved_contact::CoulombAssembly *coulomb_assembly = nullptr) {
  using job_reader::json;
  using nonlinear::NewtonFailure;
  using nonlinear::NewtonFailureKind;
  const auto &input = job.input;
  const auto settings = input.value("solver", json::object());
  if (!settings.is_object())
    throw std::runtime_error("solver must be an object");
  const std::set<std::string> supported{"steps", "max_newton", "max_linear", "relative_tolerance",
                                        "absolute_tolerance", "max_cutbacks", "adaptive", "linear_method",
                                        "record_accepted_subincrements"};
  for (auto it = settings.begin(); it != settings.end(); ++it)
    if (!supported.count(it.key()))
      throw std::runtime_error("unsupported nonlinear_neo_hookean solver setting: " + it.key());
  if (settings.value("linear_method", "gmres") != "gmres")
    throw std::runtime_error("nonlinear_neo_hookean requires solver.linear_method gmres");
  const bool record_subincrements = settings.value("record_accepted_subincrements", false);
  const auto count = [&](const char *key, int fallback, int minimum) {
    const auto value = settings.value(key, json(fallback));
    if (!job_reader::is_nonnegative_integer(value) || value < minimum ||
        value.get<std::uint64_t>() > std::numeric_limits<int>::max())
      throw std::runtime_error(std::string("invalid nonlinear_neo_hookean solver.") + key);
    return value.get<int>();
  };
  const int max_newton = count("max_newton", 30, 1), max_linear = count("max_linear", 1000, 1);
  const int cutbacks = count("max_cutbacks", 0, 0);
  if (!input.contains("load_steps"))
    count("steps", 10, 1);
  const double relative = settings.value("relative_tolerance", 1e-8);
  const double absolute = settings.value("absolute_tolerance", 1e-9);
  if (!(relative > 0 && relative < 1) || !std::isfinite(absolute) || absolute <= 0)
    throw std::runtime_error("invalid nonlinear_neo_hookean force tolerances");
  std::optional<nonlinear::IncrementBounds> bounds;
  if (settings.contains("adaptive")) {
    const auto &adaptive = settings.at("adaptive");
    bounds = {adaptive.at("min_increment").get<double>(), adaptive.at("max_increment").get<double>(),
              adaptive.at("growth_factor").get<double>()};
    if (!(0 < bounds->minimum && bounds->minimum <= bounds->maximum && bounds->maximum <= 1 &&
          bounds->growth >= 1 && std::isfinite(bounds->growth)))
      throw std::runtime_error("solver.adaptive requires 0 < min_increment <= max_increment <= 1 and finite growth_factor >= 1");
  }
  const auto check_cancelled = [&] {
    if (cancelled)
      throw std::runtime_error("Cancelled");
  };

  const int size = dof_count(job);
  detail::StopOnCancel stop_on_cancel(cancelled);
  const auto fixed = prescribed_dofs(job);
  if (fixed.size() < 6)
    throw std::runtime_error("nonlinear_neo_hookean requires constraints that remove all rigid body modes");
  mfem::Vector external(size);
  external = 0.0;
  const auto loads = input.value("loads", json::array());
  for (std::size_t i = 0; i < loads.size(); ++i) {
    const auto [dof, value] = nodal_value(loads[i], size, "loads[" + std::to_string(i) + "]");
    external[dof] += value;
  }
  // Integrate on the reference configuration once. Like nodal forces, these
  // dead loads follow the load schedule, including cutbacks and restarts.
  const bool has_body_force = input.contains("body_acceleration_mm_per_s2");
  auto body_force = has_body_force ? add_body_forces(job, external) : Point{};
  const bool has_surface_load = input.contains("surface_loads");
  auto surface_force = has_surface_load ? add_surface_forces(job, external) : Point{};
  const auto node_ids = result_node_ids(input);
  const auto contact_start = force_contact::prepare(
      job, external, [&](int dof) { return fixed.count(dof) != 0; });
  std::vector<load_steps::Curve> curves;
  const auto schedule = load_steps::schedule(input, settings, cutbacks || bounds ? &curves : nullptr);
  const int steps = static_cast<int>(schedule.size());
  nonlinear::IncrementState state(size);
  detail::UncachedOperator op;
  std::optional<DeviceOperator> bulk;
  mfem::Array<int> essential;
  if (device_bulk) {
    bulk.emplace(job);
    for (const auto &[dof, value] : fixed)
      essential.Append(dof);
  }
  std::size_t contact_evaluations = 0, normal_actions = 0, krylov_solves = 0;
  std::size_t krylov_iterations = 0, preconditioned_solves = 0;
  std::size_t coulomb_evaluations = 0, coulomb_actions = 0;
  auto history = json::array();
  auto accepted_subincrements = json::array();
  curved_contact::History contact_history;
  const auto reference = input.at("nodes").get<curved_contact::Positions>();
  std::optional<checkpoint::Fingerprint> fingerprint;
  if (!checkpoint_path.empty() || !restart_path.empty())
    fingerprint.emplace(input);
  if (!restart_path.empty()) {
    auto snapshot = checkpoint::validate(restart_path, *fingerprint, schedule);
    auto values = restart_values(job, snapshot, schedule);
    state.restore(snapshot.at("accepted_increments").get<int>(), snapshot.at("load_factor").get<double>(),
                  values.displacement);
    contact_history = std::move(values.friction);
    history = std::move(snapshot.at("history"));
    if (record_subincrements)
      accepted_subincrements = std::move(snapshot.at("accepted_subincrements"));
  }
  const auto evaluate = [&](const mfem::Vector &u, bool tangent, double factor,
                            const curved_contact::History &accepted_contact) {
    try {
      check_cancelled();
      detail::Equilibrium result;
      if (bulk) {
        result.solid.min_J = bulk->Update(u);
        result.solid.residual.SetSize(size);
        result.solid.residual.UseDevice(true);
        bulk->Residual(result.solid.residual);
      } else {
        result.solid = assemble(job, u, tangent);
      }
      if (job.surface_contact) {
        result.positions = curved_contact::current_positions(reference, u);
        result.contact = curved_contact::evaluate(*job.surface_contact, result.positions, accepted_contact,
                                                  curved_contact::EvaluationMode::full,
                                                  normal_assembly, coulomb_assembly);
        result.solid.residual += result.contact->residual;
        ++contact_evaluations;
        if (!coulomb_assembly && result.contact->active_points && curved_contact::friction_enabled(job.surface_contact))
          ++coulomb_evaluations;
      }
      result.solid.residual.Add(-factor, external);
      if (result.solid.residual.CheckFinite() != 0)
        throw NewtonFailure(NewtonFailureKind::residual, "Non-finite Tet10 residual");
      return result;
    } catch (const DeformationError &error) {
      throw NewtonFailure(NewtonFailureKind::geometry, error.what());
    }
  };
  while (state.accepted_increments() < steps) {
    const int step = state.accepted_increments() + 1;
    const auto &increment = schedule[step - 1];
    auto rows = json::array();
    auto subincrements = json::array();
    const auto event = [&](const char *name, double fraction, double factor, const NewtonFailure *failure = nullptr) {
      json row = {{"event", name}, {"step", step}, {"steps", steps}, {"step_fraction", fraction},
                  {"trial_load_factor", factor}, {"accepted_increments", state.accepted_increments()},
                  {"accepted_load_factor", state.load_factor()}};
      if (failure) {
        row["reason"] = nonlinear::name(failure->kind);
        row["message"] = failure->what();
      }
      std::cout << row.dump() << std::endl;
    };
    // Converged subincrements can advance the working anchors. Publish them
    // only after the enclosing displacement increment has committed.
    auto working_contact = contact_history;
    state.advance(op, increment.factor, [&](mfem::Vector &u) {
      const auto factor_at = [&](double fraction) {
        return fraction == increment.fraction
                   ? increment.factor
                   : load_steps::factor_at(curves[increment.load_step - 1], fraction);
      };
      const auto attempt = [&](double fraction) {
        const double factor = factor_at(fraction);
        rows.clear();
        try {
          auto *values = u.HostReadWrite();
          for (const auto &[dof, value] : fixed)
            values[dof] = factor * value;
          const auto seeds = contact_start.predict(factor, u);
          double tolerance = absolute;
          for (int it = 0; it <= max_newton; ++it) {
            auto result = evaluate(u, true, factor, working_contact);
            auto residual = result.solid.residual;
            auto *free_residual = residual.HostReadWrite();
            for (const auto &[dof, value] : fixed)
              free_residual[dof] = 0;
            const double norm = residual.Norml2();
            if (!std::isfinite(norm))
              throw NewtonFailure(NewtonFailureKind::residual, "Non-finite Tet10 residual");
            if (it == 0)
              tolerance += relative * norm;
            rows.push_back({{"step", step}, {"steps", steps}, {"iteration", it}, {"residual_N", norm},
                            {"min_J", result.solid.min_J}, {"load_step", increment.load_step},
                            {"increment", increment.increment}, {"step_fraction", fraction}, {"load_factor", factor}});
            if (it == 0 && !seeds.empty())
              rows.back()["contact_predictor"] = seeds;
            if (norm <= tolerance) {
              detail::add_forces(rows.back(), result.solid.residual, external, fixed, factor);
              if (result.contact) {
                rows.back()["contact_interfaces"] = std::move(result.contact->interfaces);
                working_contact = std::move(result.contact->trial);
              }
              if (record_subincrements) {
                auto row = rows.back();
                const auto *values = u.HostRead();
                row["displacement_mm"] = std::vector<mfem::real_t>(values, values + size);
                auto &reactions = row["reactions_N"] = json::array();
                const auto *forces = result.solid.residual.HostRead();
                for (const auto &entry : fixed)
                  reactions.push_back({entry.first, forces[entry.first]});
                subincrements.push_back(std::move(row));
              }
              return;
            }
            if (it == max_newton)
              break;
            std::optional<mfem::ConstrainedOperator> constrained_bulk;
            if (bulk)
              constrained_bulk.emplace(&*bulk, essential, false, mfem::Operator::DIAG_ONE);
            else
              for (const auto &[dof, value] : fixed)
                result.solid.tangent->EliminateRowCol(dof);
            const mfem::Operator &bulk_action = constrained_bulk
                ? static_cast<const mfem::Operator &>(*constrained_bulk) : *result.solid.tangent;
            std::optional<curved_contact::Tangent> contact_action;
            std::optional<mfem::SumOperator> total_action;
            if (result.contact && result.contact->active_points) {
              contact_action.emplace(*job.surface_contact, result.positions, working_contact,
                                     *result.contact, fixed, normal_actions, coulomb_actions,
                                     normal_assembly, coulomb_assembly);
              total_action.emplace(&bulk_action, 1.0, &*contact_action, 1.0, false, false);
            }
            // Precondition the constrained solid at the current Newton state.
            // The full GMRES operator still includes the active contact tangent.
            // Set it first so MFEM keeps the smoother bound to the bulk alone.
            // Chebyshev holds a reference to diagonal throughout the solve.
            mfem::Vector diagonal;
            std::optional<mfem::GSSmoother> smoother;
            std::optional<mfem::OperatorChebyshevSmoother> chebyshev;
            auto solver = linear_solve::make_solver(linear_solve::Method::gmres);
            force_contact::Correction correction_action(
                total_action ? static_cast<const mfem::Operator &>(*total_action) : bulk_action,
                contact_start);
            solver->SetOperator(correction_action);
            if (bulk) {
              diagonal.SetSize(size);
              diagonal.UseDevice(true);
              constrained_bulk->AssembleDiagonal(diagonal);
              if (diagonal.CheckFinite() == 0 && diagonal.Min() > 0.0) {
                // Matrix-free Jacobi scaling alone stalls on refined Tet10
                // meshes. MFEM estimates the spectrum of the scaled tangent.
                chebyshev.emplace(*constrained_bulk, diagonal, essential, 4);
                solver->SetPreconditioner(*chebyshev);
                ++preconditioned_solves;
              }
            } else {
              result.solid.tangent->GetDiag(diagonal);
              if (diagonal.Min() > 0.0) {
                smoother.emplace(*result.solid.tangent);
                solver->SetPreconditioner(*smoother);
              }
            }
            constexpr double linear_tolerance = 1e-10;
            solver->SetMaxIter(max_linear);
            solver->SetRelTol(linear_tolerance);
            solver->SetPrintLevel(-1);
            solver->SetMonitor(stop_on_cancel);
            mfem::Vector du(size);
            du = 0.0;
            residual.Neg();
            solver->Mult(residual, du);
            check_cancelled();
            ++krylov_solves;
            krylov_iterations += solver->GetNumIterations();
            rows.back()["linear_iterations"] = solver->GetNumIterations();
            if (!solver->GetConverged()) {
              std::ostringstream message;
              message << "Tet10 GMRES correction failed at Newton iteration " << it + 1
                      << " (linear iterations " << solver->GetNumIterations()
                      << ", relative residual " << solver->GetFinalNorm() / solver->GetInitialNorm()
                      << ", target " << linear_tolerance << "). ";
              if (result.contact && !result.contact->active_points)
                message << "No active contact points. Check that the force pushes the faces together, "
                           "the gap is within search distance and each body has enough support.";
              else
                message << "Check the restraints and try smaller load increments." << contact_start.guidance();
              throw NewtonFailure(NewtonFailureKind::linear_solve, message.str());
            }
            auto *correction = du.HostReadWrite();
            for (const auto &[dof, value] : fixed)
              correction[dof] = 0;
            bool reduced = false;
            for (int ls = 0; ls < 24; ++ls) {
              const double scale = std::ldexp(1.0, -ls);
              mfem::Vector candidate(u);
              candidate.Add(scale, du);
              try {
                auto trial = evaluate(candidate, false, factor, working_contact).solid.residual;
                auto *free_trial = trial.HostReadWrite();
                for (const auto &[dof, value] : fixed)
                  free_trial[dof] = 0;
                if (trial.Norml2() <= (1 - 1e-4 * scale) * norm) {
                  u = candidate;
                  reduced = true;
                  break;
                }
              } catch (const NewtonFailure &failure) {
                if (failure.kind != NewtonFailureKind::geometry && failure.kind != NewtonFailureKind::residual)
                  throw;
              }
            }
            if (!reduced)
              throw NewtonFailure(NewtonFailureKind::line_search,
                                  "Tet10 Newton line search failed." + contact_start.guidance());
          }
          throw NewtonFailure(NewtonFailureKind::iteration_limit,
                              "Tet10 Newton iteration limit reached." + contact_start.guidance());
        } catch (const NewtonFailure &failure) {
          event("increment_rejected", fraction, factor, &failure);
          throw;
        }
      };
      const double start = increment.increment == 1 ? 0.0 : schedule[step - 2].fraction;
      const auto report = [&](NewtonFailureKind kind, double from, double target, double retry) {
        std::cout << "Newton cutback at increment " << step << " (" << nonlinear::name(kind)
                  << "): fraction " << from << " -> " << target << ", retry " << retry << std::endl;
      };
      if (bounds) {
        nonlinear::solve_bounded_interval(u, start, increment.fraction, cutbacks, *bounds, attempt, report,
                                          [&](double, double target) {
                                            event("adaptive_subincrement", target, factor_at(target));
                                          });
      } else if (cutbacks) {
        nonlinear::solve_interval(u, start, increment.fraction, cutbacks, attempt, report);
      } else {
        attempt(increment.fraction);
      }
      check_cancelled();
    });
    contact_history = std::move(working_contact);
    history.insert(history.end(), rows.begin(), rows.end());
    if (record_subincrements)
      accepted_subincrements.insert(accepted_subincrements.end(), subincrements.begin(), subincrements.end());
    if (!checkpoint_path.empty()) {
      auto snapshot = fingerprint->metadata(state.accepted_increments(), state.load_factor());
      const auto *u = state.displacement().HostRead();
      snapshot["displacement"] = std::vector<mfem::real_t>(u, u + size);
      snapshot["history"] = history;
      if (record_subincrements)
        snapshot["accepted_subincrements"] = accepted_subincrements;
      if (curved_contact::friction_enabled(job.surface_contact))
        snapshot["contact_friction"] = curved_contact::save(contact_history);
      checkpoint::write(checkpoint_path, snapshot);
    }
    event("increment_accepted", increment.fraction, increment.factor);
  }

  const auto &u = state.displacement();
  const auto final = evaluate(u, false, state.load_factor(), contact_history);
  const auto *values = u.HostRead(), *forces = final.solid.residual.HostRead();
  const char *backend = device_bulk && mfem::Device::Allows(mfem::Backend::CUDA) ? "cuda" : "cpu";
  json result = {{"schema_version", 2}, {"status", "converged"}, {"units", "mm_N_MPa"}, {"device", backend},
                 {"analysis", "nonlinear_neo_hookean"}, {"element_type", "tet10"}, {"nodes", size / 3},
                 {"elements", job.elements.size()}, {"node_ids", node_ids}, {"accepted_increments", steps},
                 {"load_factor", state.load_factor()}, {"min_J", final.solid.min_J}, {"linear_method", "gmres"},
                 {"history", std::move(history)}};
  auto &displacement = result["displacement"] = json::array();
  for (int i = 0; i < size; i += 3)
    displacement.push_back({values[i], values[i + 1], values[i + 2]});
  auto &reactions = result["reactions"] = json::array();
  for (const auto &[dof, value] : fixed)
    reactions.push_back({{"node", dof / 3}, {"component", dof % 3}, {"value", forces[dof]}});
  add_stress_results(job, u, result, nullptr, /*finite_strain=*/true);
  detail::add_forces(result, final.solid.residual, external, fixed, state.load_factor());
  for (int d = 0; d < 3; ++d) {
    body_force[d] *= state.load_factor();
    surface_force[d] *= state.load_factor();
  }
  if (has_body_force)
    result["body_force_N"] = body_force;
  if (has_surface_load)
    result["surface_force_N"] = surface_force;
  if (record_subincrements)
    result["accepted_subincrements"] = std::move(accepted_subincrements);
  if (final.contact) {
    result["contact_type"] = "surface_pairs";
    // Preserve the final converged diagnostic from before publishing anchors.
    result["contact_interfaces"] = result.at("history").back().at("contact_interfaces");
  }
  if (bulk) {
    const auto ran = [](bool work, const char *where) { return work ? where : "not_run"; };
    const auto normal_residuals = normal_assembly ? normal_assembly->residual_calls : 0;
    const auto normal_tangents = normal_assembly ? normal_assembly->tangent_calls : 0;
    const auto friction_residuals = coulomb_assembly ? coulomb_assembly->residual_batches : 0;
    const auto friction_tangents = coulomb_assembly
        ? coulomb_assembly->tangent_plus_batches + coulomb_assembly->tangent_minus_batches : 0;
    result["stage_backends"] = {
        {"bulk_residual", ran(bulk->residual_calls, backend)},
        {"bulk_tangent", ran(bulk->tangent_calls, backend)},
        {"bulk_diagonal", ran(bulk->diagonal_calls, backend)},
        {"krylov_preconditioner", ran(preconditioned_solves, backend)},
        {"deformation_validation", "cpu"}, {"stress_recovery", "cpu"},
        {"krylov_vectors", ran(krylov_solves, backend)}, {"newton_krylov_control", "cpu"},
        {"contact_search_projection", ran(contact_evaluations, "cpu")},
        {"contact_normal_residual", normal_assembly ? ran(normal_residuals, backend) : ran(contact_evaluations, "cpu")},
        {"contact_normal_tangent", normal_assembly ? ran(normal_tangents, backend) : ran(normal_actions, "cpu")},
        {"contact_coulomb_residual", coulomb_assembly ? ran(friction_residuals, backend) : ran(coulomb_evaluations, "cpu")},
        {"contact_coulomb_tangent", coulomb_assembly ? ran(friction_tangents, backend) : ran(coulomb_actions, "cpu")},
        {"contact_anchor_transport_scatter_commit", ran(contact_evaluations, "cpu")}};
    result["stage_usage"] = {
        {"bulk_residual_evaluations", bulk->residual_calls}, {"bulk_tangent_actions", bulk->tangent_calls},
        {"bulk_diagonal_assemblies", bulk->diagonal_calls}, {"krylov_iterations", krylov_iterations},
        {"preconditioned_solves", preconditioned_solves},
        {"krylov_solves", krylov_solves}, {"host_contact_evaluations", contact_evaluations},
        {"host_normal_tangent_actions", normal_actions},
        {"host_coulomb_residual_batches", coulomb_evaluations}, {"host_coulomb_tangent_actions", coulomb_actions}};
    if (normal_assembly) {
      result["stage_usage"]["normal_operator_residual_assemblies"] = normal_residuals;
      result["stage_usage"]["normal_operator_tangent_actions"] = normal_tangents;
    }
    if (coulomb_assembly) {
      result["stage_usage"]["coulomb_operator_residual_batches"] = friction_residuals;
      result["stage_usage"]["coulomb_operator_tangent_sample_batches"] = friction_tangents;
      result["stage_usage"]["coulomb_operator_positive_perturbation_batches"] = coulomb_assembly->tangent_plus_batches;
      result["stage_usage"]["coulomb_operator_negative_perturbation_batches"] = coulomb_assembly->tangent_minus_batches;
    }
  }
  return result;
}
} // namespace tet10::neo_hookean
