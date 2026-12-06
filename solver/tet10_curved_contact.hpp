// SPDX-License-Identifier: MIT
#pragma once

#include "contact_curved_penalty.hpp"
#include "contact_friction_transport.hpp"

#include <map>

namespace tet10::curved_contact {
using job_reader::json;
using contact_search::Position;
using Positions = std::vector<Position>;

struct Anchor {
  std::array<double, 2> uv;
  double gap_mm;
};
struct PointHistory {
  std::optional<Anchor> anchor;
  contact_search::TangentialHistory slip;
};
// The explicit pair has one face on each side. Local quadrature slot is the
// stable slave sample ID and every stored anchor belongs to the master face.
using History = std::map<std::size_t, PointHistory>;

inline bool friction_enabled(const std::optional<job_reader::SurfaceContact> &contact) {
  return contact && contact->pairs.front().friction.has_value();
}

inline json save(const History &history) {
  auto rows = json::array();
  for (const auto &[id, point] : history) {
    json row = {{"sample", id}, {"elastic_slip_mm", point.slip.elastic_slip_mm},
                {"accumulated_slip_mm", point.slip.accumulated_slip_mm}};
    if (const auto &anchor = point.anchor)
      row["anchor"] = {{"uv", anchor->uv}, {"gap_mm", anchor->gap_mm}};
    rows.push_back(std::move(row));
  }
  return rows;
}

inline History restore(const json &snapshot, const std::optional<job_reader::SurfaceContact> &contact) {
  const auto rows = snapshot.find("contact_friction");
  if (friction_enabled(contact) != (rows != snapshot.end()))
    throw std::runtime_error("Checkpoint curved contact_friction state does not match the job");
  History history;
  if (rows == snapshot.end())
    return history;
  const auto require = [](bool valid) {
    if (!valid)
      throw std::runtime_error("Invalid checkpoint curved contact_friction state");
  };
  const auto real = [&](const json &value) {
    require(value.is_number() && std::isfinite(value.get<double>()));
    return value.get<double>();
  };
  require(rows->is_array());
  const auto count = static_cast<std::size_t>(tri6::surface_rule().GetNPoints());
  for (const auto &row : *rows) {
    const auto &id = row.at("sample"), &elastic = row.at("elastic_slip_mm");
    require(job_reader::is_nonnegative_integer(id) && id.get<std::uint64_t>() < count &&
            elastic.is_array() && elastic.size() == 2);
    PointHistory point{std::nullopt, {{real(elastic[0]), real(elastic[1])}, real(row.at("accumulated_slip_mm"))}};
    require(point.slip.accumulated_slip_mm >= 0);
    if (const auto anchor = row.find("anchor"); anchor != row.end()) {
      const auto &uv = anchor->at("uv");
      require(uv.is_array() && uv.size() == 2);
      const double u = real(uv[0]), v = real(uv[1]), gap = real(anchor->at("gap_mm"));
      require(u > 0 && v > 0 && u + v < 1 && gap + contact->pairs.front().initial_gap_offset_mm < 0);
      point.anchor = Anchor{{u, v}, gap};
    } else {
      require(point.slip.elastic_slip_mm == contact_search::TangentialVector{});
    }
    require(history.emplace(id.get<std::size_t>(), point).second);
  }
  return history;
}

inline Positions current_positions(const Positions &reference, const mfem::Vector &u) {
  auto current = reference;
  const auto *values = u.HostRead();
  for (std::size_t i = 0; i < current.size(); ++i)
    for (int d = 0; d < 3; ++d)
      current[i][d] += values[3 * i + d];
  return current;
}

struct Evaluation {
  mfem::Vector residual;
  contact_search::NormalContactState<6> normal;
  History trial;
  json interfaces;
  std::size_t active_points = 0;
};

struct NormalProjection {
  std::size_t slot;
  std::array<double, 2> uv;
  double gap_mm;
};

// The host search owns the projected sample IDs for both normal assembly and
// friction. An alternate normal assembler consumes those same projections.
class NormalAssembly {
public:
  virtual ~NormalAssembly() = default;
  virtual void update(const Positions &positions, const std::vector<NormalProjection> &active) = 0;
  virtual Positions apply(const Positions *direction) = 0;
  std::size_t residual_calls = 0, tangent_calls = 0;
};

struct FrictionSample {
  std::size_t slot;
  Anchor anchor;
  contact_search::FrictionFrame frame;
  std::array<double, 6> slave_shape, master_shape;
  contact_search::TangentialHistory transported;
  contact_search::TangentialVector increment;
  double area_mm2, effective_gap_mm, penalty, stiffness, coefficient;
};

struct FrictionResult {
  contact_search::TangentialHistory trial;
  contact_search::TangentialVector slave_force_N;
};

class CoulombAssembly {
public:
  virtual ~CoulombAssembly() = default;
  virtual std::vector<FrictionResult> run(const std::vector<FrictionSample> &samples) = 0;
  std::size_t residual_batches = 0, tangent_plus_batches = 0, tangent_minus_batches = 0;
};

enum class EvaluationMode { full, tangent_plus, tangent_minus };

inline void validate_cuda_normal(const job_reader::SurfaceContact &contact) {
  if (contact.pairs.front().initial_gap_offset_mm != 0)
    throw std::runtime_error("CUDA Tet10 normal contact requires zero initial gap offset");
}

inline Evaluation evaluate(const job_reader::SurfaceContact &contact, const Positions &positions,
                            const History &history, EvaluationMode mode, NormalAssembly *normal = nullptr,
                            CoulombAssembly *coulomb = nullptr) {
  using namespace contact_search;
  using namespace contact_search::detail;
  const bool full = mode == EvaluationMode::full;
  Evaluation result{mfem::Vector(static_cast<int>(3 * positions.size())), {positions.size(), {}}, {}, json::array()};
  std::vector<WidePosition> residual(positions.size());
  std::vector<NormalProjection> projections;
  std::vector<FrictionSample> friction_samples;
  const auto &pair = contact.pairs.front();
  const auto &slave_face = contact.surfaces[pair.slave].facets.front();
  const auto &master_face = contact.surfaces[pair.master].facets.front();
  Position tangent_force{};
  double pressure_max = 0, penetration = 0;
  const auto scatter_friction = [&](const FrictionSample &point, const TangentialHistory &trial,
                                    const TangentialVector &local, double scale) {
    const auto force = friction_to_global(point.frame, local);
    scatter_penalty<6>(residual, slave_face, master_face, point.slave_shape, point.master_shape, force, -scale);
    if (full) {
      result.trial.insert_or_assign(point.slot, PointHistory{point.anchor, trial});
      for (int d = 0; d < 3; ++d)
        tangent_force[d] += scale * force[d];
    }
  };
  if (full)
    for (const auto &[id, point] : history)
      if (point.slip.accumulated_slip_mm > 0)
        result.trial.emplace(id, PointHistory{std::nullopt, {{}, point.slip.accumulated_slip_mm}});
  visit_curved_contact(contact, positions,
      [&](ContactSampleId id, const auto &slave, const auto &master, const auto &q,
          const auto &projection, const auto &law) {
        const auto gap = projection.gap_mm + law.initial_gap_offset_mm;
        const auto pressure = -law.penalty_N_per_mm3 * gap;
        if (full) {
          ++result.active_points;
          penetration = std::max(penetration, -gap);
          pressure_max = std::max(pressure_max, pressure);
          if (normal) {
            const auto &uv = projection.surface.uv;
            if (std::min({uv[0], uv[1], 1 - uv[0] - uv[1]}) <= 64 * std::numeric_limits<double>::epsilon())
              throw std::runtime_error("CUDA Tet10 normal contact requires an interior master projection");
            projections.push_back({id.quadrature, uv, projection.gap_mm});
          } else {
            scatter_penalty<6>(residual, slave, master, q.surface.shape, projection.surface.shape,
                               projection.surface.normal, -pressure * q.area_weight_mm2);
            auto sample = curved_normal_sample(id, slave, master, positions, q, projection, law);
            if (!sample.interior_projection)
              throw std::runtime_error("nonlinear Tet10 contact requires an interior master projection");
            result.normal.active.push_back(std::move(sample));
          }
        }
        if (!law.friction)
          return;
        const auto master_nodes = local_tri6(master, positions, positions[slave.nodes[0]]);
        const auto &uv = projection.surface.uv;
        const auto geometry = tri6::evaluate_surface(master_nodes, uv[0], uv[1]);
        const auto frame = make_friction_frame(geometry.tangent_u, geometry.tangent_v);
        TangentialHistory slip{};
        TangentialVector increment{};
        if (const auto old = history.find(id.quadrature); old != history.end()) {
          slip = old->second.slip;
          if (const auto &anchor = old->second.anchor) {
            const auto prior = tri6::evaluate_surface(master_nodes, anchor->uv[0], anchor->uv[1]);
            const auto prior_frame = make_friction_frame(prior.tangent_u, prior.tangent_v);
            slip = transport_tangential_history(slip, prior_frame, frame);
            auto relative = subtract(q.surface.point, sample(master_nodes, anchor->uv, prior).point);
            for (int d = 0; d < 3; ++d)
              relative[d] -= anchor->gap_mm * prior_frame.normal[d];
            increment = friction_to_local(frame, relative);
          }
        }
        const FrictionSample point{id.quadrature, {uv, projection.gap_mm}, frame,
                                   q.surface.shape, projection.surface.shape, slip, increment,
                                   q.area_weight_mm2, gap, law.penalty_N_per_mm3,
                                   law.friction->tangential_stiffness_MPa_per_mm, law.friction->coefficient};
        if (coulomb) {
          friction_samples.push_back(point);
        } else {
          const auto trial = update_coulomb(slip, increment, pressure, point.coefficient, point.stiffness);
          scatter_friction(point, trial.history, trial.slave_traction_MPa, point.area_mm2);
        }
      });
  if (!friction_samples.empty()) {
    const auto trial = coulomb->run(friction_samples);
    switch (mode) {
    case EvaluationMode::full: ++coulomb->residual_batches; break;
    case EvaluationMode::tangent_plus: ++coulomb->tangent_plus_batches; break;
    case EvaluationMode::tangent_minus: ++coulomb->tangent_minus_batches; break;
    }
    // Each result belongs to its original host quadrature slot. Perturbed
    // evaluations only scatter force and never publish their trial histories.
    for (std::size_t i = 0; i < friction_samples.size(); ++i)
      scatter_friction(friction_samples[i], trial[i].trial, trial[i].slave_force_N, 1.0);
  }
  if (!projections.empty()) {
    normal->update(positions, projections);
    const auto force = normal->apply(nullptr);
    ++normal->residual_calls;
    for (std::size_t i = 0; i < force.size(); ++i)
      for (int d = 0; d < 3; ++d)
        residual[i][d] += force[i][d];
  }
  const auto checked = checked_penalty_residual(residual);
  for (std::size_t i = 0; i < checked.size(); ++i)
    for (int d = 0; d < 3; ++d)
      result.residual[3 * i + d] = checked[i][d];
  if (full) {
    const auto force = [&](std::size_t surface) {
      Position total{};
      for (const auto node : contact.surfaces[surface].facets.front().nodes)
        for (int d = 0; d < 3; ++d)
          total[d] -= checked[node][d];
      return total;
    };
    const auto slave_force = force(pair.slave), master_force = force(pair.master);
    json report = {{"id", pair.id}, {"active_points", result.active_points}, {"max_penetration_mm", penetration},
                   {"min_gap_mm", result.active_points ? json(-penetration) : json(nullptr)}, {"max_pressure_MPa", pressure_max},
                   {"slave_force_N", slave_force}, {"master_force_N", master_force}};
    if (pair.friction) {
      double max_slip = 0;
      for (const auto &[id, point] : result.trial)
        max_slip = std::max(max_slip, point.slip.accumulated_slip_mm);
      report["max_slip_mm"] = max_slip;
      report["tangential_slave_force_N"] = tangent_force;
    }
    result.interfaces.push_back(std::move(report));
  }
  return result;
}

class Tangent final : public mfem::Operator {
public:
  Tangent(const job_reader::SurfaceContact &contact, const Positions &positions, const History &history,
           const contact_search::NormalContactState<6> &normal, const std::map<int, double> &fixed,
           std::size_t &normal_actions, std::size_t &coulomb_actions, NormalAssembly *normal_assembly,
           CoulombAssembly *coulomb_assembly)
      : Operator(static_cast<int>(3 * positions.size())), contact_(contact), positions_(positions), history_(history),
        normal_(normal), fixed_(fixed), normal_actions_(normal_actions), coulomb_actions_(coulomb_actions),
        normal_assembly_(normal_assembly), coulomb_assembly_(coulomb_assembly) {}

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    const auto *values = x.HostRead();
    Positions direction(positions_.size());
    double norm = 0;
    for (int i = 0; i < width; ++i)
      if (!fixed_.count(i)) {
        direction[i / 3][i % 3] = values[i];
        norm = std::max(norm, std::abs(values[i]));
      }
    const auto normal = normal_assembly_ ? normal_assembly_->apply(&direction)
                                        : contact_search::apply_normal_contact_tangent(normal_, direction);
    if (normal_assembly_)
      ++normal_assembly_->tangent_calls;
    else
      ++normal_actions_;
    y.SetSize(height);
    auto *action = y.HostWrite();
    for (std::size_t i = 0; i < direction.size(); ++i)
      for (int d = 0; d < 3; ++d)
        action[3 * i + d] = normal[i][d];

    // The normal action stays analytic. Differentiate the tangential force
    // at fixed accepted anchors, including projection and frame changes.
    if (contact_.pairs.front().friction && norm > 0) {
      const double step = 1e-6 / norm;
      auto plus = positions_, minus = positions_;
      for (std::size_t i = 0; i < direction.size(); ++i)
        for (int d = 0; d < 3; ++d) {
          plus[i][d] += step * direction[i][d];
          minus[i][d] -= step * direction[i][d];
        }
      auto difference = evaluate(contact_, plus, history_, EvaluationMode::tangent_plus, nullptr, coulomb_assembly_).residual;
      difference -= evaluate(contact_, minus, history_, EvaluationMode::tangent_minus, nullptr, coulomb_assembly_).residual;
      const auto *delta = difference.HostRead();
      for (int i = 0; i < height; ++i)
        action[i] += (0.5 / step) * delta[i];
      if (!coulomb_assembly_)
        ++coulomb_actions_;
    }
    for (const auto &[dof, value] : fixed_)
      action[dof] = 0;
  }
private:
  const job_reader::SurfaceContact &contact_;
  const Positions &positions_;
  const History &history_;
  const contact_search::NormalContactState<6> &normal_;
  const std::map<int, double> &fixed_;
  std::size_t &normal_actions_, &coulomb_actions_;
  NormalAssembly *normal_assembly_;
  CoulombAssembly *coulomb_assembly_;
};
} // namespace tet10::curved_contact
