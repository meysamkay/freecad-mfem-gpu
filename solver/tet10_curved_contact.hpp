// SPDX-License-Identifier: MIT
#pragma once

#include "contact_curved_penalty.hpp"
#include "contact_friction_transport.hpp"

#include <map>
#include <tuple>

namespace tet10::curved_contact {
using contact_search::Position;
using job_reader::json;
using Positions = std::vector<Position>;

struct Anchor {
  std::array<double, 2> uv;
  double gap_mm;
  std::size_t master_face;
};
struct PointHistory {
  std::optional<Anchor> anchor;
  contact_search::TangentialHistory slip;
};
// A material sample stays on its slave facet even when sliding changes
// the projected master. Keep the old master only in the committed anchor.
struct SampleKey {
  std::size_t interface, slave_face, quadrature;
  bool operator<(const SampleKey &other) const {
    return std::tie(interface, slave_face, quadrature) <
           std::tie(other.interface, other.slave_face, other.quadrature);
  }
};
using History = std::map<SampleKey, PointHistory>;

inline bool friction_enabled(const job_reader::SurfaceContact &contact) {
  return std::any_of(contact.pairs.begin(), contact.pairs.end(),
                     [](const auto &pair) { return pair.friction.has_value(); });
}
inline bool friction_enabled(const std::optional<job_reader::SurfaceContact> &contact) {
  return contact && friction_enabled(*contact);
}

inline json save(const History &history) {
  auto rows = json::array();
  for (const auto &[id, point] : history) {
    json row = {{"sample", id.quadrature},
                {"elastic_slip_mm", point.slip.elastic_slip_mm},
                {"accumulated_slip_mm", point.slip.accumulated_slip_mm}};
    // Zero is the implicit index in earlier single-facet checkpoints.
    if (id.interface)
      row["interface"] = id.interface;
    if (id.slave_face)
      row["slave_face"] = id.slave_face;
    if (const auto &anchor = point.anchor) {
      row["anchor"] = {{"uv", anchor->uv}, {"gap_mm", anchor->gap_mm}};
      if (anchor->master_face)
        row["anchor"]["master_face"] = anchor->master_face;
    }
    rows.push_back(std::move(row));
  }
  return rows;
}

inline History restore(const json &snapshot,
                       const std::optional<job_reader::SurfaceContact> &contact) {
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
  const auto index = [&](const json &row, const char *name, std::size_t limit) {
    if (!row.contains(name))
      return std::size_t{0};
    const auto &value = row.at(name);
    require(job_reader::is_nonnegative_integer(value) && value.get<std::uint64_t>() < limit);
    return value.get<std::size_t>();
  };
  require(rows->is_array());
  const auto count = static_cast<std::size_t>(tri6::surface_rule().GetNPoints());
  for (const auto &row : *rows) {
    const auto &id = row.at("sample"), &elastic = row.at("elastic_slip_mm");
    require(job_reader::is_nonnegative_integer(id) && id.get<std::uint64_t>() < count &&
            elastic.is_array() && elastic.size() == 2);
    const auto interface = index(row, "interface", contact->pairs.size());
    const auto &pair = contact->pairs[interface];
    require(pair.friction.has_value());
    const auto slave_face = index(row, "slave_face", contact->surfaces[pair.slave].facets.size());
    PointHistory point{std::nullopt,
                       {{real(elastic[0]), real(elastic[1])}, real(row.at("accumulated_slip_mm"))}};
    require(point.slip.accumulated_slip_mm >= 0);
    if (const auto anchor = row.find("anchor"); anchor != row.end()) {
      const auto &uv = anchor->at("uv");
      require(uv.is_array() && uv.size() == 2);
      const double u = real(uv[0]), v = real(uv[1]), gap = real(anchor->at("gap_mm"));
      require(u >= 0 && v >= 0 && u + v <= 1 && gap + pair.initial_gap_offset_mm < 0);
      const auto face = index(*anchor, "master_face", contact->surfaces[pair.master].facets.size());
      point.anchor = Anchor{{u, v}, gap, face};
    } else {
      require(point.slip.elastic_slip_mm == contact_search::TangentialVector{});
    }
    require(history.emplace(SampleKey{interface, slave_face, id.get<std::size_t>()}, point).second);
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

struct NormalProjection {
  contact_search::ContactSampleId id;
  std::array<double, 2> uv;
  double gap_mm;
  int edge;
};

struct Evaluation {
  mfem::Vector residual;
  contact_search::NormalContactState<6> normal;
  std::vector<NormalProjection> friction_branch;
  History trial;
  json interfaces;
  std::size_t active_points = 0;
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
  SampleKey key;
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
  for (const auto &pair : contact.pairs)
    if (pair.initial_gap_offset_mm != 0)
      throw std::runtime_error("CUDA Tet10 normal contact requires zero initial gap offset");
}

// A Krylov direction differentiates the active branch of the current
// Newton iterate. Keep the selected master face, update the projection
// locally, and search all faces again on the next residual evaluation.
template <typename Visit>
void visit_friction_branch(const job_reader::SurfaceContact &contact, const Positions &positions,
                           const std::vector<NormalProjection> &branch, const Visit &visit) {
  using namespace contact_search;
  using namespace contact_search::detail;
  const auto &rule = tri6::surface_rule();
  for (const auto &active : branch) {
    const auto &id = active.id;
    const auto &pair = contact.pairs[id.interface];
    const auto &slave = contact.surfaces[pair.slave].facets[id.slave_face];
    const auto &master = contact.surfaces[pair.master].facets[id.master_face];
    const auto &origin = positions[slave.nodes[0]];
    const auto slave_nodes = local_tri6(slave, positions, origin);
    const auto nodes = local_tri6(master, positions, origin);
    const auto &p = rule.IntPoint(static_cast<int>(id.quadrature));
    const auto geometry = tri6::evaluate_surface(slave_nodes, p.x, p.y);
    const Tri6QuadraturePoint q{sample(slave_nodes, {p.x, p.y}, geometry),
                                p.weight * geometry.area_scale};
    const auto base = tri6::evaluate_surface(nodes, 0, 0);
    const auto first = tri6::evaluate_surface(nodes, 1, 0);
    const auto second = tri6::evaluate_surface(nodes, 0, 1);
    const auto uu = subtract(first.tangent_u, base.tangent_u);
    const auto uv = subtract(first.tangent_v, base.tangent_v);
    const auto vv = subtract(second.tangent_v, base.tangent_v);
    auto point = active.uv;
    for (int iter = 0;; ++iter) {
      const auto g = tri6::evaluate_surface(nodes, point[0], point[1]);
      const auto surface = sample(nodes, point, g);
      const auto offset = subtract(q.surface.point, surface.point);
      const double gu = dot3(offset, g.tangent_u), gv = dot3(offset, g.tangent_v);
      if (std::hypot(gu, gv) <= 1e-13 * g.area_scale) {
        const double gap = dot3(offset, surface.normal);
        if (gap + pair.initial_gap_offset_mm < 0)
          visit(id, slave, master, q, Tri6Projection{surface, gap, std::sqrt(dot3(offset, offset))},
                pair);
        break;
      }
      const double a = dot3(g.tangent_u, g.tangent_u) - dot3(offset, uu);
      const double b = dot3(g.tangent_u, g.tangent_v) - dot3(offset, uv);
      const double c = dot3(g.tangent_v, g.tangent_v) - dot3(offset, vv);
      const double det = a * c - b * b;
      if (!(a > 0 && det > 0) || iter >= 8)
        throw std::runtime_error("Tet10 friction projection tangent did not converge");
      point[0] += (c * gu - b * gv) / det;
      point[1] += (a * gv - b * gu) / det;
    }
  }
}

inline Evaluation evaluate(const job_reader::SurfaceContact &contact, const Positions &positions,
                           const History &history, EvaluationMode mode,
                           NormalAssembly *normal = nullptr, CoulombAssembly *coulomb = nullptr,
                           const std::vector<NormalProjection> *branch = nullptr) {
  using namespace contact_search;
  using namespace contact_search::detail;
  const bool full = mode == EvaluationMode::full;
  Evaluation result{mfem::Vector(static_cast<int>(3 * positions.size())),
                    {positions.size(), {}},
                    {},
                    {},
                    json::array()};
  std::vector<WidePosition> residual(positions.size());
  std::vector<NormalProjection> projections;
  std::vector<FrictionSample> friction_samples;
  // Integrate each interface separately. A body (or a node) may take part
  // in several pairs, so summing its final nodal residual mixes reactions.
  struct Totals {
    Position force{}, tangential{};
    double pressure = 0, penetration = 0, slip = 0;
    std::size_t active = 0;
  };
  std::vector<Totals> totals(contact.pairs.size());
  const auto scatter_friction = [&](const FrictionSample &point, const TangentialHistory &trial,
                                    const TangentialVector &local, double scale) {
    const auto &pair = contact.pairs[point.key.interface];
    const auto &slave = contact.surfaces[pair.slave].facets[point.key.slave_face];
    const auto &master = contact.surfaces[pair.master].facets[point.anchor.master_face];
    const auto force = friction_to_global(point.frame, local);
    scatter_penalty<6>(residual, slave, master, point.slave_shape, point.master_shape, force,
                       -scale);
    if (full) {
      result.trial.insert_or_assign(point.key, PointHistory{point.anchor, trial});
      auto &sum = totals[point.key.interface];
      for (int d = 0; d < 3; ++d) {
        sum.force[d] += scale * force[d];
        sum.tangential[d] += scale * force[d];
      }
    }
  };
  if (full)
    for (const auto &[id, point] : history)
      if (point.slip.accumulated_slip_mm > 0)
        result.trial.emplace(id, PointHistory{std::nullopt, {{}, point.slip.accumulated_slip_mm}});
  const auto process = [&](ContactSampleId id, const auto &slave, const auto &master, const auto &q,
                           const auto &projection, const auto &law) {
    const auto gap = projection.gap_mm + law.initial_gap_offset_mm;
    const auto pressure = -law.penalty_N_per_mm3 * gap;
    if (full) {
      ++result.active_points;
      auto &sum = totals[id.interface];
      ++sum.active;
      sum.penetration = std::max(sum.penetration, -gap);
      sum.pressure = std::max(sum.pressure, pressure);
      for (int d = 0; d < 3; ++d)
        sum.force[d] += pressure * q.area_weight_mm2 * projection.surface.normal[d];
      if (normal) {
        projections.push_back(
            {id, projection.surface.uv, projection.gap_mm, projection.shared_edge});
      } else {
        scatter_penalty<6>(residual, slave, master, q.surface.shape, projection.surface.shape,
                           projection.surface.normal, -pressure * q.area_weight_mm2);
        result.normal.active.push_back(
            curved_normal_sample(id, slave, master, positions, q, projection, law));
      }
    }
    if (!law.friction)
      return;
    if (full)
      result.friction_branch.push_back(
          {id, projection.surface.uv, projection.gap_mm, projection.shared_edge});
    const SampleKey key{id.interface, id.slave_face, id.quadrature};
    const auto master_nodes = local_tri6(master, positions, positions[slave.nodes[0]]);
    const auto &uv = projection.surface.uv;
    const auto geometry = tri6::evaluate_surface(master_nodes, uv[0], uv[1]);
    const auto frame = make_friction_frame(geometry.tangent_u, geometry.tangent_v);
    TangentialHistory slip{};
    TangentialVector increment{};
    if (const auto old = history.find(key); old != history.end()) {
      slip = old->second.slip;
      if (const auto &anchor = old->second.anchor) {
        const auto &prior_face = contact.surfaces[law.master].facets[anchor->master_face];
        const auto prior_nodes = local_tri6(prior_face, positions, positions[slave.nodes[0]]);
        const auto prior = tri6::evaluate_surface(prior_nodes, anchor->uv[0], anchor->uv[1]);
        const auto prior_frame = make_friction_frame(prior.tangent_u, prior.tangent_v);
        slip = transport_tangential_history(slip, prior_frame, frame);
        auto relative = subtract(q.surface.point, sample(prior_nodes, anchor->uv, prior).point);
        for (int d = 0; d < 3; ++d)
          relative[d] -= anchor->gap_mm * prior_frame.normal[d];
        increment = friction_to_local(frame, relative);
      }
    }
    const FrictionSample point{key,
                               {uv, projection.gap_mm, id.master_face},
                               frame,
                               q.surface.shape,
                               projection.surface.shape,
                               slip,
                               increment,
                               q.area_weight_mm2,
                               gap,
                               law.penalty_N_per_mm3,
                               law.friction->tangential_stiffness_MPa_per_mm,
                               law.friction->coefficient};
    if (coulomb) {
      friction_samples.push_back(point);
    } else {
      const auto trial =
          update_coulomb(slip, increment, pressure, point.coefficient, point.stiffness);
      scatter_friction(point, trial.history, trial.slave_traction_MPa, point.area_mm2);
    }
  };
  if (branch)
    visit_friction_branch(contact, positions, *branch, process);
  else
    visit_curved_contact(contact, positions, process);
  if (!friction_samples.empty()) {
    const auto trial = coulomb->run(friction_samples);
    switch (mode) {
    case EvaluationMode::full:
      ++coulomb->residual_batches;
      break;
    case EvaluationMode::tangent_plus:
      ++coulomb->tangent_plus_batches;
      break;
    case EvaluationMode::tangent_minus:
      ++coulomb->tangent_minus_batches;
      break;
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
    for (const auto &[key, point] : result.trial)
      totals[key.interface].slip =
          std::max(totals[key.interface].slip, point.slip.accumulated_slip_mm);
    for (std::size_t i = 0; i < totals.size(); ++i) {
      const auto &sum = totals[i];
      const auto &pair = contact.pairs[i];
      auto master_force = sum.force;
      for (double &component : master_force)
        component = -component;
      json report = {{"id", pair.id},
                     {"active_points", sum.active},
                     {"max_penetration_mm", sum.penetration},
                     {"min_gap_mm", sum.active ? json(-sum.penetration) : json(nullptr)},
                     {"max_pressure_MPa", sum.pressure},
                     {"slave_force_N", sum.force},
                     {"master_force_N", master_force}};
      if (pair.friction) {
        report["max_slip_mm"] = sum.slip;
        report["tangential_slave_force_N"] = sum.tangential;
      }
      result.interfaces.push_back(std::move(report));
    }
  }
  return result;
}

class Tangent final : public mfem::Operator {
public:
  Tangent(const job_reader::SurfaceContact &contact, const Positions &positions,
          const History &history, const Evaluation &evaluation, const std::map<int, double> &fixed,
          std::size_t &normal_actions, std::size_t &coulomb_actions,
          NormalAssembly *normal_assembly, CoulombAssembly *coulomb_assembly)
      : Operator(static_cast<int>(3 * positions.size())), contact_(contact), positions_(positions),
        history_(history), normal_(evaluation.normal), branch_(evaluation.friction_branch),
        fixed_(fixed), normal_actions_(normal_actions), coulomb_actions_(coulomb_actions),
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
    const auto normal =
        normal_assembly_ ? normal_assembly_->apply(&direction)
                         : contact_search::apply_normal_contact_tangent(normal_, direction, true);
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
    if (!branch_.empty() && norm > 0) {
      const double step = 1e-6 / norm;
      auto plus = positions_, minus = positions_;
      for (std::size_t i = 0; i < direction.size(); ++i)
        for (int d = 0; d < 3; ++d) {
          plus[i][d] += step * direction[i][d];
          minus[i][d] -= step * direction[i][d];
        }
      auto difference = evaluate(contact_, plus, history_, EvaluationMode::tangent_plus, nullptr,
                                 coulomb_assembly_, &branch_)
                            .residual;
      difference -= evaluate(contact_, minus, history_, EvaluationMode::tangent_minus, nullptr,
                             coulomb_assembly_, &branch_)
                        .residual;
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
  const std::vector<NormalProjection> &branch_;
  const std::map<int, double> &fixed_;
  std::size_t &normal_actions_, &coulomb_actions_;
  NormalAssembly *normal_assembly_;
  CoulombAssembly *coulomb_assembly_;
};
} // namespace tet10::curved_contact
