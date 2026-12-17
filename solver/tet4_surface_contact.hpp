// SPDX-License-Identifier: MIT
#pragma once

#include "tet4_contact_friction.hpp"

#include <mfem.hpp>

#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
#include "tet4_contact_cuda.cuh"
#endif

class Tet4SurfaceContact {
public:
  static constexpr bool cuda_batch_compiled =
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
      true;
#else
      false;
#endif

  Tet4SurfaceContact(const job_reader::Job &job, bool cuda) : contact_(job.surface_contact), cuda_(cuda) {
    if (!contact_)
      return;
    friction_ = tet4_friction::enabled(contact_);
    const auto positions = job.input.at("nodes").get<std::vector<contact_search::Position>>();
    for (auto &surface : contact_->surfaces)
      for (auto &face : surface.facets) {
        using namespace contact_search::detail;
        const auto frame = contact_frame(face, positions);
        const auto opposite = job.elements[face.element].nodes[face.face].get<std::size_t>();
        const auto side = dot(difference(wide(positions[opposite]), frame.origin), frame.normal);
        if (side == 0)
          throw std::runtime_error("degenerate Tet4 contact owner");
        if (side > 0)
          std::swap(face.nodes[1], face.nodes[2]);
      }
  }

  bool enabled() const { return contact_.has_value(); }
  bool friction_enabled() const { return friction_; }
  void invalidate() const { cache_.reset(); }

  job_reader::json stage_backends() const {
    const auto coulomb_backend = [this](std::size_t points) {
      return points == 0 ? "not_run" : cuda_ ? "cuda" : "cpu";
    };
    return {{"candidate_search", "cpu"}, {"facet_projection", "cpu"}, {"normal_residual", "cpu"},
            {"anchor_transport", residual_points_ || tangent_points_ ? "cpu" : "not_run"},
            {"coulomb_residual", coulomb_backend(residual_points_)},
            {"coulomb_tangent_samples", coulomb_backend(tangent_points_)},
            {"residual_scatter", "cpu"}, {"normal_tangent", normal_tangent_ ? "cpu" : "not_run"},
            {"tangential_difference", friction_tangent_ ? "cpu" : "not_run"},
            {"history_commit", history_committed_ ? "cpu" : "not_run"}};
  }

  job_reader::json cuda_batches() const {
    return {{"residual", residual_batches_}, {"tangent_samples", tangent_batches_}};
  }

  // Successful subincrements advance history for the next subincrement.
  // A failed or cancelled scheduled increment discards all of those advances.
  class Increment {
  public:
    explicit Increment(Tet4SurfaceContact &contact) : contact_(contact), previous_(contact.history_) {}
    Increment(const Increment &) = delete;
    Increment &operator=(const Increment &) = delete;
    ~Increment() {
      if (!accepted_) {
        contact_.history_.swap(previous_);
        contact_.invalidate();
      }
    }
    void accept() { accepted_ = true; }

  private:
    Tet4SurfaceContact &contact_;
    tet4_friction::History previous_;
    bool accepted_ = false;
  };

  void accept_subincrement(const mfem::Vector &coords, const mfem::Vector &u) {
    if (friction_) {
      cache(coords, u);
      history_ = std::move(cache_->history);
      history_committed_ = true;
      invalidate();
    }
  }

  job_reader::json checkpoint_state() const { return tet4_friction::save(history_); }

  void restore_checkpoint(const job_reader::json &snapshot) {
    history_ = tet4_friction::restore_checkpoint(snapshot, contact_);
    invalidate();
  }

  void residual(const mfem::Vector &coords, const mfem::Vector &u, mfem::Vector &output) const {
    if (enabled())
      add(cache(coords, u).residual, output);
  }

  void tangent(const mfem::Vector &coords, const mfem::Vector &u, const mfem::Vector &direction,
               const mfem::Array<int> &fixed, mfem::Vector &output) const {
    if (!enabled())
      return;
    Positions free_direction(direction.Size() / 3);
    const auto *x = direction.HostRead();
    const auto *mask = fixed.HostRead();
    for (std::size_t i = 0; i < free_direction.size(); ++i)
      for (int d = 0; d < 3; ++d)
        free_direction[i][d] = mask[3 * i + d] ? 0.0 : x[3 * i + d];
    add(contact_search::apply_normal_contact_tangent(cache(coords, u).state, free_direction, true), output);
    normal_tangent_ = true;
    if (friction_)
      add(frictional_tangent(coords, u, free_direction), output);
  }

  const job_reader::json &interfaces(const mfem::Vector &coords, const mfem::Vector &u) const {
    return cache(coords, u).interfaces;
  }

private:
  using Positions = std::vector<contact_search::Position>;
  using json = job_reader::json;
  struct Cache {
    contact_search::NormalContactState<3> state;
    Positions residual;
    json interfaces;
    tet4_friction::History history;
  };
  struct InterfaceResult {
    std::size_t active = 0;
    std::optional<long double> min_gap;
    long double penetration = 0, pressure = 0;
    double max_slip_mm = 0;
    contact_search::detail::WidePosition slave_force{};
  };

  static void add(const Positions &values, mfem::Vector &output) {
    auto *r = output.HostReadWrite();
    for (std::size_t i = 0; i < values.size(); ++i)
      for (int d = 0; d < 3; ++d)
        r[3 * i + d] += values[i][d];
  }

  static Positions current_positions(const mfem::Vector &coords, const mfem::Vector &u) {
    Positions positions(u.Size() / 3);
    const auto *x = coords.HostRead(), *displacement = u.HostRead();
    for (std::size_t i = 0; i < positions.size(); ++i)
      for (int d = 0; d < 3; ++d)
        positions[i][d] = x[3 * i + d] + displacement[3 * i + d];
    return positions;
  }

  Positions frictional_tangent(const mfem::Vector &coords, const mfem::Vector &u,
                               const Positions &direction) const {
    // Directional difference of the tangential force with frozen committed
    // history. The normal tangent is applied analytically.
    double scale = 0;
    for (const auto &node : direction)
      for (const auto value : node)
        scale = std::max(scale, std::abs(value));
    if (scale == 0)
      return Positions(direction.size());
    friction_tangent_ = true;
    constexpr double step_mm = 1e-6;
    const double step = step_mm / scale;
    auto plus = current_positions(coords, u), minus = plus;
    for (std::size_t i = 0; i < direction.size(); ++i)
      for (int d = 0; d < 3; ++d) {
        plus[i][d] += step * direction[i][d];
        minus[i][d] -= step * direction[i][d];
      }
    auto positive = evaluate(plus, false).residual;
    const auto negative = evaluate(minus, false).residual;
    for (std::size_t i = 0; i < positive.size(); ++i)
      for (int d = 0; d < 3; ++d)
        positive[i][d] = (positive[i][d] - negative[i][d]) / (2 * step);
    return positive;
  }

  const Cache &cache(const mfem::Vector &coords, const mfem::Vector &u) const {
    if (!cache_)
      cache_.emplace(evaluate(current_positions(coords, u), true));
    return *cache_;
  }

  Cache evaluate(const Positions &positions, bool full) const {
    using namespace contact_search;
    using namespace contact_search::detail;
    Cache next{{positions.size(), {}}, {}, json::array(), {}};
    std::vector<WidePosition> residual(positions.size());
    std::vector<InterfaceResult> summaries(full ? contact_->pairs.size() : 0);
    const auto scatter_friction = [&](const tet4_friction::Sample &key, const auto &slave,
                                      const auto &master, const auto &shape, const auto &master_shape,
                                      const tet4_friction::Force &friction) {
      scatter_penalty<3>(residual, slave, master, shape, master_shape, friction.slave_N, -1);
      if (full) {
        for (int d = 0; d < 3; ++d)
          summaries[key[0]].slave_force[d] += friction.slave_N[d];
        next.history.insert_or_assign(key, friction.point);
      }
    };
    auto &points = full ? residual_points_ : tangent_points_;
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    struct Pending {
      tet4_friction::Sample key;
      tet4_friction::Anchor anchor;
      const job_reader::ContactFacet *slave, *master;
      WidePosition shape, master_shape;
      tet4_friction::Prepared prepared;
      contact_search::device::FrictionInput input;
    };
    std::vector<Pending> pending;
#endif
    if (full)
      for (const auto &[id, point] : history_)
        if (point.slip.accumulated_slip_mm > 0)
          next.history.emplace(id, tet4_friction::Point{std::nullopt, {{}, point.slip.accumulated_slip_mm}});
    visit_linear_contact(*contact_, positions,
        [&](ContactSampleId id, const auto &slave, const auto &master, const auto &shape,
            const auto &master_shape, const auto &normal, auto gap, auto area, const auto &pair) {
          if (!full && !pair.friction)
            return;
          const auto effective = gap + pair.initial_gap_offset_mm;
          if (full) {
            auto &min_gap = summaries[id.interface].min_gap;
            if (!min_gap || effective < *min_gap)
              min_gap = effective;
          }
          if (effective >= 0)
            return;
          const auto pressure = -pair.penalty_N_per_mm3 * effective;
          if (full) {
            auto &summary = summaries[id.interface];
            ++summary.active;
            summary.penetration = std::max(summary.penetration, -effective);
            summary.pressure = std::max(summary.pressure, pressure);
            for (int d = 0; d < 3; ++d)
              summary.slave_force[d] += pressure * area * normal[d];
            scatter_penalty<3>(residual, slave, master, shape, master_shape, normal, -pressure * area);
            next.state.active.push_back(linear_contact_sample(id, slave, master, positions, shape,
                                                             master_shape, gap, area, pair));
          }
          if (pair.friction) {
            const tet4_friction::Sample key{id.interface, id.slave_face, id.quadrature};
            const auto old = history_.find(key);
            const tet4_friction::Anchor anchor{id.master_face,
                {double(master_shape[0]), double(master_shape[1]), double(master_shape[2])}, double(gap)};
            const auto prepared = tet4_friction::prepare(
                old == history_.end() ? tet4_friction::Point{} : old->second, anchor, slave, shape,
                contact_->surfaces[pair.master], positions);
            const auto &law = *pair.friction;
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
            if (cuda_) {
              pending.push_back({key, anchor, &slave, &master, {shape[0], shape[1], shape[2]}, master_shape,
                  prepared, {{double(area), pair.penalty_N_per_mm3, law.tangential_stiffness_MPa_per_mm,
                              law.coefficient}, double(effective), {prepared.increment[0], prepared.increment[1]}}});
              return;
            }
#endif
            scatter_friction(key, slave, master, shape, master_shape,
                             tet4_friction::evaluate(prepared, anchor, law, double(pressure), double(area)));
            ++points;
          }
        });
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    if (!pending.empty()) {
      const auto result = batch_.run(pending.size(), [&](int i, auto &input, auto &committed) {
        input = pending[i].input;
        const auto &slip = pending[i].prepared.slip;
        committed = {{slip.elastic_slip_mm[0], slip.elastic_slip_mm[1]}, slip.accumulated_slip_mm};
      });
      for (std::size_t i = 0; i < pending.size(); ++i) {
        const auto &sample = pending[i];
        const auto &slip = result.history[i];
        const auto &force = result.forces[i].slave_force_N.xyz;
        scatter_friction(sample.key, *sample.slave, *sample.master, sample.shape, sample.master_shape,
            {{sample.anchor, {{slip.elastic_slip_mm[0], slip.elastic_slip_mm[1]}, slip.accumulated_slip_mm}},
             friction_to_global(sample.prepared.chart, {force[1], force[2]})});
      }
      points += pending.size();
      ++(full ? residual_batches_ : tangent_batches_);
    }
#endif
    next.residual = checked_penalty_residual(residual);
    if (!full)
      return next;
    for (const auto &[id, point] : next.history)
      summaries[id[0]].max_slip_mm = std::max(summaries[id[0]].max_slip_mm, point.slip.accumulated_slip_mm);
    for (std::size_t i = 0; i < summaries.size(); ++i) {
      const auto &s = summaries[i];
      next.interfaces.push_back({{"id", contact_->pairs[i].id}, {"active_points", s.active},
                                 {"min_gap_mm", s.min_gap ? json(*s.min_gap) : json(nullptr)},
                                 {"max_penetration_mm", s.penetration}, {"max_pressure_MPa", s.pressure},
                                 {"slave_force_N", s.slave_force},
                                 {"master_force_N", {-s.slave_force[0], -s.slave_force[1], -s.slave_force[2]}}});
      if (contact_->pairs[i].friction)
        next.interfaces.back()["max_slip_mm"] = s.max_slip_mm;
    }
    return next;
  }

  std::optional<job_reader::SurfaceContact> contact_;
  bool cuda_;
  bool friction_ = false;
  tet4_friction::History history_;
  mutable std::optional<Cache> cache_;
  mutable bool normal_tangent_ = false, friction_tangent_ = false;
  bool history_committed_ = false;
  mutable std::size_t residual_points_ = 0, tangent_points_ = 0, residual_batches_ = 0, tangent_batches_ = 0;
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  mutable tet4_friction::CoulombBatch batch_;
#endif
};
