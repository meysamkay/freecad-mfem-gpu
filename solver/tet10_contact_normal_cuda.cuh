// SPDX-License-Identifier: MIT
#pragma once

#include "contact_normal_cuda.cuh"
#include "tet10_curved_contact.hpp"

#include <limits>

namespace tet10::curved_contact {

namespace gpu = contact_search::device;

class CudaNormalAssembly final : public NormalAssembly {
public:
  CudaNormalAssembly(const job_reader::SurfaceContact &contact, int node_count)
      : positions_(node_count), direction_(node_count), output_(node_count) {
    validate_cuda_normal(contact);
    std::vector<gpu::Index> offsets;
    std::vector<gpu::Facet> packed;
    for (const auto &surface : contact.surfaces) {
      if (surface.facets.size() > std::numeric_limits<int>::max() - packed.size())
        throw std::runtime_error("Too many CUDA Tet10 contact facets");
      offsets.push_back(static_cast<gpu::Index>(packed.size()));
      for (const auto &source : surface.facets) {
        gpu::Facet facet{};
        facet.count = 6;
        if (source.nodes.size() != 6)
          throw std::runtime_error("CUDA Tet10 contact requires Tri6 facets");
        std::copy(source.nodes.begin(), source.nodes.end(), facet.nodes);
        packed.push_back(facet);
      }
    }
    facets_.SetSize(static_cast<int>(packed.size()));
    std::copy(packed.begin(), packed.end(), facets_.HostWrite());
    const auto &rule = tri6::surface_rule();
    rule_.SetSize(rule.GetNPoints());
    auto *points = rule_.HostWrite();
    for (int q = 0; q < rule_.Size(); ++q) {
      const auto &point = rule.IntPoint(q);
      points[q] = {{point.x, point.y}, point.weight};
    }
    for (const auto &pair : contact.pairs) {
      const auto slave_count = contact.surfaces[pair.slave].facets.size();
      const auto master_count = contact.surfaces[pair.master].facets.size();
      const auto count = slave_count * rule_.Size();
      if (count > static_cast<std::size_t>(std::numeric_limits<int>::max() - slot_count_))
        throw std::runtime_error("Too many CUDA Tet10 contact samples");
      const gpu::Interface range{offsets[pair.slave], static_cast<gpu::Index>(slave_count),
                                 offsets[pair.master], static_cast<gpu::Index>(master_count),
                                 pair.search_distance_mm};
      groups_.push_back({range, slot_count_, pair.penalty_N_per_mm3});
      slot_count_ += static_cast<int>(count);
    }
    active_.New(slot_count_);
  }

  CudaNormalAssembly(const CudaNormalAssembly &) = delete;
  CudaNormalAssembly &operator=(const CudaNormalAssembly &) = delete;
  ~CudaNormalAssembly() override { active_.Delete(); }

  void update(const Positions &positions, const std::vector<NormalProjection> &active) override {
    pack(positions, positions_);
    auto *slots = mfem::HostWrite(active_, slot_count_);
    std::fill_n(slots, slot_count_, gpu::ActiveContact{});
    for (const auto &sample : active) {
      const auto &id = sample.id;
      const auto &group = groups_.at(id.interface);
      if (id.slave_face >= group.range.slave_count || id.master_face >= group.range.master_count ||
          id.quadrature >= static_cast<std::size_t>(rule_.Size()))
        throw std::runtime_error("Invalid CUDA Tet10 normal contact sample index");
      auto &slot = slots[group.offset + id.slave_face * rule_.Size() + id.quadrature];
      if (slot.master != gpu::inactive_master)
        throw std::runtime_error("Duplicate CUDA Tet10 normal contact sample");
      slot = {static_cast<gpu::Index>(id.master_face),
              {sample.uv[0], sample.uv[1]},
              sample.gap_mm,
              sample.edge};
    }
  }

  Positions apply(const Positions *direction) override {
    const gpu::Point *vector = nullptr;
    if (direction) {
      pack(*direction, direction_);
      vector = direction_.Read();
    }
    status_.HostWrite()[0] = 0;
    auto *output = output_.Write();
    check(cudaMemsetAsync(output, 0, output_.Size() * sizeof(gpu::Point)), "clear output");
    const auto *active = mfem::Read(active_, slot_count_);
    for (gpu::Index i = 0; i < groups_.size(); ++i) {
      const auto &group = groups_[i];
      const gpu::NormalContactBatch batch{
          positions_.Read(), static_cast<gpu::Index>(positions_.Size()),
          facets_.Read(),    static_cast<gpu::Index>(facets_.Size()),
          group.range,       i,
          rule_.Read(),      static_cast<gpu::Index>(rule_.Size()),
          group.penalty,     true};
      check(gpu::apply_normal_contact(batch, active + group.offset, vector, output,
                                      status_.ReadWrite()),
            direction ? "tangent launch" : "residual launch");
    }
    check(cudaStreamSynchronize(nullptr), "synchronize");
    if (status_.HostRead()[0] != 0)
      throw std::runtime_error(
          "CUDA Tet10 normal contact rejected a surface Jacobian or projection tangent");
    const auto *values = output_.HostRead();
    Positions result(output_.Size());
    for (int i = 0; i < output_.Size(); ++i)
      std::copy_n(values[i].xyz, 3, result[i].begin());
    return result;
  }

private:
  static void pack(const Positions &source, mfem::Array<gpu::Point> &target) {
    if (source.size() != static_cast<std::size_t>(target.Size()))
      throw std::runtime_error("CUDA Tet10 normal contact vector size does not match the mesh");
    auto *points = target.HostWrite();
    for (int i = 0; i < target.Size(); ++i)
      std::copy_n(source[i].begin(), 3, points[i].xyz);
  }

  static void check(cudaError_t code, const char *stage) {
    if (code != cudaSuccess)
      throw std::runtime_error(std::string("CUDA Tet10 normal contact ") + stage + ": " +
                               cudaGetErrorString(code));
  }

  mfem::Array<gpu::Point> positions_, direction_, output_;
  mfem::Array<gpu::Facet> facets_;
  mfem::Array<gpu::ContactRulePoint> rule_;
  mfem::Memory<gpu::ActiveContact> active_;
  mfem::Array<int> status_{1};
  struct Group {
    gpu::Interface range;
    int offset;
    double penalty;
  };
  std::vector<Group> groups_;
  int slot_count_ = 0;
};

} // namespace tet10::curved_contact
