// SPDX-License-Identifier: MIT
#pragma once

#include "contact_normal_cuda.cuh"
#include "tet10_curved_contact.hpp"

namespace tet10::curved_contact {

namespace gpu = contact_search::device;

class CudaNormalAssembly final : public NormalAssembly {
public:
  CudaNormalAssembly(const job_reader::SurfaceContact &contact, int node_count)
      : positions_(node_count), direction_(node_count), output_(node_count) {
    validate_cuda_normal(contact);
    const auto &pair = contact.pairs.front();
    auto *facets = facets_.HostWrite();
    const std::size_t surfaces[] = {pair.slave, pair.master};
    for (int i = 0; i < 2; ++i) {
      const auto &nodes = contact.surfaces[surfaces[i]].facets.front().nodes;
      auto &facet = facets[i];
      facet.count = 6;
      std::copy(nodes.begin(), nodes.end(), facet.nodes);
    }
    penalty_ = pair.penalty_N_per_mm3;
    const auto &rule = tri6::surface_rule();
    rule_.SetSize(rule.GetNPoints());
    auto *points = rule_.HostWrite();
    for (int q = 0; q < rule_.Size(); ++q) {
      const auto &point = rule.IntPoint(q);
      points[q] = {{point.x, point.y}, point.weight};
    }
    active_.New(rule_.Size());
  }

  CudaNormalAssembly(const CudaNormalAssembly &) = delete;
  CudaNormalAssembly &operator=(const CudaNormalAssembly &) = delete;
  ~CudaNormalAssembly() override { active_.Delete(); }

  void update(const Positions &positions, const std::vector<NormalProjection> &active) override {
    pack(positions, positions_);
    auto *slots = mfem::HostWrite(active_, rule_.Size());
    std::fill_n(slots, rule_.Size(), gpu::ActiveContact{});
    for (const auto &sample : active) {
      if (sample.slot >= static_cast<std::size_t>(rule_.Size()) || slots[sample.slot].master != gpu::inactive_master)
        throw std::runtime_error("Invalid or duplicate CUDA Tet10 normal contact sample slot");
      // Host projection chooses the sole master facet. Inactive rule slots
      // remain empty, so the device operator uses the original quadrature ID.
      slots[sample.slot] = {0, {sample.uv[0], sample.uv[1]}, sample.gap_mm};
    }
  }

  Positions apply(const Positions *direction) override {
    const gpu::Point *vector = nullptr;
    if (direction) {
      pack(*direction, direction_);
      vector = direction_.Read();
    }
    const gpu::NormalContactBatch batch{positions_.Read(), static_cast<gpu::Index>(positions_.Size()),
                                        facets_.Read(), 2, {0, 1, 1, 1, 0}, 0,
                                        rule_.Read(), static_cast<gpu::Index>(rule_.Size()), penalty_};
    status_.HostWrite()[0] = 0;
    auto *output = output_.Write();
    check(cudaMemsetAsync(output, 0, output_.Size() * sizeof(gpu::Point)), "clear output");
    check(gpu::apply_normal_contact(batch, mfem::Read(active_, rule_.Size()), vector, output,
                                    status_.ReadWrite()), direction ? "tangent launch" : "residual launch");
    check(cudaStreamSynchronize(nullptr), "synchronize");
    if (status_.HostRead()[0] != 0)
      throw std::runtime_error("CUDA Tet10 normal contact rejected a surface Jacobian or projection tangent");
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
      throw std::runtime_error(std::string("CUDA Tet10 normal contact ") + stage + ": " + cudaGetErrorString(code));
  }

  mfem::Array<gpu::Point> positions_, direction_, output_;
  mfem::Array<gpu::Facet> facets_{2};
  mfem::Array<gpu::ContactRulePoint> rule_;
  mfem::Memory<gpu::ActiveContact> active_;
  mfem::Array<int> status_{1};
  double penalty_;
};

} // namespace tet10::curved_contact
