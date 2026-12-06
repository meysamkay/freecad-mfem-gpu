// SPDX-License-Identifier: MIT
#pragma once

#include "distributed_tet4.hpp"

#ifdef __CUDACC__
#include <cuda_runtime.h>
#define MFG_HALO_HD __host__ __device__
#else
#define MFG_HALO_HD
#endif

#include <limits>
#include <memory>
#include <string>
#include <unordered_map>

namespace distributed_tet4 {

enum class Backend { cpu, cuda };

struct HaloWork {
  int forward_values, reverse_values, device_kernel_launches;
};

namespace halo_detail {

inline void mpi_check(int status) {
  if (status != MPI_SUCCESS)
    throw std::runtime_error("Tet4 halo MPI exchange failed");
}

#ifdef __CUDACC__
inline void cuda_check(cudaError_t status, const char *operation) {
  if (status != cudaSuccess)
    throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}
#endif

template <typename T> class Buffer {
  struct Release {
    void operator()(T *pointer) const {
#ifdef __CUDACC__
      cudaFree(pointer);
#else
      (void)pointer;
#endif
    }
  };

public:
  Buffer(int count, Backend backend) : host(count) {
    if (backend == Backend::cuda) {
#ifdef __CUDACC__
      if (count == 0)
        return;
      T *pointer = nullptr;
      cuda_check(cudaMalloc(&pointer, bytes()), "Tet4 halo cudaMalloc");
      allocation_.reset(pointer);
      cudaPointerAttributes attributes{};
      cuda_check(cudaPointerGetAttributes(&attributes, pointer), "Tet4 halo pointer query");
      if (attributes.type != cudaMemoryTypeDevice)
        throw std::runtime_error("Tet4 halo buffer is not CUDA device storage");
#else
      throw std::invalid_argument("Tet4 halo executable was built without CUDA");
#endif
    }
  }

  T *data() { return allocation_ ? allocation_.get() : host.data(); }
  const T *data() const { return allocation_ ? allocation_.get() : host.data(); }

  void upload() {
#ifdef __CUDACC__
    if (allocation_)
      cuda_check(cudaMemcpy(data(), host.data(), bytes(), cudaMemcpyHostToDevice),
                 "Tet4 halo upload");
#endif
  }

  void download() {
#ifdef __CUDACC__
    if (allocation_)
      cuda_check(cudaMemcpy(host.data(), data(), bytes(), cudaMemcpyDeviceToHost),
                 "Tet4 halo download");
#endif
  }

  std::vector<T> host;

private:
  std::size_t bytes() const { return host.size() * sizeof(T); }
  std::unique_ptr<T, Release> allocation_;
};

#ifdef __CUDACC__
template <typename F> __global__ void kernel(int n, F body) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    body(i);
}
#endif

template <typename F> void loop(Backend backend, int n, int &launches, F body) {
  if (n == 0)
    return;
#ifdef __CUDACC__
  if (backend == Backend::cuda) {
    kernel<<<1 + (n - 1) / 128, 128>>>(n, body);
    cuda_check(cudaGetLastError(), "Tet4 halo kernel launch");
    ++launches;
    return;
  }
#else
  (void)backend;
  (void)launches;
#endif
  for (int i = 0; i < n; ++i)
    body(i);
}

inline void pack(Backend backend, int &launches, const Buffer<double> &input,
                 const Buffer<int> &slots, Buffer<double> &packed) {
  const auto *x = input.data();
  const auto *rows = slots.data();
  auto *send = packed.data();
  loop(backend, packed.host.size(), launches,
       [=] MFG_HALO_HD(int i) { send[i] = x[3 * rows[i / 3] + i % 3]; });
  packed.download();
}

MFG_HALO_HD inline void add(double *target, double value) {
#ifdef __CUDA_ARCH__
  atomicAdd(target, value);
#else
  *target += value;
#endif
}

struct Message {
  std::vector<int> counts, offsets; // Counts and offsets are in vertices initially.
  std::vector<int> rows;

  int set_offsets() {
    int total = 0;
    offsets.resize(counts.size());
    for (std::size_t i = 0; i < counts.size(); ++i) {
      if (counts[i] > std::numeric_limits<int>::max() / 3 - total)
        throw std::length_error("Tet4 halo exceeds MPI count range");
      offsets[i] = total;
      total += counts[i];
    }
    return total;
  }

  void use_components() {
    for (auto &count : counts)
      count *= 3;
    for (auto &offset : offsets)
      offset *= 3;
  }
};

class Plan {
public:
  Plan(MPI_Comm comm, const std::vector<Vertex> &vertices) : comm_(comm) {
    int rank = 0, ranks = 0;
    mpi_check(MPI_Comm_rank(comm_, &rank));
    mpi_check(MPI_Comm_size(comm_, &ranks));
    ghost.counts.resize(ranks);
    owner.counts.resize(ranks);
    std::unordered_map<GlobalId, int> owned;
    for (int row = 0; row < static_cast<int>(vertices.size()); ++row) {
      const auto vertex = vertices[row];
      if (vertex.owner == rank)
        owned.emplace(vertex.id, row);
      else
        ++ghost.counts[vertex.owner];
    }
    ghost.rows.resize(ghost.set_offsets());
    auto next = ghost.offsets;
    std::vector<GlobalId> requests(ghost.rows.size());
    for (int row = 0; row < static_cast<int>(vertices.size()); ++row) {
      const auto vertex = vertices[row];
      if (vertex.owner != rank) {
        const int slot = next[vertex.owner]++;
        ghost.rows[slot] = row;
        requests[slot] = vertex.id;
      }
    }
    mpi_check(
        MPI_Alltoall(ghost.counts.data(), 1, MPI_INT, owner.counts.data(), 1, MPI_INT, comm_));
    std::vector<GlobalId> requested(owner.set_offsets());
    mpi_check(MPI_Alltoallv(requests.data(), ghost.counts.data(), ghost.offsets.data(),
                            MPI_UINT64_T, requested.data(), owner.counts.data(),
                            owner.offsets.data(), MPI_UINT64_T, comm_));
    for (auto id : requested)
      owner.rows.push_back(owned.at(id));
    owner.use_components();
    ghost.use_components();
  }

  void transfer(const Message &from, const Buffer<double> &send, const Message &to,
                Buffer<double> &receive) const {
    // MPI sees host staging buffers, independent of GPU-aware MPI support.
    mpi_check(MPI_Alltoallv(send.host.data(), from.counts.data(), from.offsets.data(), MPI_DOUBLE,
                            receive.host.data(), to.counts.data(), to.offsets.data(), MPI_DOUBLE,
                            comm_));
  }

  Message owner, ghost;

private:
  MPI_Comm comm_;
};

} // namespace halo_detail

// Local input uses vertex-major XYZ rows. Only owner values are read from it.
// All ranks call apply in the same order. Only owners receive assembled forces.
class HaloElasticity {
  template <typename T> using Buffer = halo_detail::Buffer<T>;

public:
  HaloElasticity(Mesh &partition, double lambda, double mu, Backend backend)
      : backend_(backend), plan_(partition.parallel_mesh().GetComm(), partition.vertices()),
        owner_rows_(plan_.owner.rows.size(), backend),
        ghost_rows_(plan_.ghost.rows.size(), backend),
        owner_values_(3 * plan_.owner.rows.size(), backend),
        ghost_values_(3 * plan_.ghost.rows.size(), backend),
        x_(local_dofs(partition.parallel_mesh()), backend), y_(x_.host.size(), backend),
        map_(12 * element_count(partition.parallel_mesh()), backend),
        matrices_(144 * element_count(partition.parallel_mesh()), backend) {
    owner_rows_.host = plan_.owner.rows;
    ghost_rows_.host = plan_.ghost.rows;
    owner_rows_.upload();
    ghost_rows_.upload();

    auto &mesh = partition.parallel_mesh();
    mfem::H1_FECollection basis(1, 3);
    mfem::FiniteElementSpace space(&mesh, &basis);
    mfem::ConstantCoefficient l(lambda), m(mu);
    mfem::ElasticityIntegrator integrator(l, m);
    mfem::Array<int> vertices;
    mfem::DenseMatrix local;
    for (int e = 0; e < mesh.GetNE(); ++e) {
      integrator.AssembleElementMatrix(*space.GetFE(e), *mesh.GetElementTransformation(e), local);
      mesh.GetElementVertices(e, vertices);
      for (int d = 0; d < 12; ++d)
        map_.host[12 * e + d] = 3 * vertices[d % 4] + d / 4;
      std::copy_n(local.HostRead(), 144, matrices_.host.data() + 144 * e);
    }
    map_.upload();
    matrices_.upload();
  }

  const std::vector<double> &apply(const std::vector<double> &owner_values) {
    if (owner_values.size() != x_.host.size())
      throw std::invalid_argument("Tet4 halo input size does not match the fixed mesh");
    launches_ = 0;
    x_.host = owner_values;
    x_.upload();
    halo_detail::pack(backend_, launches_, x_, owner_rows_, owner_values_);
    plan_.transfer(plan_.owner, owner_values_, plan_.ghost, ghost_values_);
    ghost_values_.upload();
    auto *x = x_.data();
    const auto *ghost = ghost_rows_.data();
    const auto *remote = ghost_values_.data();
    halo_detail::loop(backend_, ghost_values_.host.size(), launches_,
                      [=] MFG_HALO_HD(int i) { x[3 * ghost[i / 3] + i % 3] = remote[i]; });

    auto *y = y_.data();
    const auto *map = map_.data();
    const auto *matrix = matrices_.data();
    halo_detail::loop(backend_, y_.host.size(), launches_, [=] MFG_HALO_HD(int i) { y[i] = 0.; });
    halo_detail::loop(backend_, map_.host.size(), launches_, [=] MFG_HALO_HD(int i) {
      const int e = i / 12, row = i % 12;
      double value = 0.;
      for (int j = 0; j < 12; ++j)
        value += matrix[144 * e + row + 12 * j] * x[map[12 * e + j]];
      halo_detail::add(y + map[i], value);
    });

    halo_detail::pack(backend_, launches_, y_, ghost_rows_, ghost_values_);
    plan_.transfer(plan_.ghost, ghost_values_, plan_.owner, owner_values_);
    owner_values_.upload();
    const auto *owner = owner_rows_.data();
    const auto *incoming = owner_values_.data();
    halo_detail::loop(backend_, owner_values_.host.size(), launches_, [=] MFG_HALO_HD(int i) {
      halo_detail::add(y + 3 * owner[i / 3] + i % 3, incoming[i]);
    });
    halo_detail::loop(backend_, ghost_values_.host.size(), launches_,
                      [=] MFG_HALO_HD(int i) { y[3 * ghost[i / 3] + i % 3] = 0.; });
    y_.download();
    return y_.host;
  }

  HaloWork work() const {
    return {static_cast<int>(owner_values_.host.size()),
            static_cast<int>(ghost_values_.host.size()), launches_};
  }

private:
  static int local_dofs(const mfem::ParMesh &mesh) {
    if (mesh.GetNV() > std::numeric_limits<int>::max() / 3)
      throw std::length_error("Tet4 nodal data exceeds index range");
    return 3 * mesh.GetNV();
  }

  static int element_count(const mfem::ParMesh &mesh) {
    if (mesh.GetNE() > std::numeric_limits<int>::max() / 144)
      throw std::length_error("Tet4 element data exceeds index range");
    return mesh.GetNE();
  }

  Backend backend_;
  halo_detail::Plan plan_;
  Buffer<int> owner_rows_, ghost_rows_;
  Buffer<double> owner_values_, ghost_values_, x_, y_;
  Buffer<int> map_;
  Buffer<double> matrices_;
  int launches_ = 0;
};

} // namespace distributed_tet4

#undef MFG_HALO_HD
