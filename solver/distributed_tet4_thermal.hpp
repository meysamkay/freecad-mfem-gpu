// SPDX-License-Identifier: MIT
#pragma once

#include "distributed_tet4_halo.hpp"

#ifdef __CUDACC__
#define MFG_THERMAL_HD __host__ __device__
#else
#define MFG_THERMAL_HD
#endif

namespace distributed_tet4 {

struct ThermalHaloWork {
  int forward_values, reverse_values, device_kernel_launches;
  std::size_t operator_buffer_bytes;
  double forward_mpi_s, reverse_mpi_s;
};

// Steady scalar diffusion on the fixed Tet4 partition. MPI uses host staging;
// the chosen backend owns all packing, element action and accumulation.
class HaloDiffusion {
  template <typename T> using Buffer = halo_detail::Buffer<T>;

public:
  HaloDiffusion(Mesh &partition, double conductivity_W_per_mm_K, Backend backend)
      : backend_(backend), plan_(partition.parallel_mesh().GetComm(), partition.vertices()),
        owner_rows_(plan_.owner.rows.size(), backend),
        ghost_rows_(plan_.ghost.rows.size(), backend),
        owner_values_(owner_rows_.host.size(), backend),
        ghost_values_(ghost_rows_.host.size(), backend),
        temperature_(partition.vertices().size(), backend),
        flux_(temperature_.host.size(), backend),
        map_(4 * element_count(partition.parallel_mesh()), backend),
        matrices_(16 * element_count(partition.parallel_mesh()), backend) {
    if (!std::isfinite(conductivity_W_per_mm_K) || conductivity_W_per_mm_K <= 0.)
      throw std::invalid_argument("Tet4 diffusion requires positive finite conductivity");
    // The elasticity plan exchanges stable vertex requests once. Its peer
    // triples are reduced back to one scalar per vertex for this action.
    for (auto *message : {&plan_.owner, &plan_.ghost}) {
      for (auto &count : message->counts)
        count /= 3;
      for (auto &offset : message->offsets)
        offset /= 3;
    }
    owner_rows_.host = plan_.owner.rows;
    ghost_rows_.host = plan_.ghost.rows;
    owner_rows_.upload();
    ghost_rows_.upload();

    auto &mesh = partition.parallel_mesh();
    mfem::H1_FECollection basis(1, 3);
    mfem::FiniteElementSpace space(&mesh, &basis);
    mfem::ConstantCoefficient conductivity(conductivity_W_per_mm_K);
    mfem::DiffusionIntegrator integrator(conductivity);
    mfem::Array<int> vertices;
    mfem::DenseMatrix local;
    for (int e = 0; e < mesh.GetNE(); ++e) {
      integrator.AssembleElementMatrix(*space.GetFE(e), *mesh.GetElementTransformation(e), local);
      mesh.GetElementVertices(e, vertices);
      std::copy_n(vertices.begin(), 4, map_.host.data() + 4 * e);
      std::copy_n(local.HostRead(), 16, matrices_.host.data() + 16 * e);
    }
    map_.upload();
    matrices_.upload();
  }

  const std::vector<double> &apply(const std::vector<double> &owner_temperature) {
    if (owner_temperature.size() != temperature_.host.size())
      throw std::invalid_argument("Tet4 diffusion temperature size does not match partition");
    launches_ = 0;
    temperature_.host = owner_temperature;
    temperature_.upload();

    const auto *owner = owner_rows_.data(), *ghost = ghost_rows_.data();
    auto *temperature = temperature_.data(), *flux = flux_.data();
    auto *owner_buffer = owner_values_.data(), *ghost_buffer = ghost_values_.data();
    const int nowner = owner_values_.host.size(), nghost = ghost_values_.host.size();
    halo_detail::loop(backend_, nowner, launches_,
                      [=] MFG_THERMAL_HD(int i) { owner_buffer[i] = temperature[owner[i]]; });
    forward_mpi_s_ = exchange(plan_.owner, owner_values_, plan_.ghost, ghost_values_);
    halo_detail::loop(backend_, nghost, launches_,
                      [=] MFG_THERMAL_HD(int i) { temperature[ghost[i]] = ghost_buffer[i]; });

    const auto *map = map_.data();
    const auto *matrix = matrices_.data();
    halo_detail::loop(backend_, flux_.host.size(), launches_,
                      [=] MFG_THERMAL_HD(int i) { flux[i] = 0.; });
    halo_detail::loop(backend_, map_.host.size(), launches_, [=] MFG_THERMAL_HD(int i) {
      const int e = i / 4, row = i % 4;
      double value = 0.;
      for (int j = 0; j < 4; ++j)
        value += matrix[16 * e + row + 4 * j] * temperature[map[4 * e + j]];
      halo_detail::add(flux + map[i], value);
    });

    halo_detail::loop(backend_, nghost, launches_, [=] MFG_THERMAL_HD(int i) {
      ghost_buffer[i] = flux[ghost[i]];
      flux[ghost[i]] = 0.;
    });
    reverse_mpi_s_ = exchange(plan_.ghost, ghost_values_, plan_.owner, owner_values_);
    halo_detail::loop(backend_, nowner, launches_, [=] MFG_THERMAL_HD(int i) {
      halo_detail::add(flux + owner[i], owner_buffer[i]);
    });
    flux_.download();
    return flux_.host;
  }

  ThermalHaloWork work() const {
    const int forward = owner_rows_.host.size(), reverse = ghost_rows_.host.size();
    const auto bytes =
        (map_.host.size() + forward + reverse) * sizeof(int) +
        (matrices_.host.size() + temperature_.host.size() + flux_.host.size() + forward + reverse) *
            sizeof(double);
    return {forward, reverse, launches_, bytes, forward_mpi_s_, reverse_mpi_s_};
  }

private:
  static int element_count(const mfem::ParMesh &mesh) {
    if (mesh.GetNE() > std::numeric_limits<int>::max() / 16)
      throw std::length_error("Tet4 diffusion element data exceeds index range");
    return mesh.GetNE();
  }

  double exchange(const halo_detail::Message &from, Buffer<double> &send,
                  const halo_detail::Message &to, Buffer<double> &receive) const {
    send.download();
    const double start = MPI_Wtime();
    plan_.transfer(from, send, to, receive);
    const double elapsed = MPI_Wtime() - start;
    receive.upload();
    return elapsed;
  }

  Backend backend_;
  halo_detail::Plan plan_;
  Buffer<int> owner_rows_, ghost_rows_;
  Buffer<double> owner_values_, ghost_values_, temperature_, flux_;
  Buffer<int> map_;
  Buffer<double> matrices_;
  int launches_ = 0;
  double forward_mpi_s_ = 0., reverse_mpi_s_ = 0.;
};

} // namespace distributed_tet4

#undef MFG_THERMAL_HD
