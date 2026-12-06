// SPDX-License-Identifier: MIT
#include "contact_mortar_action.hpp"

#ifdef MFEM_USE_CUDA
#include <cuda_runtime.h>
#endif

#include <iostream>

namespace {
using contact_search::Position;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

std::size_t bytes(const mfem::SparseMatrix &matrix) {
  return sizeof(int) * (static_cast<std::size_t>(matrix.GetMemoryI().Capacity()) + matrix.GetMemoryJ().Capacity()) +
         sizeof(mfem::real_t) * matrix.GetMemoryData().Capacity();
}

bool resident(const mfem::SparseMatrix &matrix) {
  return matrix.GetMemoryI().DeviceIsValid() && matrix.GetMemoryJ().DeviceIsValid() &&
         matrix.GetMemoryData().DeviceIsValid();
}

void check_patch(int master_divisions, int slave_divisions, bool cuda) {
  using namespace contact_search;
  constexpr double gap = 0.02, tolerance = 1e-12;
  auto left = mfem::Mesh::MakeCartesian3D(1, master_divisions, master_divisions, mfem::Element::TETRAHEDRON);
  auto right = mfem::Mesh::MakeCartesian3D(1, slave_divisions, slave_divisions, mfem::Element::TETRAHEDRON);
  for (int i = 0; i < left.GetNV(); ++i)
    left.GetVertex(i)[0] -= 1;
  for (int i = 0; i < right.GetNV(); ++i)
    right.GetVertex(i)[0] += gap;
  mfem::Mesh *pieces[]{&left, &right};
  mfem::Mesh mesh(pieces, 2);
  const int left_nodes = left.GetNV();
  std::vector<Position> positions;
  for (int i = 0; i < mesh.GetNV(); ++i) {
    const auto *p = mesh.GetVertex(i);
    positions.push_back({p[0], p[1], p[2]});
  }
  job_reader::ContactSurface slave{"right", {}}, master{"left", {}};
  mfem::Array<int> face;
  for (int b = 0; b < mesh.GetNBE(); ++b) {
    mesh.GetBdrElementVertices(b, face);
    const bool on_left = face[0] < left_nodes;
    const std::vector<std::size_t> nodes{static_cast<std::size_t>(face[0]),
                                        static_cast<std::size_t>(face[1]),
                                        static_cast<std::size_t>(face[2])};
    if (std::all_of(nodes.begin(), nodes.end(), [&](auto i) { return positions[i][0] == (on_left ? 0 : gap); }))
      (on_left ? master : slave).facets.push_back({static_cast<std::size_t>(b), 0, nodes});
  }
  auto mortar = assemble_normal_mortar(slave, master, positions);
  const auto &C = mortar.gap_action;
  const MortarContactAction action(mortar);
  const auto &Ct = action.force_action();
  const auto reference_bytes = bytes(C) + sizeof(mfem::real_t) * mortar.initial_gap.GetMemory().Capacity();
  const auto transpose_bytes = bytes(Ct);
  mfem::Vector u(C.Width()), pressure(C.Height()), weak_gap(C.Height()), force(C.Width());
  u.UseDevice(true);
  pressure.UseDevice(true);
  double gap_error = 0, force_error = 0;
  for (const bool uniform : {true, false}) {
    auto *U = u.HostWrite(), *P = pressure.HostWrite();
    for (int j = 0; j < C.Width(); ++j)
      U[j] = uniform ? (j / 3 >= left_nodes && j % 3 == 0 ? -gap : 0) : 0.03 * std::sin(0.7 * j);
    for (int i = 0; i < C.Height(); ++i)
      P[i] = uniform ? 12 : 12 + std::cos(0.2 * i);
    const auto *row = C.HostReadI(), *col = C.HostReadJ();
    const auto *data = C.HostReadData(), *g0 = mortar.initial_gap.HostRead();
    std::vector<double> reference_gap(g0, g0 + C.Height()), reference_force(C.Width());
    for (int i = 0; i < C.Height(); ++i)
      for (int k = row[i]; k < row[i + 1]; ++k) {
        reference_gap[i] += data[k] * U[col[k]];
        reference_force[col[k]] += data[k] * P[i];
      }

    action.apply(u, pressure, weak_gap, force);
    if (cuda) {
      require(resident(C) && resident(Ct) && mortar.initial_gap.GetMemory().DeviceIsValid(),
              "mortar CSR or initial gap was not resident");
      for (const auto *result : {&weak_gap, &force})
        require(result->GetMemory().DeviceIsValid() && !result->GetMemory().HostIsValid(),
                "mortar output did not stay on device");
    }
    const auto *g = weak_gap.HostRead(), *f = force.HostRead();
    for (int i = 0; i < C.Height(); ++i) {
      const auto error = std::abs(g[i] - reference_gap[i]);
      require(error <= tolerance, "weak gap disagreed with host CSR reference");
      gap_error = std::max(gap_error, error);
    }
    for (int j = 0; j < C.Width(); ++j) {
      const auto error = std::abs(f[j] - reference_force[j]);
      require(error <= tolerance, "multiplier force disagreed with host CSR reference");
      force_error = std::max(force_error, error);
    }
    if (uniform) {
      double master_force = 0, slave_force = 0;
      for (int j = 0; j < C.Width(); j += 3)
        (j / 3 < left_nodes ? master_force : slave_force) += f[j];
      require(std::abs(master_force + 12) <= tolerance && std::abs(slave_force - 12) <= tolerance,
              "uniform pressure did not balance across the patch");
    }
  }
  std::size_t vector_bytes = 0;
  for (const auto *v : {&u, &pressure, &weak_gap, &force})
    vector_bytes += sizeof(mfem::real_t) * v->GetMemory().Capacity();
  std::cout << master_divisions << "x" << master_divisions << " vs " << slave_divisions << "x" << slave_divisions
            << ": " << C.Height() << 'x' << C.Width() << ", " << C.NumNonZeroElems() << " entries, max gap/force errors "
            << gap_error << " mm^3 " << force_error << " N\n"
            << "  single CSR plus gap " << reference_bytes << " B, transpose " << transpose_bytes
            << " B, two CSR plus gap " << reference_bytes + transpose_bytes << " B, I/O vectors " << vector_bytes
            << " B\n";
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2 || (std::string_view(argv[1]) != "cpu" && std::string_view(argv[1]) != "cuda"))
    throw std::runtime_error("usage: check_contact_mortar_backend cpu|cuda");
  const bool cuda = std::string_view(argv[1]) == "cuda";
  if (cuda) {
#ifdef MFEM_USE_CUDA
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << " (" << cudaGetErrorString(status)
                << "), visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("check was linked against CPU-only MFEM");
#endif
  }
  mfem::Device device(argv[1]);
  device.Print();
  require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA_MASK), "native CUDA backend was not enabled");
  check_patch(2, 3, cuda);
  check_patch(8, 11, cuda);
  std::cout << "PASS " << (cuda ? "CUDA" : "CPU") << " assembled mortar residual and storage check\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
