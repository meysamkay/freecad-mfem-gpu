// SPDX-License-Identifier: MIT
#include "distributed_tet4_thermal.hpp"

#include <nlohmann/json.hpp>
#include <sys/resource.h>

#include <fstream>
#include <iostream>

namespace {
using namespace distributed_tet4;
using json = nlohmann::json;
constexpr int repeats = 24;
constexpr double conductivity = .15;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

struct RankMetrics {
  std::array<char, 33> uuid{};
  std::size_t buffer_bytes = 0, free_before = 0, free_after = 0;
  int elements = 0, vertices = 0, forward = 0, reverse = 0, launches = 0;
  long rss_kib = 0;
  double wall = 0., forward_s = 0., reverse_s = 0.;
};

void select_cuda(RankMetrics &row, bool cuda, int rank, int ranks) {
  if (!cuda)
    return;
#ifdef __CUDACC__
  using halo_detail::cuda_check;
  int count = 0;
  const auto status = cudaGetDeviceCount(&count);
  if (status != cudaSuccess || count < ranks)
    throw std::runtime_error(std::string("CUDA discovery ") + cudaGetErrorName(status) +
                             ", visible=" + std::to_string(count) +
                             ", required=" + std::to_string(ranks));
  cuda_check(cudaSetDevice(rank), "Select thermal GPU");
  cudaDeviceProp properties{};
  cuda_check(cudaGetDeviceProperties(&properties, rank), "Read thermal GPU identity");
  const char hex[] = "0123456789abcdef";
  for (int i = 0; i < 16; ++i) {
    const auto byte = static_cast<unsigned char>(properties.uuid.bytes[i]);
    row.uuid[2 * i] = hex[byte >> 4];
    row.uuid[2 * i + 1] = hex[byte & 15];
  }
#else
  (void)row;
  (void)rank;
  (void)ranks;
  throw std::runtime_error("Thermal check was built without CUDA");
#endif
}

std::size_t free_bytes(bool cuda) {
#ifdef __CUDACC__
  if (cuda) {
    std::size_t result = 0, total = 0;
    halo_detail::cuda_check(cudaMemGetInfo(&result, &total), "Read thermal device memory");
    return result;
  }
#else
  (void)cuda;
#endif
  return 0;
}

double temperature(const double *x) { return 293. + 4. * x[0] * x[0] + 3. * x[1] * x[2] - x[2]; }

json check(bool cuda, int rank, int ranks, const char *reference_path) {
  RankMetrics row;
  select_cuda(row, cuda, rank, ranks);
  auto source = mfem::Mesh::MakeCartesian3D(16, 8, 8, mfem::Element::TETRAHEDRON, 2., 1., 1.);
  std::vector<GlobalId> node_ids(source.GetNV()), element_ids(source.GetNE());
  std::iota(node_ids.rbegin(), node_ids.rend(), 5000000000ULL);
  std::iota(element_ids.rbegin(), element_ids.rend(), 9000000000ULL);
  Mesh mesh(MPI_COMM_WORLD, source, node_ids, element_ids);
  row.free_before = free_bytes(cuda);
  HaloDiffusion action(mesh, conductivity, cuda ? Backend::cuda : Backend::cpu);
  row.free_after = free_bytes(cuda);
  std::vector<double> x(mesh.vertices().size(), std::numeric_limits<double>::quiet_NaN());
  for (std::size_t v = 0; v < x.size(); ++v)
    if (mesh.vertices()[v].owner == rank)
      x[v] = temperature(source.GetVertex(mesh.vertices()[v].source_row));
  const auto *y = &action.apply(x);
  MPI_Barrier(MPI_COMM_WORLD);
  const double start = MPI_Wtime();
  for (int i = 0; i < repeats; ++i) {
    y = &action.apply(x);
    const auto work = action.work();
    row.forward_s += work.forward_mpi_s;
    row.reverse_s += work.reverse_mpi_s;
  }
  row.wall = MPI_Wtime() - start;
  const auto work = action.work();
  row.forward = work.forward_values;
  row.reverse = work.reverse_values;
  row.launches = work.device_kernel_launches;
  row.buffer_bytes = work.operator_buffer_bytes;
  row.elements = mesh.elements().size();
  row.vertices = mesh.vertices().size();
  rusage usage{};
  require(getrusage(RUSAGE_SELF, &usage) == 0, "cannot sample process RSS");
  row.rss_kib = usage.ru_maxrss;
  require(row.wall >= row.forward_s + row.reverse_s &&
              (cuda ? row.launches > 0 : row.launches == 0),
          "invalid thermal MPI or device measurements");

  std::vector<double> local(source.GetNV()), global(source.GetNV());
  for (std::size_t v = 0; v < x.size(); ++v) {
    const auto vertex = mesh.vertices()[v];
    require(std::isfinite((*y)[v]), "nonfinite flux after halo exchange");
    if (vertex.owner == rank)
      local[vertex.source_row] = (*y)[v];
    else
      require((*y)[v] == 0., "ghost flux was retained after reverse exchange");
  }
  MPI_Reduce(local.data(), global.data(), source.GetNV(), MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  std::vector<RankMetrics> all(ranks);
  MPI_Gather(&row, sizeof(row), MPI_BYTE, all.data(), sizeof(row), MPI_BYTE, 0, MPI_COMM_WORLD);
  if (rank != 0)
    return {};

  mfem::H1_FECollection basis(1, 3);
  mfem::FiniteElementSpace space(&source, &basis);
  mfem::ConstantCoefficient coefficient(conductivity);
  mfem::BilinearForm serial(&space);
  serial.AddDomainIntegrator(new mfem::DiffusionIntegrator(coefficient));
  serial.Assemble();
  serial.Finalize();
  mfem::Vector input(space.GetVSize()), flux(space.GetVSize());
  mfem::Array<int> dofs;
  for (int v = 0; v < source.GetNV(); ++v) {
    space.GetVertexDofs(v, dofs);
    input[dofs[0]] = temperature(source.GetVertex(v));
  }
  serial.Mult(input, flux);
  double serial_error = 0.;
  json fields = json::object();
  for (int v = 0; v < source.GetNV(); ++v) {
    space.GetVertexDofs(v, dofs);
    serial_error = std::max(serial_error, std::abs(flux[dofs[0]] - global[v]));
    fields[std::to_string(node_ids[v])] = global[v];
  }
  const double balance = std::abs(std::accumulate(global.begin(), global.end(), 0.));
  require(serial_error <= 1e-9 && balance <= 1e-9 && flux.Normlinf() > 1e-4,
          "thermal diffusion parity or flux balance failed");
  double reference_error = 0.;
  if (reference_path) {
    std::ifstream input_file(reference_path);
    const auto reference = json::parse(input_file);
    require(reference.at("ranks") == 1 && reference.at("repeats") == repeats,
            "expected the one-rank thermal reference");
    const auto &expected = reference.at("flux_by_vertex_id_W");
    require(expected.size() == fields.size(), "thermal reference node count changed");
    for (const auto &[id, value] : fields.items()) {
      const double delta = value.get<double>() - expected.at(id).get<double>();
      require(std::isfinite(delta), "invalid thermal reference");
      reference_error = std::max(reference_error, std::abs(delta));
    }
    require(reference_error <= 1e-9, "change of rank or backend changed thermal flux");
  }

  std::size_t forward = 0, reverse = 0;
  json metrics = json::array();
  for (const auto &entry : all) {
    forward += entry.forward;
    reverse += entry.reverse;
    metrics.push_back({{"uuid", entry.uuid.data()},
                       {"wall_s", entry.wall},
                       {"forward_mpi_s", entry.forward_s},
                       {"reverse_mpi_s", entry.reverse_s},
                       {"local_elements", entry.elements},
                       {"local_vertices", entry.vertices},
                       {"forward_scalars_per_action", entry.forward},
                       {"reverse_scalars_per_action", entry.reverse},
                       {"peak_host_rss_KiB", entry.rss_kib},
                       {"operator_buffer_bytes", entry.buffer_bytes},
                       {"cuda_free_before_bytes", entry.free_before},
                       {"cuda_free_after_bytes", entry.free_after},
                       {"device_launches_per_action", entry.launches}});
  }
  require(forward == reverse && (ranks == 1 ? forward == 0 : forward == 153),
          "wrong scalar halo payload for the fixture");
  if (cuda && ranks == 2)
    require(all[0].uuid != all[1].uuid, "thermal ranks used the same device");
  return {{"ranks", ranks},
          {"backend", cuda ? "cuda" : "cpu"},
          {"transport", cuda ? "host_staged_mpi" : "host_mpi"},
          {"repeats", repeats},
          {"device_storage_verified", cuda},
          {"rank_metrics", metrics},
          {"off_rank_payload_bytes", (forward + reverse) * sizeof(double) * repeats},
          {"serial_error_W", serial_error},
          {"reference_error_W", reference_error},
          {"net_flux_W", balance},
          {"flux_by_vertex_id_W", fields}};
}
} // namespace

int main(int argc, char **argv) {
  mfem::Mpi::Init(argc, argv);
  const int rank = mfem::Mpi::WorldRank(), ranks = mfem::Mpi::WorldSize();
  try {
    const std::string mode = argc >= 3 ? argv[1] : "";
    require((mode == "cpu" || mode == "cuda") &&
                ((ranks == 1 && (argc == 3 || argc == 4)) || (ranks == 2 && argc == 4)),
            "usage: check_mpi_thermal_scaling cpu|cuda OUTPUT.json [ONE_RANK.json]");
    const auto result = check(mode == "cuda", rank, ranks, argc == 4 ? argv[3] : nullptr);
    if (rank == 0) {
      std::ofstream output(argv[2]);
      require(bool(output << result.dump(2) << '\n' << std::flush), "cannot write thermal result");
      std::cout << "PASS " << mode << ' ' << ranks
                << " rank(s) Tet4 diffusion parity and measurements"
                << "\nserial error " << result.at("serial_error_W") << " W, reference error "
                << result.at("reference_error_W") << " W, payload "
                << result.at("off_rank_payload_bytes") << " bytes\n"
                << result.at("rank_metrics").dump(2) << '\n';
    }
  } catch (const std::exception &error) {
    std::cerr << "rank " << rank << ". " << error.what() << '\n';
    if (ranks > 1)
      MPI_Abort(MPI_COMM_WORLD, 1);
    else
      mfem::Mpi::Finalize();
    return 1;
  }
  mfem::Mpi::Finalize();
  return 0;
}
