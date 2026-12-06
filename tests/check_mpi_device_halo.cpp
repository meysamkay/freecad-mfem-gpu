// SPDX-License-Identifier: MIT
#include "distributed_tet4_halo.hpp"

#include <nlohmann/json.hpp>

#include <array>
#include <cstdio>
#include <fstream>
#include <iostream>

namespace {
using json = nlohmann::json;
using distributed_tet4::Backend;
using distributed_tet4::GlobalId;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

std::array<char, 33> bind_device(bool cuda, int rank, int ranks) {
  std::array<char, 33> id{};
  if (!cuda)
    return id;
#ifdef __CUDACC__
  int count = 0;
  const auto status = cudaGetDeviceCount(&count);
  if (status != cudaSuccess || count < 2)
    throw std::runtime_error(
        std::string("Two visible CUDA devices are required. cudaGetDeviceCount ") +
        cudaGetErrorName(status) + ", visible=" + std::to_string(count));
  require(ranks == 2, "CUDA qualification requires one rank per GPU");
  using distributed_tet4::halo_detail::cuda_check;
  cuda_check(cudaSetDevice(rank), "Select rank device");
  cudaDeviceProp properties{};
  cuda_check(cudaGetDeviceProperties(&properties, rank), "Read rank device identity");
  for (int i = 0; i < 16; ++i)
    std::snprintf(id.data() + 2 * i, 3, "%02x",
                  static_cast<unsigned int>(static_cast<unsigned char>(properties.uuid.bytes[i])));
  return id;
#else
  (void)rank;
  (void)ranks;
  throw std::invalid_argument("Halo check was built without CUDA");
#endif
}

double displacement(const double *p, int c) {
  return .01 * (c + 1) * (p[0] * p[0] + .5 * p[0] * p[1] + p[2]) - .004 * (2 - c) * p[1] * p[2];
}

json check(MPI_Comm comm, int rank, int ranks, bool cuda, const json &reference) {
  const auto device_id = bind_device(cuda, rank, ranks);
  std::vector<char> devices(ranks * device_id.size());
  MPI_Gather(device_id.data(), device_id.size(), MPI_CHAR, devices.data(), device_id.size(),
             MPI_CHAR, 0, comm);
  auto source = mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::TETRAHEDRON, 2., 1., 1.);
  std::vector<GlobalId> node_ids(source.GetNV()), element_ids(source.GetNE());
  for (int v = 0; v < source.GetNV(); ++v)
    node_ids[v] = 5000000001ULL + 31 * (source.GetNV() - v);
  for (int e = 0; e < source.GetNE(); ++e)
    element_ids[e] = 9000000009ULL + 37 * (source.GetNE() - e);

  distributed_tet4::Mesh mesh(comm, source, node_ids, element_ids);
  distributed_tet4::HaloElasticity operator_(mesh, 400., 300., cuda ? Backend::cuda : Backend::cpu);
  std::vector<double> x(3 * mesh.vertices().size(), std::numeric_limits<double>::quiet_NaN());
  std::vector<double> local(3 * source.GetNV()), global(local.size());
  const auto &expected = reference.at("force_by_node_id_N");
  require(reference.at("ranks") == 1 && reference.at("element_ids") == element_ids &&
              expected.size() == node_ids.size(),
          "wrong W39D1 reference fixture");
  json node_forces = json::object();
  double error = 0.;
  for (double scale : {1., -.5}) {
    for (std::size_t i = 0; i < mesh.vertices().size(); ++i) {
      const auto vertex = mesh.vertices()[i];
      if (vertex.owner == rank)
        for (int c = 0; c < 3; ++c)
          x[3 * i + c] = scale * displacement(source.GetVertex(vertex.source_row), c);
    }
    const auto &y = operator_.apply(x);
    std::fill(local.begin(), local.end(), 0.);
    for (std::size_t i = 0; i < mesh.vertices().size(); ++i) {
      const auto vertex = mesh.vertices()[i];
      for (int c = 0; c < 3; ++c) {
        const double force = y[3 * i + c];
        require(std::isfinite(force), "nonfinite local halo action");
        if (vertex.owner == rank)
          local[3 * vertex.source_row + c] = force;
        else
          require(force == 0., "ghost force was retained after reverse accumulation");
      }
    }
    MPI_Reduce(local.data(), global.data(), global.size(), MPI_DOUBLE, MPI_SUM, 0, comm);
    if (rank == 0)
      for (int row = 0; row < source.GetNV(); ++row) {
        const auto id = std::to_string(node_ids[row]);
        for (int c = 0; c < 3; ++c) {
          const double diff = global[3 * row + c] - scale * expected.at(id)[c].get<double>();
          require(std::isfinite(diff), "nonfinite halo comparison");
          error = std::max(error, std::abs(diff));
        }
        if (scale == 1.)
          node_forces[id] = {global[3 * row], global[3 * row + 1], global[3 * row + 2]};
      }
  }
  const auto work = operator_.work();
  const int counts[]{work.forward_values, work.reverse_values, work.device_kernel_launches};
  std::vector<int> all_counts(3 * ranks);
  MPI_Gather(counts, 3, MPI_INT, all_counts.data(), 3, MPI_INT, 0, comm);
  if (rank != 0)
    return {};
  require(error <= 1e-10, "halo action differs from W39D1");
  require(all_counts[0] == (ranks == 2 ? 12 : 0) && all_counts[1] == 0 &&
              (ranks == 1 || (all_counts[3] == 0 && all_counts[4] == 12)),
          "halo did not exchange four XYZ nodes in both directions");
  json stages = json::array();
  for (int p = 0; p < ranks; ++p) {
    require(cuda ? all_counts[3 * p + 2] > 0 : all_counts[3 * p + 2] == 0,
            "unexpected kernel counts");
    stages.push_back({{"forward_sent_values", all_counts[3 * p]},
                      {"reverse_sent_values", all_counts[3 * p + 1]},
                      {"device_kernel_launches", all_counts[3 * p + 2]},
                      {"cuda_uuid", devices.data() + p * device_id.size()}});
  }
  if (cuda)
    require(stages[0]["cuda_uuid"] != stages[1]["cuda_uuid"], "ranks used the same CUDA device");
  return {{"ranks", ranks},
          {"element_backend", cuda ? "cuda" : "cpu"},
          {"halo_pack_and_accumulate", cuda ? "cuda" : "cpu"},
          {"transport", cuda ? "host_staged_mpi" : "host_mpi"},
          {"cuda_device_storage_verified", cuda},
          {"rank_work", stages},
          {"force_by_node_id_N", node_forces},
          {"max_action_error_N", error}};
}
} // namespace

int main(int argc, char **argv) {
  mfem::Mpi::Init(argc, argv);
  const int rank = mfem::Mpi::WorldRank(), ranks = mfem::Mpi::WorldSize();
  try {
    const std::string mode = argc == 4 ? argv[1] : "";
    require((mode == "cpu" || mode == "cuda") && (ranks == 1 || ranks == 2),
            "usage: check_mpi_device_halo cpu|cuda ONE_RANK_W39D1.json OUT.json");
    std::ifstream input(argv[2]);
    const auto result = check(MPI_COMM_WORLD, rank, ranks, mode == "cuda", json::parse(input));
    if (rank == 0) {
      std::ofstream output(argv[3]);
      require(bool(output << result.dump(2) << '\n' << std::flush), "cannot write halo result");
      std::cout << mode << ' ' << ranks << " rank(s), max action error "
                << result.at("max_action_error_N") << " N, work " << result.at("rank_work").dump()
                << "\nPASS Tet4 halo elasticity against W39D1\n";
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
