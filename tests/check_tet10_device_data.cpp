// SPDX-License-Identifier: MIT
#include "tet10_device_data.hpp"

#include <fstream>
#include <general/forall.hpp>
#include <iostream>

int main(int argc, char **argv) {
  if (argc != 3)
    throw std::runtime_error("usage: check_tet10_device_data curved_tet10_v2.json cpu|cuda");
  const std::string backend = argv[2];
  if (backend != "cpu" && backend != "cuda")
    throw std::runtime_error("backend must be cpu or cuda");
  if (backend == "cuda") {
#ifdef MFEM_USE_CUDA
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << "CUDA unavailable: cudaGetDeviceCount returned " << cudaGetErrorName(status)
                << " (" << cudaGetErrorString(status) << "), visible devices=" << count << '\n';
      return 2;
    }
#else
    std::cerr << "CUDA unavailable: built against CPU MFEM\n";
    return 2;
#endif
  }
  mfem::Device device(backend.c_str());
  device.Print();
  if (backend == "cuda" && !mfem::Device::Allows(mfem::Backend::CUDA_MASK))
    throw std::runtime_error("CUDA backend was not enabled");

  std::ifstream source(argv[1]);
  auto input = job_reader::read(source).input;
  input.erase("boundary_faces");
  for (const tet10::Point &point : {tet10::Point{0, 0, -2}, tet10::Point{0, 0, -1},
                                    tet10::Point{0, 0.5, -1}, tet10::Point{0.5, 0, -1}})
    input["nodes"].push_back(point);
  input["elements"].push_back(
      {{"type", "tet10"}, {"nodes", {0, 2, 1, 10, 5, 4, 11, 7, 12, 13}}, {"region", 7}});
  const auto job = job_reader::read(std::move(input));
  const tet10::DeviceData packed(job);
  const int nq = packed.quadrature_count();
  const auto *cells = packed.connectivity.Read();
  const auto *xyz = packed.coordinates.Read();
  const auto *w = packed.weights.Read();
  const auto *grad = packed.reference_gradients.Read();
  mfem::Array<int> copied(packed.connectivity.Size());
  mfem::Vector geometry(packed.element_count() * nq * 11);
  auto *indices = copied.Write();
  auto *output = geometry.Write();
  mfem::forall(packed.element_count() * nq, [=] MFEM_HOST_DEVICE(int row) {
    const int e = row / nq, q = row % nq;
    const auto *cell = cells + 10 * e;
    if (q == 0)
      for (int i = 0; i < 10; ++i)
        indices[10 * e + i] = cell[i];
    auto *sample = output + 11 * row;
    sample[9] = tet10::packed_jacobian(cell, xyz, grad + 30 * q, sample);
    sample[10] = w[q] * sample[9];
  });
#ifdef MFEM_USE_CUDA
  if (backend == "cuda") {
    const auto status = cudaDeviceSynchronize();
    if (status != cudaSuccess)
      throw std::runtime_error(cudaGetErrorString(status));
  }
#endif

  const auto *actual = geometry.HostRead();
  const auto *actual_indices = copied.HostRead();
  double jacobian_error = 0.0, determinant_error = 0.0, weight_error = 0.0;
  const auto &rule = tet10::volume_rule();
  for (int e = 0; e < packed.element_count(); ++e) {
    const auto &element = job.elements[e];
    tet10::Nodes nodes;
    for (int i = 0; i < 10; ++i) {
      const auto node = element.nodes[i].get<int>();
      if (actual_indices[10 * e + i] != node)
        throw std::runtime_error("packed connectivity differs from input node rows");
      nodes[i] = job.input.at("nodes").at(node).get<tet10::Point>();
    }
    tet10::validate_geometry(nodes);
    for (int q = 0; q < nq; ++q) {
      const auto &point = rule.IntPoint(q);
      const auto expected = tet10::evaluate_jacobian(nodes, {point.x, point.y, point.z});
      const double det = tet10::determinant(expected);
      const auto *sample = actual + 11 * (e * nq + q);
      for (int i = 0; i < 11; ++i)
        if (!std::isfinite(sample[i]))
          throw std::runtime_error("non-finite packed geometry sample");
      for (int d = 0; d < 3; ++d)
        for (int c = 0; c < 3; ++c)
          jacobian_error = std::max(jacobian_error, std::abs(sample[3 * d + c] - expected[d][c]));
      determinant_error = std::max(determinant_error, std::abs(sample[9] - det));
      weight_error = std::max(weight_error, std::abs(sample[10] - point.weight * det));
    }
  }
  constexpr double tolerance = 1e-13;
  const bool pass = std::max({jacobian_error, determinant_error, weight_error}) <= tolerance;
  std::cout << (pass ? "PASS" : "FAIL") << " " << backend << " packed Tet10 geometry, "
            << packed.element_count() << " curved elements and " << nq << " points per element\n"
            << "  max absolute J error: " << jacobian_error << '\n'
            << "  max absolute det J error: " << determinant_error << '\n'
            << "  max absolute weighted det J error: " << weight_error << '\n'
            << "  absolute tolerance: " << tolerance << '\n';
  return pass ? 0 : 1;
}
