// SPDX-License-Identifier: MIT
#include "tet10_device_residual.hpp"

#include <fstream>
#include <iostream>

int main(int argc, char **argv) {
  if (argc != 3)
    throw std::runtime_error("usage: check_tet10_device_residual curved_tet10_v2.json cpu|cuda");
  const std::string backend = argv[2];
  if (backend != "cpu" && backend != "cuda")
    throw std::runtime_error("backend must be cpu or cuda");
  if (backend == "cuda") {
#ifdef MFEM_USE_CUDA
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << "CUDA unavailable: " << cudaGetErrorName(status) << " ("
                << cudaGetErrorString(status) << "), visible devices=" << count << '\n';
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

  std::ifstream file(argv[1]);
  auto input = job_reader::read(file).input;
  input.erase("boundary_faces");
  input.erase("material");
  for (const tet10::Point &point : {tet10::Point{0, 0, -2}, tet10::Point{0, 0, -1},
                                    tet10::Point{0, 0.5, -1}, tet10::Point{0.5, 0, -1}})
    input["nodes"].push_back(point);
  input["elements"].push_back(
      {{"type", "tet10"}, {"nodes", {0, 2, 1, 10, 5, 4, 11, 7, 12, 13}}, {"region", 11}});
  input["region_materials"] = {{{"region", 7}, {"young_modulus", 1000}, {"poisson_ratio", 0.3}},
                               {{"region", 11}, {"young_modulus", 1440}, {"poisson_ratio", 0.2}}};
  const auto job = job_reader::read(std::move(input));
  const auto tangent = tet10::assemble_tangent(job);
  const tet10::DeviceResidual residual(job);
  const int size = residual.Height();
  mfem::Vector displacement(size), actual(size), expected(size);
  double relative_error = 0.0, max_error = 0.0, rigid_error = 0.0;
  for (int sample = 0; sample < 3; ++sample) {
    auto *u = displacement.HostWrite();
    for (int i = 0; i < size; ++i)
      u[i] = 0.02 * std::sin(0.7 * i + sample);
    if (sample == 2) {
      for (int n = 0; n < size / 3; ++n) {
        const auto [x, y, z] = job.input.at("nodes")[n].get<tet10::Point>();
        u[3 * n] = 0.1 + 0.02 * y;
        u[3 * n + 1] = -0.2 - 0.02 * x + 0.03 * z;
        u[3 * n + 2] = 0.3 - 0.03 * y;
      }
    }
    const auto *host_u = displacement.HostRead();
    auto *reference = expected.HostWrite();
    // Use host CSR multiplication even when the tested operator uses CUDA.
    const auto *row_offsets = tangent.HostReadI();
    const auto *columns = tangent.HostReadJ();
    const auto *values = tangent.HostReadData();
    for (int row = 0; row < size; ++row) {
      reference[row] = 0.0;
      for (int j = row_offsets[row]; j < row_offsets[row + 1]; ++j)
        reference[row] += values[j] * host_u[columns[j]];
    }
    residual.Mult(displacement, actual);
#ifdef MFEM_USE_CUDA
    if (backend == "cuda") {
      const auto status = cudaDeviceSynchronize();
      if (status != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(status));
    }
#endif
    const auto *computed = actual.HostRead();
    double diff_sq = 0.0, ref_sq = 0.0;
    for (int i = 0; i < size; ++i) {
      if (!std::isfinite(computed[i]) || !std::isfinite(reference[i]))
        throw std::runtime_error("non-finite Tet10 residual comparison");
      const double error = computed[i] - reference[i];
      max_error = std::max(max_error, std::abs(error));
      diff_sq += error * error;
      ref_sq += reference[i] * reference[i];
      if (sample == 2)
        rigid_error = std::max(rigid_error, std::abs(computed[i]));
    }
    if (sample < 2) {
      if (ref_sq <= 0.0)
        throw std::runtime_error("expected a nonzero assembled reference");
      relative_error = std::max(relative_error, std::sqrt(diff_sq / ref_sq));
    }
  }
  const bool pass = relative_error <= 1e-12 && max_error <= 1e-10 && rigid_error <= 1e-10;
  std::cout << (pass ? "PASS" : "FAIL") << " " << backend
            << " Tet10 residual vs assembled reference\n"
            << "  maximum relative L2 error: " << relative_error << " (tol 1e-12)\n"
            << "  maximum component error: " << max_error << " N (tol 1e-10)\n"
            << "  maximum rigid-mode residual: " << rigid_error << " N (tol 1e-10)\n";
  return pass ? 0 : 1;
}
