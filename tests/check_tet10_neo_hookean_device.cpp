// SPDX-License-Identifier: MIT
#include "tet10_neo_hookean_device.hpp"

#include <fstream>
#include <iostream>

namespace {
mfem::Vector host_action(const mfem::SparseMatrix &matrix, const mfem::Vector &direction) {
  const auto *rows = matrix.HostReadI();
  const auto *columns = matrix.HostReadJ();
  const auto *entries = matrix.HostReadData();
  const auto *x = direction.HostRead();
  mfem::Vector output(matrix.Height());
  auto *y = output.HostWrite();
  for (int i = 0; i < matrix.Height(); ++i) {
    y[i] = 0.0;
    for (int j = rows[i]; j < rows[i + 1]; ++j)
      y[i] += entries[j] * x[columns[j]];
  }
  return output;
}

double relative_error(const mfem::Vector &actual, const mfem::Vector &expected) {
  const auto *a = actual.HostRead();
  const auto *b = expected.HostRead();
  double error = 0.0, norm = 0.0;
  for (int i = 0; i < expected.Size(); ++i) {
    const double delta = a[i] - b[i];
    error += delta * delta;
    norm += b[i] * b[i];
  }
  if (!std::isfinite(error) || !std::isfinite(norm) || norm <= 0.0)
    throw std::runtime_error("invalid finite-strain parity norm");
  return std::sqrt(error / norm);
}
} // namespace

int main(int argc, char **argv) {
  if (argc != 3)
    throw std::runtime_error("usage: check_tet10_neo_hookean_device curved_tet10_v2.json cpu|cuda");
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

  using tet10::Point;
  using tet10::neo_hookean::DeviceOperator;
  std::ifstream file(argv[1]);
  auto input = job_reader::read(file).input;
  input.erase("boundary_faces");
  input.erase("material");
  // Two regions share the curved face and assemble into the same midside DOFs.
  for (const Point &point :
       {Point{0, 0, -1}, Point{0, 0, -0.5}, Point{0, 0.5, -0.5}, Point{0.5, 0, -0.5}})
    input["nodes"].push_back(point);
  input["elements"].push_back(
      {{"type", "tet10"}, {"nodes", {0, 2, 1, 10, 5, 4, 11, 7, 12, 13}}, {"region", 11}});
  input["region_materials"] = {{{"region", 7}, {"young_modulus", 1000}, {"poisson_ratio", 0.3}},
                               {{"region", 11}, {"young_modulus", 1500}, {"poisson_ratio", 0.25}}};
  const auto job = job_reader::read(std::move(input));
  const int size = tet10::dof_count(job);
  mfem::Vector u(size), direction(size), inverted(size), force(size), action(size);
  inverted = 0.0;
  for (int i = 0; i < size; i += 3) {
    const auto p = job.input.at("nodes").at(i / 3).get<Point>();
    for (int d = 0; d < 3; ++d) {
      u(i + d) = 0.14 * p[d] + 0.02 * std::sin(i + d + 0.4);
      direction(i + d) = std::cos(1.3 * (i + d) + 0.2);
    }
    inverted(i) = -2 * p[0];
  }
  const auto reference = tet10::neo_hookean::assemble(job, u, true);
  DeviceOperator device_operator(job, u);
  device_operator.Residual(force);
  device_operator.Mult(direction, action);
  const double force_error = relative_error(force, reference.residual);
  const double tangent_error = relative_error(action, host_action(*reference.tangent, direction));
  // The Chebyshev preconditioner needs the current tangent diagonal, including
  // shared midside degrees of freedom and the two different material laws.
  mfem::Vector diagonal(size), expected(size);
  device_operator.AssembleDiagonal(diagonal);
  reference.tangent->GetDiag(expected);
  const double diagonal_error = relative_error(diagonal, expected);
  u = 0.0;
  device_operator.Update(u);
  device_operator.AssembleDiagonal(diagonal);
  tet10::neo_hookean::assemble(job, u, true).tangent->GetDiag(expected);
  const double updated_error = relative_error(diagonal, expected);
  bool rejected = false;
  try {
    const DeviceOperator invalid(job, inverted);
  } catch (const std::runtime_error &error) {
    rejected = std::string(error.what()).find("elements[0]: deformed geometry") != std::string::npos;
  }

  constexpr double tolerance = 1e-12;
  const bool pass = force_error <= tolerance && tangent_error <= tolerance &&
                    diagonal_error <= tolerance && updated_error <= tolerance && rejected;
  std::cout << (pass ? "PASS " : "FAIL ") << backend << " deformed Tet10 neo-Hookean parity\n"
            << "  residual relative L2: " << force_error << '\n'
            << "  tangent action relative L2: " << tangent_error << '\n'
            << "  deformed diagonal relative L2: " << diagonal_error << '\n'
            << "  updated diagonal relative L2: " << updated_error << '\n'
            << "  relative tolerance: " << tolerance << '\n'
            << "  inverted deformation rejected: " << rejected << '\n';
  return pass ? 0 : 1;
}
