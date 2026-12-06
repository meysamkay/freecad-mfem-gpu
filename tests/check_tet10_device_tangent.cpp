// SPDX-License-Identifier: MIT
#include "tet10_device_residual.hpp"

#include <fstream>
#include <iostream>

static mfem::Vector host_action(const mfem::SparseMatrix &matrix, const mfem::Vector &input) {
  const auto *rows = matrix.HostReadI();
  const auto *cols = matrix.HostReadJ();
  const auto *values = matrix.HostReadData();
  const auto *x = input.HostRead();
  mfem::Vector output(matrix.Height());
  auto *y = output.HostWrite();
  for (int row = 0; row < matrix.Height(); ++row) {
    y[row] = 0.0;
    for (int j = rows[row]; j < rows[row + 1]; ++j)
      y[row] += values[j] * x[cols[j]];
  }
  return output;
}

static double relative_error(const mfem::Vector &actual, const mfem::Vector &reference) {
  const auto *a = actual.HostRead();
  const auto *b = reference.HostRead();
  double diff = 0.0, norm = 0.0;
  for (int i = 0; i < actual.Size(); ++i) {
    diff += (a[i] - b[i]) * (a[i] - b[i]);
    norm += b[i] * b[i];
  }
  if (!std::isfinite(diff) || !std::isfinite(norm) || norm <= 0.0)
    throw std::runtime_error("invalid Tet10 parity norm");
  return std::sqrt(diff / norm);
}

int main(int argc, char **argv) {
  if (argc != 3)
    throw std::runtime_error("usage: check_tet10_device_tangent curved_tet10_v2.json cpu|cuda");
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
  input["dirichlet"].push_back({{"node", 7}, {"component", 0}, {"value", 0.0125}});
  input["dirichlet"].push_back({{"node", 11}, {"component", 2}, {"value", -0.01875}});
  const auto job = job_reader::read(std::move(input));
  auto assembled = tet10::assemble_tangent(job);
  tet10::DeviceResidual op(job);
  const tet10::DeviceConstraints essential(job);
  mfem::ConstrainedOperator constrained(&op, essential.dofs);
  const int size = op.Height();
  mfem::Vector x(size), y(size), diagonal(size), diagonal_ref(size), rhs(size);
  auto *direction = x.HostWrite();
  auto *load = rhs.HostWrite();
  for (int i = 0; i < size; ++i) {
    direction[i] = 0.02 * std::sin(0.7 * i + 0.4);
    load[i] = std::cos(0.3 * i);
  }
  mfem::Vector rhs_ref(rhs);
  rhs.UseDevice(true);

  op.Mult(x, y);
  const double action_error = relative_error(y, host_action(assembled, x));
  assembled.GetDiag(diagonal_ref);
  op.AssembleDiagonal(diagonal);
  const double diagonal_error = relative_error(diagonal, diagonal_ref);

  tet10::apply_dirichlet(job, assembled, rhs_ref);
  constrained.EliminateRHS(essential.values, rhs);
  const double rhs_error = relative_error(rhs, rhs_ref);
  constrained.Mult(x, y);
  const auto action_ref = host_action(assembled, x);
  const double constrained_error = relative_error(y, action_ref);
  constrained.MultTranspose(x, y);
  const double transpose_error = relative_error(y, action_ref);
  constrained.AssembleDiagonal(diagonal);
  assembled.GetDiag(diagonal_ref);
  const double constrained_diagonal_error = relative_error(diagonal, diagonal_ref);

  const auto *d = diagonal.HostRead();
  for (int i = 0; i < size; ++i)
    if (!(d[i] > 0.0))
      throw std::runtime_error("nonpositive Tet10 Jacobi diagonal");
  for (const int dof : {3 * 7, 3 * 11 + 2})
    if (d[dof] != 1.0 || rhs.HostRead()[dof] != essential.values.HostRead()[dof] ||
        y.HostRead()[dof] != x.HostRead()[dof])
      throw std::runtime_error("midside identity row, diagonal or prescribed RHS differs");

  constexpr double tolerance = 1e-12;
  const bool pass = std::max({action_error, diagonal_error, rhs_error, constrained_error,
                              transpose_error, constrained_diagonal_error}) <= tolerance;
  std::cout << (pass ? "PASS " : "FAIL ") << backend << " Tet10 tangent and constraints\n"
            << "  relative L2 action error: " << action_error << '\n'
            << "  relative L2 diagonal error: " << diagonal_error << '\n'
            << "  relative L2 constrained action error: " << constrained_error << '\n'
            << "  relative L2 constrained transpose error: " << transpose_error << '\n'
            << "  relative L2 constrained diagonal error: " << constrained_diagonal_error << '\n'
            << "  relative L2 eliminated RHS error: " << rhs_error << '\n'
            << "  relative tolerance: " << tolerance << '\n';
  return pass ? 0 : 1;
}
