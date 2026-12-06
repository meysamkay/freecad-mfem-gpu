// SPDX-License-Identifier: MIT
#include "tet10_cpu_solve.hpp"

#include <fstream>
#include <iostream>

using job_reader::json;

static mfem::Vector host_action(const mfem::SparseMatrix &matrix, const mfem::Vector &input) {
  const auto *rows = matrix.HostReadI();
  const auto *columns = matrix.HostReadJ();
  const auto *values = matrix.HostReadData();
  const auto *x = input.HostRead();
  mfem::Vector output(matrix.Height());
  auto *y = output.HostWrite();
  for (int i = 0; i < matrix.Height(); ++i) {
    y[i] = 0.0;
    for (int j = rows[i]; j < rows[i + 1]; ++j)
      y[i] += values[j] * x[columns[j]];
  }
  return output;
}

static double relative_error(const mfem::Vector &actual, const mfem::Vector &reference) {
  mfem::Vector difference(actual);
  difference -= reference;
  const double error = difference.Norml2() / reference.Norml2();
  if (!std::isfinite(error))
    throw std::runtime_error("non-finite hex operator parity error");
  return error;
}

template <int N>
static json check_operator(const job_reader::Job &job, const std::string &backend) {
  auto assembled = tet10::assemble_tangent(job);
  const std::size_t csr_bytes =
      sizeof(int) * (std::size_t(assembled.Height()) + 1) +
      (sizeof(int) + sizeof(mfem::real_t)) * assembled.HostReadI()[assembled.Height()];
  tet10::VolumeDeviceResidual<N> op(job);
  const tet10::DeviceConstraints essential(job);
  mfem::ConstrainedOperator constrained(&op, essential.dofs);
  const int size = op.Height();
  mfem::Vector u(size), direction(size), actual(size), diagonal(size), rhs(size), rhs_ref(size);
  auto *displacement = u.HostWrite();
  auto *increment = direction.HostWrite();
  auto *load = rhs.HostWrite();
  auto *reference_load = rhs_ref.HostWrite();
  for (int i = 0; i < size; ++i) {
    displacement[i] = 0.01 * std::sin(i + 0.4);
    increment[i] = std::cos(0.7 * i);
    load[i] = reference_load[i] = std::sin(0.3 * i);
  }
  rhs.UseDevice(true);

  op.Mult(u, actual);
  const double residual = relative_error(actual, host_action(assembled, u));
  op.Mult(direction, actual);
  const double tangent = relative_error(actual, host_action(assembled, direction));
  mfem::Vector diagonal_ref(size);
  op.AssembleDiagonal(diagonal);
  assembled.GetDiag(diagonal_ref);
  const double jacobi = relative_error(diagonal, diagonal_ref);

  tet10::apply_dirichlet(job, assembled, rhs_ref);
  constrained.EliminateRHS(essential.values, rhs);
  constrained.Mult(direction, actual);
  const double constrained_action = relative_error(actual, host_action(assembled, direction));
  const double eliminated_rhs = relative_error(rhs, rhs_ref);
  constexpr double tolerance = 1e-12;
  if (std::max({residual, tangent, jacobi, constrained_action, eliminated_rhs}) > tolerance)
    throw std::runtime_error("hex operator parity tolerance exceeded");
  return {{"backend", backend},
          {"residual_relative_l2", residual},
          {"tangent_relative_l2", tangent},
          {"diagonal_relative_l2", jacobi},
          {"constrained_action_relative_l2", constrained_action},
          {"eliminated_rhs_relative_l2", eliminated_rhs},
          {"assembled_csr_bytes", csr_bytes},
          {"matrix_free_packed_bytes", op.packed_bytes()},
          {"tolerance", tolerance}};
}

int main(int argc, char **argv) {
  try {
    if (argc != 4)
      throw std::runtime_error(
          "usage: check_hex8_device job.json cpu|cuda matrix-free.result.json");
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
      throw std::runtime_error("CUDA unavailable: built against CPU MFEM");
#endif
    }
    mfem::Device device(backend.c_str());
    device.Print();
    if (backend == "cuda" && !mfem::Device::Allows(mfem::Backend::CUDA))
      throw std::runtime_error("native CUDA backend was not enabled");

    std::ifstream input(argv[1]);
    const auto job = job_reader::read(input);
    const auto errors = job.element_type == job_reader::ElementType::hex27
                            ? check_operator<27>(job, backend)
                            : check_operator<8>(job, backend);
    std::cout << errors.dump() << '\n';
    volatile std::sig_atomic_t cancelled = 0;
    std::ofstream result(argv[3]);
    result << tet10::solve(job, cancelled, true).dump(2) << '\n';
    if (!result)
      throw std::runtime_error("cannot write the matrix-free hex result");
    return 0;
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 2;
  }
}
