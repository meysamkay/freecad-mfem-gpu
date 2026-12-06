// SPDX-License-Identifier: MIT
#include "line_elements.hpp"
#include "linear_buckling.hpp"
#include "stability_device.hpp"

#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace linear_buckling;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

void verify_device(const mfem::Vector &in, const mfem::Vector &out, bool cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda) {
    require(cudaDeviceSynchronize() == cudaSuccess, "stability CUDA action failed");
    for (const auto *v : {&in, &out}) {
      require(v->GetMemory().DeviceIsValid(), "stability action did not leave a valid device buffer");
      cudaPointerAttributes attributes{};
      require(cudaPointerGetAttributes(&attributes, v->Read()) == cudaSuccess &&
              attributes.type == cudaMemoryTypeDevice, "stability action did not use CUDA resident vectors");
    }
  }
#else
  (void)in;
  (void)out;
  (void)cuda;
#endif
}

struct Assembly {
  explicit Assembly(int n) : K(n), G(n) {
    K = 0.;
    G = 0.;
  }
  mfem::DenseMatrix K, G;
};

Assembly column() {
  constexpr int elements = 12;
  constexpr double h = 1000. / elements;
  Assembly result(2 * elements);
  const auto K = line_elements::beam_stiffness({0, 0, 0}, {h, 0, 0}, {0, 1, 0},
                                              210000, 80000, {110, 1500, 1500, 2500});
  const auto G = beam_geometric_stiffness(h, 3);
  constexpr int slots[] = {1, 5, 7, 11};
  for (int e = 0; e < elements; ++e) {
    const int last = e + 1 == elements;
    const int map[] = {2 * e - 1, 2 * e, last ? -1 : 2 * e + 1, 2 * e + 2 - last};
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        if (map[i] >= 0 && map[j] >= 0) {
          result.K(map[i], map[j]) += K(slots[i], slots[j]);
          result.G(map[i], map[j]) += G(i, j);
        }
  }
  return result;
}

Assembly plate() {
  constexpr int width = 13, height = 9; // 6 by 4 rectangular cells, each split into two Tri6.
  const auto node = [](int x, int y) { return x + width * y; };
  std::array<std::array<int, 3>, width * height> dofs;
  int size = 0;
  for (int y = 0; y < height; ++y)
    for (int x = 0; x < width; ++x) {
      const bool horizontal = y == 0 || y == height - 1, vertical = x == 0 || x == width - 1;
      dofs[node(x, y)] = {horizontal || vertical ? -1 : size++, vertical ? -1 : size++,
                         horizontal ? -1 : size++};
    }
  Assembly result(size);
  const auto add_triangle = [&](std::array<std::array<int, 2>, 3> vertices, double sign) {
    std::array<tri6::Vector, 3> corners;
    int points[6];
    for (int i = 0; i < 3; ++i) {
      const auto [x, y] = vertices[i];
      const auto [xn, yn] = vertices[(i + 1) % 3];
      corners[i] = {x * (160. / (width - 1)), y * (100. / (height - 1)), 0};
      points[i] = node(x, y);
      points[i + 3] = node((x + xn) / 2, (y + yn) / 2);
    }
    const auto K = shell_kinematics::FlatTri6(corners).stiffness({70000, .3, 5, 0});
    const auto G = plate_geometric_stiffness(corners, {12, 3, 2});
    const double transform[] = {1., sign, sign};
    for (int i = 0; i < 18; ++i)
      for (int j = 0; j < 18; ++j) {
        const int a = dofs[points[i / 3]][i % 3], b = dofs[points[j / 3]][j % 3];
        if (a >= 0 && b >= 0) {
          result.K(a, b) += transform[i % 3] * transform[j % 3] *
                            K(5 * (i / 3) + 2 + i % 3, 5 * (j / 3) + 2 + j % 3);
          if (i % 3 == 0 && j % 3 == 0)
            result.G(a, b) += G(i / 3, j / 3);
        }
      }
  };
  for (int y = 0; y < height - 1; y += 2)
    for (int x = 0; x < width - 1; x += 2) {
      add_triangle({{{x, y}, {x + 2, y}, {x + 2, y + 2}}}, 1);
      add_triangle({{{x + 2, y + 2}, {x, y + 2}, {x, y}}}, -1);
    }
  return result;
}

void pack(const mfem::DenseMatrix &dense, mfem::SparseMatrix &sparse) {
  for (int i = 0; i < dense.Height(); ++i)
    for (int j = 0; j < dense.Width(); ++j)
      if (dense(i, j) != 0.)
        sparse.Add(i, j, dense(i, j));
  sparse.Finalize();
}

double relative_difference(const mfem::Vector &actual, const mfem::Vector &reference) {
  const auto *a = actual.HostRead(), *b = reference.HostRead();
  double error = 0;
  for (int i = 0; i < actual.Size(); ++i) {
    require(std::isfinite(a[i]) && std::isfinite(b[i]), "nonfinite stability action");
    error = std::max(error, std::abs(a[i] - b[i]));
  }
  return error / std::max(1., reference.Normlinf());
}

void compare(const char *name, const Assembly &fixture, bool cuda) {
  const auto cpu = first_modes(fixture.K, fixture.G, 3);
  require(cpu.size() == 3, "CPU reference returned fewer than three positive modes");
  const int n = fixture.K.Height();
  mfem::SparseMatrix K(n), G(n);
  pack(fixture.K, K);
  pack(fixture.G, G);
  const StabilityPencil pencil(K, G);
  mfem::Vector direction(n), out(n), expected(n), geom(n);
  const double factor = .7 * cpu.front().load_factor;
  for (int i = 0; i < n; ++i)
    direction[i] = std::cos(i + .5);
  fixture.K.Mult(direction, expected);
  fixture.G.Mult(direction, geom);
  pencil.elastic(direction, out);
  verify_device(direction, out, cuda);
  const double elastic_error = relative_difference(out, expected);
  pencil.geometric(direction, out);
  verify_device(direction, out, cuda);
  const double geometric_error = relative_difference(out, geom);
  expected.Add(-factor, geom);
  pencil.tangent(factor, direction, out);
  verify_device(direction, out, cuda);
  const double tangent_error = relative_difference(out, expected);
  require(std::max({elastic_error, geometric_error, tangent_error}) <= 1e-12,
          "stability operator action differs from dense CPU");

  // For these small references only, sample the pencil on the active
  // backend, copy the columns to the host, then solve with CPU LAPACK.
  mfem::DenseMatrix sampled_K(n), sampled_G(n);
  mfem::Vector unit(n);
  for (int i = 0; i < n; ++i) {
    auto *values = unit.HostWrite();
    std::fill_n(values, n, 0.);
    values[i] = 1.;
    pencil.elastic(unit, out);
    verify_device(unit, out, cuda);
    std::copy_n(out.HostRead(), n, sampled_K.GetColumn(i));
    pencil.geometric(unit, out);
    verify_device(unit, out, cuda);
    std::copy_n(out.HostRead(), n, sampled_G.GetColumn(i));
  }
  const auto modes = first_modes(sampled_K, sampled_G, 3);
  require(modes.size() == cpu.size(), "operator and dense CPU mode counts differ");
  double max_factor_error = 0, min_correlation = 1, max_residual = 0;
  for (std::size_t i = 0; i < modes.size(); ++i) {
    const auto &mode = modes[i];
    const double alignment = std::abs(mode.shape * cpu[i].shape) / (mode.shape.Norml2() * cpu[i].shape.Norml2());
    require(std::isfinite(alignment), "invalid stability mode shape");
    max_factor_error = std::max(max_factor_error, std::abs(mode.load_factor / cpu[i].load_factor - 1));
    min_correlation = std::min(min_correlation, alignment);
    pencil.elastic(mode.shape, out);
    verify_device(mode.shape, out, cuda);
    const double scale = out.Norml2();
    pencil.tangent(mode.load_factor, mode.shape, out);
    verify_device(mode.shape, out, cuda);
    const double residual = out.Norml2() / scale;
    require(std::isfinite(residual), "invalid stability eigenpair residual");
    max_residual = std::max(max_residual, residual);
    std::cout << name << " mode " << i + 1 << ", factor " << mode.load_factor << ", dense CPU "
              << cpu[i].load_factor << ", correlation " << alignment << ", residual " << residual << '\n';
  }
  std::cout << name << " action errors K " << elastic_error << ", G " << geometric_error << ", tangent "
            << tangent_error << ", max relative factor error " << max_factor_error << ", minimum correlation "
            << min_correlation << ", max residual " << max_residual << ", action counts K " << 1 + n + modes.size()
            << ", G " << 1 + n << ", tangent " << 1 + modes.size() << '\n';
  require(max_factor_error <= 1e-9 && min_correlation >= 1 - 1e-10 && max_residual <= 1e-8,
          "stability eigenpairs differ from CPU");
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 2 ? argv[1] : "";
  require(backend == "cpu" || backend == "debug" || backend == "cuda", "usage: check_stability_device cpu|debug|cuda");
  const bool cuda = backend == "cuda";
  if (cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << ", visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("stability check was built without CUDA");
#endif
  }
  mfem::Device device(argv[1]);
  require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA), "native CUDA backend inactive");
  require(backend != "debug" || mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "debug backend inactive");
  device.Print();
  std::cout << std::setprecision(12);
  compare("Column", column(), cuda);
  compare("Plate", plate(), cuda);
  std::cout << "Stage backends: assembly=cpu, csr_action=" << backend
            << ", column_sampling=" << backend << ", matrix_copy=host, eigensolve=cpu_lapack"
            << ", eigenpair_residual_action=" << backend << '\n'
            << "PASS " << backend << " stability operators and CPU mode parity\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
