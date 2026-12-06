// SPDX-License-Identifier: MIT
#include "line_elements.hpp"
#include "linear_buckling.hpp"

#include <iomanip>
#include <iostream>

namespace {
using namespace linear_buckling;
const double pi = std::acos(-1.);

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

template <std::size_t N>
void assemble(mfem::DenseMatrix &global, const mfem::DenseMatrix &element,
              const std::array<int, N> &map) {
  for (std::size_t i = 0; i < N; ++i)
    for (std::size_t j = 0; j < N; ++j)
      if (map[i] >= 0 && map[j] >= 0)
        global(map[i], map[j]) += element(i, j);
}

struct Comparison {
  double error = 0, shape = 1, residual = 0;

  void compare(const Mode &mode, const mfem::DenseMatrix &K, const mfem::DenseMatrix &G, double factor,
               const mfem::Vector &discrete, const mfem::Vector &analytical) {
    const double correlation = std::abs(discrete * analytical) / (discrete.Norml2() * analytical.Norml2());
    require(std::isfinite(correlation), "invalid buckling mode shape");
    shape = std::min(shape, correlation);
    error = std::max(error, std::abs(mode.load_factor / factor - 1));
    mfem::Vector elastic(K.Height()), geometric(G.Height());
    K.Mult(mode.shape, elastic);
    G.Mult(mode.shape, geometric);
    const double scale = elastic.Norml2();
    elastic.Add(-mode.load_factor, geometric);
    residual = std::max(residual, elastic.Norml2() / scale);
    std::cout << "factor " << mode.load_factor << ", reference " << factor
              << ", transverse shape correlation " << correlation << '\n';
  }
};

Comparison beam(int elements) {
  constexpr double length = 1000, E = 210000, I = 1500, reference_N = 3;
  const double h = length / elements;
  const auto beam = line_elements::beam_stiffness({0, 0, 0}, {h, 0, 0}, {0, 1, 0},
                                                  E, 80000, {110, I, I, 2500});
  constexpr int slots[] = {1, 5, 7, 11}; // Local y displacement and z rotation.
  mfem::DenseMatrix local(4), K(2 * elements), G(2 * elements);
  K = 0.;
  G = 0.;
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      local(i, j) = beam(slots[i], slots[j]);
  const auto geometric = beam_geometric_stiffness(h, reference_N);
  const auto transverse = [elements](int node) { return node == 0 || node == elements ? -1 : 2 * node - 1; };
  for (int e = 0; e < elements; ++e) {
    const std::array<int, 4> map{transverse(e), 2 * e, transverse(e + 1), 2 * (e + 1) - (e + 1 == elements)};
    assemble(K, local, map);
    assemble(G, geometric, map);
  }
  const auto modes = first_modes(K, G, 3);
  require(modes.size() == 3, "expected three Euler column modes");
  Comparison check;
  std::cout << "Pinned Euler column, " << elements << " elements\n";
  for (int i = 0; i < 3; ++i) {
    const double wave = (i + 1) * pi / length;
    mfem::Vector discrete(elements - 1), analytical(elements - 1);
    for (int j = 1; j < elements; ++j) {
      discrete[j - 1] = modes[i].shape[transverse(j)];
      analytical[j - 1] = std::sin(wave * j * h);
    }
    check.compare(modes[i], K, G, E * I * wave * wave / reference_N, discrete, analytical);
  }
  return check;
}

struct PlateWave {
  int m, n;
  double factor;
};

constexpr double a = 160, b = 100, reference_N_per_mm = 12;
constexpr shell_kinematics::Section section{70000, .3, 5, 0};

std::vector<PlateWave> navier_modes() {
  const auto [E, nu, t, offset, shear_factor] = section;
  const double D = E * t * t * t / (12 * (1 - nu * nu));
  const double S = shear_factor * E * t / (2 * (1 + nu));
  std::vector<PlateWave> waves;
  for (int m = 1; m <= 8; ++m)
    for (int n = 1; n <= 8; ++n) {
      const double x = m * pi / a, y = n * pi / b, s = x * x + y * y;
      // The sinusoidal director amplitudes minimize the Mindlin bending
      // and shear energy. The effective bending rigidity is D/(1+D*s/S).
      waves.push_back({m, n, D * s * s / ((1 + D * s / S) * reference_N_per_mm * x * x)});
    }
  std::sort(waves.begin(), waves.end(), [](const auto &x, const auto &y) { return x.factor < y.factor; });
  return waves;
}

Comparison plate(int nx, int ny) {
  const int width = 2 * nx + 1, height = 2 * ny + 1;
  std::vector<std::array<int, 3>> dofs(width * height);
  int size = 0;
  const auto node = [width](int x, int y) { return x + width * y; };
  for (int y = 0; y < height; ++y)
    for (int x = 0; x < width; ++x) {
      const bool vertical = x == 0 || x == width - 1, horizontal = y == 0 || y == height - 1;
      // Hard simply supported edges constrain w and the tangential
      // director change. The free normal director change has zero moment.
      dofs[node(x, y)] = {vertical || horizontal ? -1 : size++, vertical ? -1 : size++,
                         horizontal ? -1 : size++};
    }
  mfem::DenseMatrix K(size), G(size);
  K = 0.;
  G = 0.;
  const double dx = a / (width - 1), dy = b / (height - 1);
  const auto place = [&](std::array<std::array<int, 2>, 3> vertices, double sign) {
    std::array<tri6::Vector, 3> corners;
    std::array<int, 6> points, geometric_map;
    for (int i = 0; i < 3; ++i) {
      const auto [x, y] = vertices[i];
      const auto [next_x, next_y] = vertices[(i + 1) % 3];
      corners[i] = {x * dx, y * dy, 0};
      points[i] = node(x, y);
      points[3 + i] = node((x + next_x) / 2, (y + next_y) / 2);
    }
    const shell_kinematics::FlatTri6 shell(corners);
    const auto full = shell.stiffness(section);
    mfem::DenseMatrix bending(18);
    std::array<int, 18> elastic_map;
    const double rotation_sign[] = {1, sign, sign};
    for (int i = 0; i < 18; ++i) {
      elastic_map[i] = dofs[points[i / 3]][i % 3];
      geometric_map[i / 3] = dofs[points[i / 3]][0];
      for (int j = 0; j < 18; ++j)
        bending(i, j) = rotation_sign[i % 3] * rotation_sign[j % 3] * full(5 * (i / 3) + 2 + i % 3,
                                                                         5 * (j / 3) + 2 + j % 3);
    }
    assemble(K, bending, elastic_map);
    assemble(G, plate_geometric_stiffness(corners, {reference_N_per_mm, 0, 0}), geometric_map);
  };
  for (int y = 0; y < height - 1; y += 2)
    for (int x = 0; x < width - 1; x += 2) {
      place({{{x, y}, {x + 2, y}, {x + 2, y + 2}}}, 1);
      place({{{x + 2, y + 2}, {x, y + 2}, {x, y}}}, -1);
    }
  const auto modes = first_modes(K, G, 3);
  const auto reference = navier_modes();
  require(modes.size() == 3, "expected three plate buckling modes");
  Comparison check;
  std::cout << "Simply supported plate, " << nx << 'x' << ny << " cells, " << size << " free DOFs\n";
  for (int i = 0; i < 3; ++i) {
    const auto wave = reference[i];
    mfem::Vector discrete((width - 2) * (height - 2)), analytical(discrete.Size());
    int row = 0;
    for (int y = 1; y < height - 1; ++y)
      for (int x = 1; x < width - 1; ++x) {
        discrete[row] = modes[i].shape[dofs[node(x, y)][0]];
        analytical[row++] = std::sin(wave.m * pi * x * dx / a) * std::sin(wave.n * pi * y * dy / b);
      }
    std::cout << "Wave (" << wave.m << ", " << wave.n << ") ";
    check.compare(modes[i], K, G, wave.factor, discrete, analytical);
  }
  return check;
}

void check_sign_and_shear() {
  mfem::DenseMatrix K(4);
  K = 0.;
  for (int i = 0; i < 4; ++i)
    K(i, i) = 1;
  require(first_modes(K, beam_geometric_stiffness(10, -10), 3).empty(), "tension gave a positive load factor");
  require(first_modes(K, beam_geometric_stiffness(10, 0), 3).empty(), "zero prestress gave a buckling mode");
  const auto G = plate_geometric_stiffness({{{0, 0, 0}, {4, 0, 0}, {0, 3, 0}}}, {4, 5, 1.5});
  mfem::Vector w(6), force(6);
  const double affine[] = {1, 9, -8, 5, .5, -3.5};
  for (int i = 0; i < 6; ++i)
    w[i] = affine[i];
  G.Mult(w, force);
  require(std::abs(w * force - 258) <= 1e-11, "plate biaxial/shear geometric work differs from affine reference");
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  check_sign_and_shear();
  const auto beam_coarse = beam(12), beam_fine = beam(24);
  const auto plate_coarse = plate(12, 8), plate_fine = plate(18, 12);
  std::cout << "Beam max relative load error " << beam_fine.error << ", minimum correlation " << beam_fine.shape
            << ", max residual " << beam_fine.residual << '\n'
            << "Plate max relative load error " << plate_fine.error << ", minimum correlation " << plate_fine.shape
            << ", max residual " << plate_fine.residual << '\n';
  require(beam_fine.error < beam_coarse.error && beam_fine.error < 1e-4 && beam_fine.shape > .9999 &&
          beam_fine.residual < 1e-8, "Euler buckling load, shape or residual failed");
  require(plate_fine.error < plate_coarse.error && plate_fine.error < .01 && plate_fine.shape > .999 &&
          plate_fine.residual < 1e-8, "plate buckling load, shape or residual failed");
  std::cout << "PASS geometric stiffness and Euler/plate buckling modes\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
