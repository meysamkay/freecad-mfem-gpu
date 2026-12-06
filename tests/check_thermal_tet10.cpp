// SPDX-License-Identifier: MIT
#include "thermal_tet10.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <nlohmann/json.hpp>

namespace {
using json = nlohmann::json;
constexpr double conductivity = .8, capacity = 3.2;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

struct Cell {
  mfem::Array<int> dofs = mfem::Array<int>(10);
  tet10::Nodes geometry;
};

struct Mesh {
  explicit Mesh(const char *path) {
    std::ifstream file(path);
    const auto input = json::parse(file);
    points = input.at("nodes").get<std::vector<tet10::Point>>();
    boundary.resize(points.size());
    for (const auto &bc : input.at("dirichlet"))
      boundary.at(bc.at("node").get<std::size_t>()) = true;
    for (const auto &row : input.at("elements")) {
      const auto ids = row.at("nodes").get<std::array<int, 10>>();
      Cell cell;
      for (int i = 0; i < 10; ++i) {
        cell.dofs[i] = ids[i];
        cell.geometry[i] = points.at(ids[i]);
      }
      cells.push_back(std::move(cell));
    }
  }

  int size() const { return static_cast<int>(points.size()); }
  std::vector<tet10::Point> points;
  std::vector<Cell> cells;
  std::vector<bool> boundary;
};

struct Assembly {
  explicit Assembly(const Mesh &mesh) : K(mesh.size()), C(mesh.size()) {
    for (const auto &cell : mesh.cells) {
      const auto operators = thermal::conduction_capacity(cell.geometry, conductivity, capacity);
      K.AddSubMatrix(cell.dofs, cell.dofs, operators.conduction_W_per_K);
      C.AddSubMatrix(cell.dofs, cell.dofs, operators.capacity_J_per_K);
    }
    K.Finalize();
    C.Finalize();
    mfem::Vector uniform(mesh.size()), action(mesh.size());
    uniform = 1.;
    K.Mult(uniform, action);
    require(action.Normlinf() <= 1e-12, "Uniform temperature produced conduction");
    C.Mult(uniform, action);
    require(std::abs(uniform * action - capacity) <= 1e-11, "Heat capacity differs from the unit-volume reference");
  }
  mfem::SparseMatrix K, C;
};

class DirichletSolve {
public:
  DirichletSolve(const mfem::SparseMatrix &matrix, const std::vector<bool> &boundary)
      : matrix_(matrix), map_(boundary.size(), -1),
        reduced_(matrix.Height() - static_cast<int>(std::count(boundary.begin(), boundary.end(), true))) {
    for (int i = 0; i < matrix.Height(); ++i)
      if (!boundary[i]) {
        map_[i] = static_cast<int>(free_.size());
        free_.push_back(i);
      }
    for (int i : free_) {
      const auto *columns = matrix.GetRowColumns(i);
      const auto *values = matrix.GetRowEntries(i);
      for (int slot = 0; slot < matrix.RowSize(i); ++slot) {
        const int j = map_[columns[slot]];
        if (j >= 0)
          reduced_.Add(map_[i], j, values[slot]);
      }
    }
    reduced_.Finalize();
  }

  void solve(const mfem::Vector &rhs, mfem::Vector &temperature) const {
    for (int row : free_)
      temperature[row] = 0.;
    mfem::Vector applied(matrix_.Height()), r(reduced_.Height()), x(r.Size()), residual(r.Size());
    matrix_.Mult(temperature, applied);
    for (std::size_t j = 0; j < free_.size(); ++j)
      r[j] = rhs[free_[j]] - applied[free_[j]];
    x = 0.;
    require(r.CheckFinite() == 0, "Nonfinite reduced thermal load");
    mfem::CG(reduced_, r, x, -1, 2000, 1e-26, 0.);
    reduced_.Mult(x, residual);
    residual -= r;
    require(residual.Normlinf() <= 1e-10 * std::max(1., r.Normlinf()), "Thermal linear solve residual exceeds tolerance");
    for (std::size_t j = 0; j < free_.size(); ++j)
      temperature[free_[j]] = x[j];
  }

private:
  const mfem::SparseMatrix &matrix_;
  std::vector<int> map_, free_;
  mfem::SparseMatrix reduced_;
};

template <typename Source>
mfem::Vector load(const Mesh &mesh, const Source &source) {
  mfem::Vector rhs(mesh.size());
  rhs = 0.;
  for (const auto &cell : mesh.cells)
    rhs.AddElementVector(cell.dofs, thermal::volume_source(cell.geometry, source));
  return rhs;
}

template <typename Exact>
double l2_error(const Mesh &mesh, const mfem::Vector &temperature, const Exact &exact) {
  double error = 0;
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::TETRAHEDRON, 12);
  for (const auto &cell : mesh.cells)
    for (int q = 0; q < rule.GetNPoints(); ++q) {
      const auto &p = rule.IntPoint(q);
      const auto basis = tet10::evaluate_basis(p.x, p.y, p.z);
      const double det = tet10::determinant(tet10::jacobian_from_basis(cell.geometry, basis));
      tet10::Point physical{};
      double value = 0.;
      for (int i = 0; i < 10; ++i) {
        value += basis.values[i] * temperature[cell.dofs[i]];
        for (int d = 0; d < 3; ++d)
          physical[d] += basis.values[i] * cell.geometry[i][d];
      }
      const double difference = value - exact(physical);
      error += p.weight * det * difference * difference;
    }
  return std::sqrt(error);
}

double steady(const Mesh &mesh, const Assembly &assembled) {
  const auto exact = [](const tet10::Point &p) { return p[2] * p[2] * p[2]; };
  const auto rhs = load(mesh, [](const tet10::Point &p) { return -6 * conductivity * p[2]; });
  mfem::Vector state(mesh.size());
  for (int i = 0; i < mesh.size(); ++i)
    state[i] = mesh.boundary[i] ? exact(mesh.points[i]) : 0.;
  DirichletSolve(assembled.K, mesh.boundary).solve(rhs, state);
  const double error = l2_error(mesh, state, exact);
  std::cout << "Steady " << mesh.cells.size() << " curved cells, L2 error " << error << " K mm^1.5\n";
  return error;
}

double transient(const Mesh &mesh, const Assembly &assembled, int steps) {
  const auto exact = [](const tet10::Point &p) { return p[0] * (1 - p[0]); };
  const auto initial_source = load(mesh, [&](const tet10::Point &p) { return 2 * conductivity - capacity * exact(p); });
  const double dt = 1. / steps;
  const std::unique_ptr<mfem::SparseMatrix> effective(mfem::Add(1., assembled.K, 1. / dt, assembled.C));
  const DirichletSolve solve(*effective, mesh.boundary);
  mfem::Vector state(mesh.size()), rhs(mesh.size());
  for (int i = 0; i < mesh.size(); ++i)
    state[i] = exact(mesh.points[i]);
  for (int step = 1; step <= steps; ++step) {
    assembled.C.Mult(state, rhs);
    rhs /= dt;
    const double factor = std::exp(-step * dt);
    rhs.Add(factor, initial_source);
    for (int i = 0; i < mesh.size(); ++i)
      if (mesh.boundary[i])
        state[i] = factor * exact(mesh.points[i]);
    solve.solve(rhs, state);
  }
  const double error = l2_error(mesh, state, [&](const auto &p) { return std::exp(-1.) * exact(p); });
  std::cout << "Transient " << steps << " backward Euler steps, L2 error " << error << " K mm^1.5\n";
  return error;
}
} // namespace

int main(int argc, char **argv) try {
  require(argc == 4, "usage: check_thermal_tet10 coarse.job.json medium.job.json fine.job.json");
  std::cout << std::setprecision(12);
  const Mesh coarse(argv[1]), medium(argv[2]), fine(argv[3]);
  const Assembly coarse_assembly(coarse), medium_assembly(medium), fine_assembly(fine);
  const double c = steady(coarse, coarse_assembly), m = steady(medium, medium_assembly), f = steady(fine, fine_assembly);
  require(c / m >= 7.0 && m / f >= 7.0 && m / f <= 9.0 && f <= 1e-4, "Steady P2 convergence failed");
  const double t8 = transient(coarse, coarse_assembly, 8), t16 = transient(coarse, coarse_assembly, 16),
               t32 = transient(coarse, coarse_assembly, 32);
  require(t8 / t16 >= 1.8 && t16 / t32 >= 1.8 && t16 / t32 <= 2.1 && t32 <= 2e-4,
          "Transient backward Euler convergence failed");
  std::cout << "PASS curved Tet10 thermal conduction, capacity and manufactured convergence\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
