// SPDX-License-Identifier: MIT
#include "tet10_neo_hookean.hpp"
#include "tri6_surface.hpp"

#include <fstream>
#include <iostream>

namespace {
using tet10::Point;
using tet10::neo_hookean::assemble;

const double rotation[3][3] = {{0.36, -0.8, 0.48}, {0.48, 0.6, 0.64}, {-0.8, 0, 0.6}};

mfem::Vector rotate(const mfem::Vector &v) {
  mfem::Vector result(v.Size());
  result = 0.0;
  for (int n = 0; n < v.Size(); n += 3)
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        result(n + i) += rotation[i][j] * v(n + j);
  return result;
}

mfem::Vector superpose(const mfem::Vector &x, const mfem::Vector &u) {
  mfem::Vector current(x);
  current += u;
  auto rotated = rotate(current);
  rotated -= x;
  const Point shift{0.17, -0.34, 0.53};
  for (int i = 0; i < x.Size(); ++i)
    rotated(i) += shift[i % 3];
  return rotated;
}

mfem::Vector action(const mfem::SparseMatrix &tangent, const mfem::Vector &direction) {
  mfem::Vector result(direction.Size());
  tangent.Mult(direction, result);
  return result;
}

double relative_error(mfem::Vector value, const mfem::Vector &reference) {
  value -= reference;
  return value.Norml2() / reference.Norml2();
}

double affine_force_error(const job_reader::Job &job) {
  const auto nodes = tet10::element_coordinates(job, job.elements.front());
  const auto &material = *job.region_materials.at(7).isotropic();
  const double mu = material.shear_modulus(), lambda = material.first_lame_parameter();
  constexpr double stretch = 1.23;
  const double q = lambda * std::log(stretch) - mu;
  const Point piola{mu * stretch + q / stretch, mu + q, mu + q};
  tet10::ElementVector u{}, expected{};
  for (int i = 0; i < 10; ++i)
    u[i][0] = (stretch - 1) * nodes[i][0];
  constexpr int faces[4][6] = {
      {1, 2, 3, 7, 9, 8}, {0, 3, 2, 6, 9, 5}, {0, 1, 3, 4, 8, 6}, {0, 2, 1, 5, 7, 4}};
  const auto &rule = tri6::surface_rule();
  for (const auto &face : faces) {
    tri6::Nodes surface;
    for (int i = 0; i < 6; ++i)
      surface[i] = nodes[face[i]];
    for (int q_index = 0; q_index < rule.GetNPoints(); ++q_index) {
      const auto &point = rule.IntPoint(q_index);
      const auto values = tri6::evaluate_surface(surface, point.x, point.y);
      for (int i = 0; i < 6; ++i)
        for (int d = 0; d < 3; ++d)
          expected[face[i]][d] += point.weight * values.shape[i] * piola[d] * values.area_vector[d];
    }
  }
  const auto residual = tet10::neo_hookean::evaluate_element(nodes, u, material);
  double error = 0.0;
  for (int i = 0; i < 10; ++i)
    for (int d = 0; d < 3; ++d)
      error = std::max(error, std::abs(residual[i][d] - expected[i][d]));
  return error;
}
} // namespace

int main(int argc, char **argv) {
  if (argc != 2)
    throw std::runtime_error("usage: check_tet10_neo_hookean curved_tet10_v2.json");
  std::ifstream file(argv[1]);
  const auto single = job_reader::read(file);
  const double affine_error = affine_force_error(single);
  auto input = single.input;
  input.erase("boundary_faces");
  for (const Point &point :
       {Point{0, 0, -1}, Point{0, 0, -0.5}, Point{0, 0.5, -0.5}, Point{0.5, 0, -0.5}})
    input["nodes"].push_back(point);
  input["elements"].push_back(
      {{"type", "tet10"}, {"nodes", {0, 2, 1, 10, 5, 4, 11, 7, 12, 13}}, {"region", 11}});
  input.erase("material");
  input["region_materials"] = {{{"region", 7}, {"young_modulus", 1000}, {"poisson_ratio", 0.3}},
                               {{"region", 11}, {"young_modulus", 1500}, {"poisson_ratio", 0.25}}};
  const auto job = job_reader::read(std::move(input));
  const int size = tet10::dof_count(job);
  mfem::Vector x(size), u(size), direction(size), zero(size), inverted(size);
  zero = 0.0;
  inverted = 0.0;
  for (int i = 0; i < size; i += 3) {
    const auto p = job.input.at("nodes").at(i / 3).get<Point>();
    for (int d = 0; d < 3; ++d) {
      x(i + d) = p[d];
      u(i + d) = 0.14 * p[d] + 0.02 * std::sin(i + d + 0.4);
      direction(i + d) = std::cos(1.3 * (i + d) + 0.2);
    }
    inverted(i) = -2 * p[0];
  }
  const double rigid = assemble(job, superpose(x, zero), false).residual.Norml2();
  const auto original = assemble(job, u, true);
  const auto rotated = assemble(job, superpose(x, u), true);
  const auto tangent_action = action(*original.tangent, direction);
  const double objective_force = relative_error(rotated.residual, rotate(original.residual));
  const double objective_tangent =
      relative_error(action(*rotated.tangent, rotate(direction)), rotate(tangent_action));
  const auto differences = [&](double h) {
    mfem::Vector plus(u), minus(u);
    plus.Add(h, direction);
    minus.Add(-h, direction);
    auto derivative = assemble(job, plus, false).residual;
    derivative -= assemble(job, minus, false).residual;
    derivative /= 2 * h;
    return relative_error(std::move(derivative), tangent_action);
  };
  const double coarse = differences(1e-4), fine = differences(1e-6);
  const double linear_limit = relative_error(action(*assemble(job, zero, true).tangent, direction),
                                             action(tet10::assemble_tangent(job), direction));
  bool rejected = false;
  try {
    assemble(job, inverted, true);
  } catch (const std::runtime_error &error) {
    rejected =
        std::string(error.what()).find("elements[0]: deformed geometry") != std::string::npos;
  }

  constexpr double force_tolerance = 1e-10, objective_tolerance = 1e-12, tangent_tolerance = 1e-8;
  const bool pass =
      affine_error <= force_tolerance && rigid <= force_tolerance &&
      objective_force <= objective_tolerance && objective_tangent <= objective_tolerance &&
      linear_limit <= objective_tolerance && fine <= tangent_tolerance && fine < coarse && rejected;
  std::cout << (pass ? "PASS" : "FAIL") << " Tet10 finite-strain neo-Hookean CPU assembly\n"
            << "  affine force max component error [N]: " << affine_error << '\n'
            << "  rigid rotation residual L2 [N]: " << rigid << '\n'
            << "  superposed rotation residual relative L2: " << objective_force << '\n'
            << "  superposed rotation tangent relative L2: " << objective_tangent << '\n'
            << "  tangent finite difference relative L2 at 1e-4 and 1e-6 mm: " << coarse << ", "
            << fine << '\n'
            << "  small-strain tangent relative L2: " << linear_limit << '\n'
            << "  inverted deformation rejected: " << rejected << '\n';
  return pass ? 0 : 1;
}
