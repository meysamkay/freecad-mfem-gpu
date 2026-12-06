// SPDX-License-Identifier: MIT
#include "tet10_mixed.hpp"
#include "tri6_surface.hpp"

#include <fstream>
#include <iostream>

namespace {
using tet10::Jacobian;
using tet10::Point;

mfem::Vector exterior_force(const job_reader::Job &job, const Jacobian &piola) {
  // The fourth face of both elements is the shared curved face. It contributes no net load.
  constexpr int faces[3][6] = {{1, 2, 3, 7, 9, 8}, {0, 3, 2, 6, 9, 5}, {0, 1, 3, 4, 8, 6}};
  mfem::Vector result(tet10::dof_count(job));
  result = 0.0;
  for (const auto &element : job.elements) {
    const auto nodes = tet10::element_coordinates(job, element);
    for (const auto &face : faces) {
      tri6::Nodes surface;
      for (int a = 0; a < 6; ++a)
        surface[a] = nodes[face[a]];
      const auto &rule = tri6::surface_rule();
      for (int q = 0; q < rule.GetNPoints(); ++q) {
        const auto &point = rule.IntPoint(q);
        const auto value = tri6::evaluate_surface(surface, point.x, point.y);
        const auto force = tet10::neo_hookean::multiply(piola, value.area_vector);
        for (int a = 0; a < 6; ++a)
          for (int d = 0; d < 3; ++d)
            result(3 * element.nodes[face[a]].get<int>() + d) +=
                point.weight * value.shape[a] * force[d];
      }
    }
  }
  return result;
}

double error(mfem::Vector actual, const mfem::Vector &expected) {
  actual -= expected;
  return actual.Normlinf();
}
} // namespace

int main(int argc, char **argv) {
  if (argc != 2)
    throw std::runtime_error("usage: check_tet10_mixed curved_tet10_v2.json");
  std::ifstream input(argv[1]);
  auto patch = job_reader::read(input).input;
  patch.erase("boundary_faces");
  for (const Point &point :
       {Point{0, 0, -1}, Point{0, 0, -0.5}, Point{0, 0.5, -0.5}, Point{0.5, 0, -0.5}})
    patch["nodes"].push_back(point);
  patch["elements"].push_back(
      {{"type", "tet10"}, {"nodes", {0, 2, 1, 10, 5, 4, 11, 7, 12, 13}}, {"region", 7}});
  const auto job = job_reader::read(std::move(patch));
  const auto &material = *job.region_materials.at(7).isotropic();
  const auto mu = material.shear_modulus(), lambda = material.first_lame_parameter();
  const auto size = tet10::dof_count(job);

  using tet10::mixed::ResidualOperator;
  const ResidualOperator incompressible(job, 0.0), finite(job, 1 / lambda);
  const auto &vertices = finite.pressure_nodes();
  if (vertices != std::vector<int>{0, 1, 2, 3, 10})
    throw std::runtime_error("P1 pressure nodes must be the unique Tet10 corners");
  mfem::Vector u(size), current(size), p(static_cast<int>(vertices.size()));
  u = 0.0;
  constexpr double constant = -7.0;
  p = constant;
  const auto hydrostatic = incompressible.evaluate(u, p);
  const Jacobian hydro_piola{{{constant, 0, 0}, {0, constant, 0}, {0, 0, constant}}};
  const double hydro_error = error(hydrostatic.displacement, exterior_force(job, hydro_piola));
  const double hydro_volume_error = hydrostatic.pressure.Normlinf();

  constexpr double stretch = 1.17, shear = 0.2;
  for (int i = 0; i < size; i += 3) {
    const auto x = job.input.at("nodes").at(i / 3).get<Point>();
    u(i) = (stretch - 1) * x[0] + shear * x[1];
    u(i + 1) = u(i + 2) = 0;
    for (int d = 0; d < 3; ++d)
      current(i + d) = x[d] + u(i + d);
  }
  const double log_j = std::log(stretch), pressure = lambda * log_j;
  p = pressure;
  const auto compatible = finite.evaluate(u, p);
  const double q = pressure - mu;
  const Jacobian piola{{{mu * stretch + q / stretch, -q * shear / stretch, 0},
                        {mu * shear, mu + q, 0}, {0, 0, mu + q}}};
  const double patch_error = error(compatible.displacement, exterior_force(job, piola));
  const double patch_volume_error = compatible.pressure.Normlinf();
  const double primal_error =
      error(compatible.displacement, tet10::neo_hookean::assemble(job, u, false).residual);

  // Both reference curved maps have det J = 1. Integrate the P1 mass and constant mode exactly.
  const double offsets[] = {-5, 9, 17, -23, 31};
  mfem::Vector expected(p.Size());
  expected = 0.0;
  for (int a = 0; a < p.Size(); ++a)
    p(a) += offsets[a];
  double expected_work = 0.0;
  for (const auto &element : job.elements) {
    int pressure_dofs[4];
    double sum = 0.0;
    for (int a = 0; a < 4; ++a) {
      const int node = element.nodes[a].get<int>();
      pressure_dofs[a] = std::find(vertices.begin(), vertices.end(), node) - vertices.begin();
      sum += offsets[pressure_dofs[a]];
    }
    for (const int a : pressure_dofs)
      expected(a) -= (sum + offsets[a]) / (120.0 * lambda);
    // For a virtual dilation of the current configuration, delta log J = 3.
    expected_work += sum / 8.0;
  }
  auto varied = finite.evaluate(u, p);
  const double mass_error = error(varied.pressure, expected);
  varied.displacement -= compatible.displacement;
  const double work_error = std::abs(varied.displacement * current - expected_work);

  constexpr double force_tolerance = 1e-10, volume_tolerance = 1e-12, work_tolerance = 1e-10;
  const bool pass = std::max({hydro_error, patch_error, primal_error}) <= force_tolerance &&
                    std::max({hydro_volume_error, patch_volume_error, mass_error}) <= volume_tolerance &&
                    work_error <= work_tolerance;
  std::cout << (pass ? "PASS " : "FAIL ") << "Tet10 Taylor-Hood mixed residual\n"
            << "  hydrostatic force error [N]: " << hydro_error << '\n'
            << "  incompressible pressure residual [mm^3]: " << hydro_volume_error << '\n'
            << "  affine mixed force error [N]: " << patch_error << '\n'
            << "  affine mixed pressure residual [mm^3]: " << patch_volume_error << '\n'
            << "  displacement-only parity error [N]: " << primal_error << '\n'
            << "  nonconstant P1 pressure mass error [mm^3]: " << mass_error << '\n'
            << "  nonconstant pressure virtual work error [N mm]: " << work_error << '\n';
  return pass ? 0 : 1;
}
