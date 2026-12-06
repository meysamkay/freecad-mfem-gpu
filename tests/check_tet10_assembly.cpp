// SPDX-License-Identifier: MIT
#include "tet10_assembly.hpp"

#include <fstream>
#include <iostream>
#include <sstream>

static mfem::Vector assembled_residual(const job_reader::Job &job, const mfem::Vector &values) {
  mfem::Vector result(values.Size());
  result = 0.0;
  for (const auto &element : job.elements) {
    tet10::Nodes nodes;
    tet10::ElementVector displacements;
    for (int i = 0; i < 10; ++i) {
      const int node = element.nodes[i].get<int>();
      nodes[i] = job.input.at("nodes").at(node).get<tet10::Point>();
      for (int d = 0; d < 3; ++d)
        displacements[i][d] = values(3 * node + d);
    }
    const auto &material = job.region_materials.at(element.region.get<int>());
    const auto residual = tet10::elastic_residual(nodes, displacements, material);
    for (int i = 0; i < 10; ++i)
      for (int d = 0; d < 3; ++d)
        result(3 * element.nodes[i].get<int>() + d) += residual[i][d];
  }
  return result;
}

int main(int argc, char **argv) {
  if (argc != 2)
    throw std::runtime_error("usage: check_tet10_assembly curved_tet10_v2.json");
  std::ifstream file(argv[1]);
  auto input = job_reader::read(file).input;
  input.erase("boundary_faces");
  for (const tet10::Point &point : {tet10::Point{0, 0, -1}, tet10::Point{0, 0, -0.5},
                                    tet10::Point{0, 0.5, -0.5}, tet10::Point{0.5, 0, -0.5}})
    input["nodes"].push_back(point);
  input["elements"].push_back(
      {{"type", "tet10"}, {"nodes", {0, 2, 1, 10, 5, 4, 11, 7, 12, 13}}, {"region", 11}});
  input.erase("material");
  input["region_materials"] = {{{"region", 7}, {"young_modulus", 1000}, {"poisson_ratio", 0.3}},
                               {{"region", 11}, {"young_modulus", 1440}, {"poisson_ratio", 0.2}}};
  input["dirichlet"].push_back({{"node", 7}, {"component", 0}, {"value", 0.0125}});
  input["dirichlet"].push_back({{"node", 11}, {"component", 2}, {"value", -0.01875}});
  std::istringstream stream(input.dump());
  const auto job = job_reader::read(stream);
  const auto tangent = tet10::assemble_tangent(job);

  const int size = tangent.Height();
  mfem::Vector target(size), direction(size), action(size);
  for (int i = 0; i < size; ++i) {
    target(i) = 0.01 * std::sin(i + 0.4);
    direction(i) = std::cos(1.3 * i + 0.2);
  }
  for (const auto &entry : input.at("dirichlet"))
    target(3 * entry.at("node").get<int>() + entry.at("component").get<int>()) =
        entry.at("value").get<double>();
  constexpr double step = 1e-5;
  mfem::Vector plus(target), minus(target);
  plus.Add(step, direction);
  minus.Add(-step, direction);
  mfem::Vector difference = assembled_residual(job, plus);
  difference -= assembled_residual(job, minus);
  difference /= 2.0 * step;
  tangent.Mult(direction, action);
  const double action_norm = action.Norml2();
  action -= difference;
  const double action_error = action.Norml2() / action_norm;

  mfem::SparseMatrix constrained(tangent);
  mfem::Vector rhs = assembled_residual(job, target);
  tet10::apply_dirichlet(job, constrained, rhs);
  for (const int dof : {3 * 7, 3 * 11 + 2}) {
    mfem::Vector unit(size), image(size);
    unit = 0.0;
    unit(dof) = 1.0;
    constrained.Mult(unit, image);
    image -= unit;
    const double column_error = image.Normlinf();
    constrained.MultTranspose(unit, image);
    image -= unit;
    if (column_error != 0.0 || image.Normlinf() != 0.0 || rhs(dof) != target(dof))
      throw std::runtime_error("midside Dirichlet row, column or RHS was not pinned");
  }

  mfem::Vector solution(size);
  solution = 0.0;
  mfem::CGSolver solver;
  solver.SetOperator(constrained);
  solver.SetRelTol(1e-13);
  solver.SetMaxIter(300);
  solver.SetPrintLevel(0);
  solver.Mult(rhs, solution);
  solution -= target;
  const double displacement_error = solution.Normlinf();
  const double midside_error = std::max(std::abs(solution(3 * 7)), std::abs(solution(3 * 11 + 2)));

  auto duplicate = job;
  duplicate.input["dirichlet"].push_back(input.at("dirichlet").back());
  bool rejected_duplicate = false;
  try {
    tet10::apply_dirichlet(duplicate, constrained, rhs);
  } catch (const std::runtime_error &error) {
    rejected_duplicate =
        std::string(error.what()).find("duplicate prescribed DOF") != std::string::npos;
  }

  const bool pass = action_norm > 0.0 && action_error <= 1e-9 && solver.GetConverged() &&
                    displacement_error <= 1e-10 && midside_error <= 1e-12 && rejected_duplicate;
  std::cout << (pass ? "PASS" : "FAIL") << " two-element curved Tet10 assembly\n"
            << "  tangent action relative L2 error: " << action_error << " (tol 1e-9)\n"
            << "  solved displacement max error: " << displacement_error << " mm (tol 1e-10)\n"
            << "  pinned midside max error: " << midside_error << " mm (tol 1e-12)\n";
  return pass ? 0 : 1;
}
