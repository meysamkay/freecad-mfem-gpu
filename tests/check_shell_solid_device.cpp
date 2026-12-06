// SPDX-License-Identifier: MIT
#include "shell_device.hpp"
#include "shell_laminate.hpp"
#include "tet10_elasticity.hpp"

#include <nlohmann/json.hpp>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace shell_kinematics;
using json = nlohmann::json;
namespace mpc = multipoint_constraints;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

void check_residency(const mfem::Vector &x, const mfem::Vector &y, bool cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda)
    for (const auto *pointer : {x.Read(), y.Read()}) {
      cudaPointerAttributes attributes{};
      require(cudaPointerGetAttributes(&attributes, pointer) == cudaSuccess && attributes.type == cudaMemoryTypeDevice,
              "shell/solid action vectors are not CUDA resident");
    }
#else
  (void)x;
  (void)y;
  (void)cuda;
#endif
}

double difference(const mfem::Vector &a, const mfem::Vector &b, int first, int last) {
  const auto *x = a.HostRead(), *y = b.HostRead();
  double error = 0;
  for (int i = first; i < last; ++i) {
    require(std::isfinite(x[i]) && std::isfinite(y[i]), "nonfinite shell/solid result");
    error = std::max(error, std::abs(x[i] - y[i]));
  }
  return error;
}

std::vector<Ply> read_plies(const json &section) {
  std::vector<Ply> plies;
  for (const auto &p : section.at("plies"))
    plies.push_back({p.at("thickness_mm"), p.at("angle_rad"), p.at("E1_MPa"), p.at("E2_MPa"),
                     p.at("nu12"), p.at("G12_MPa"), p.at("G13_MPa"), p.at("G23_MPa")});
  return plies;
}

json solve(const json &input, std::string_view backend) {
  constexpr int translations = 30, dofs = 42;
  constexpr int face[] = {0, 1, 2, 4, 7, 5}; // Tri6 edge order 01, 12, 20.
  const auto nodes = input.at("nodes_mm").get<tet10::Nodes>();
  tet10::validate_geometry(nodes);
  const auto &section = input.at("section");
  const auto ids = input.at("node_ids").get<std::array<int, 10>>();
  json face_ids = json::array();
  for (int i : face)
    face_ids.push_back(ids[i]);
  require(section.at("face_node_ids") == face_ids, "fixture expects the ordered Tri6 nodes of the shared face");
  const Laminate laminate(read_plies(section), section.at("offset_mm"), section.at("shear_factor"));
  const FlatTri6 shell({{nodes[0], nodes[1], nodes[2]}});
  require(shell.axes()[0] == tri6::Vector{1, 0, 0} && shell.axes()[1] == tri6::Vector{0, 1, 0},
          "fixture needs the shell local frame aligned to XY");
  for (int i = 0; i < 3; ++i)
    for (int d = 0; d < 3; ++d)
      require(nodes[face[i + 3]][d] == .5 * (nodes[i][d] + nodes[(i + 1) % 3][d]),
              "fixture requires a flat shell and matching affine solid midsides");
  const linear_elastic::Material material(linear_isotropic::Material(2100, .27));
  std::vector<ShellSolidElement> elements{
      {{}, tet10::elastic_tangent(nodes, material)}, {{}, shell.stiffness_from_section(laminate.stiffness())}};
  for (int i = 0; i < translations; ++i)
    elements[0].dofs[i] = i;
  for (int i = 0; i < 6; ++i) {
    for (int d = 0; d < 3; ++d)
      elements[1].dofs[5 * i + d] = 3 * face[i] + d;
    for (int d = 0; d < 2; ++d)
      elements[1].dofs[5 * i + 3 + d] = translations + 2 * i + d;
  }

  // The shell and solid share all six interface translations. Only the
  // shell has director DOFs. Clamp the four solid nodes off the interface.
  std::vector<mpc::Equation> constraints;
  for (int node : {3, 6, 8, 9})
    for (int d = 0; d < 3; ++d)
      constraints.push_back({3 * node + d, {}});
  const mpc::Elimination elimination(dofs, constraints);
  mfem::DenseMatrix assembled(dofs);
  assembled = 0.;
  for (const auto &entry : elements)
    for (int i = 0; i < 30; ++i)
      for (int j = 0; j < 30; ++j)
        assembled(entry.dofs[i], entry.dofs[j]) += entry.stiffness(i, j);

  const ShellSolidOperator full(dofs, elements);
  const line_elements::device::ReducedOperator reduced(full, elimination);
  mfem::Vector load(dofs), state(dofs), forces(dofs), expected(dofs), direction(dofs);
  load = 0.;
  load[3 * face[4] + 2] = -10.;
  for (int i = 0; i < dofs; ++i)
    direction[i] = .01 * std::sin(i + 1.);
  assembled.Mult(direction, expected);
  full.Mult(direction, forces);
  check_residency(direction, forces, backend == "cuda");
  const double action_force = difference(forces, expected, 0, translations);
  const double action_moment = difference(forces, expected, translations, dofs);
  require(action_force <= 1e-9 && action_moment <= 1e-9, "shell/solid device action differs from CPU");

  const auto reference = elimination.reduce(assembled, load);
  mfem::Vector cpu(reduced.Width()), result(reduced.Width()), rhs(reduced.Width());
  mfem::DenseMatrixInverse(reference.stiffness, true).Mult(reference.load.HostRead(), cpu.HostWrite());
  const auto cpu_state = elimination.expand(cpu);
  reduced.reduce_load(load, rhs);
  require(difference(rhs, reference.load, 0, rhs.Size()) <= 1e-12, "reduced shell/solid load differs from CPU");
  // Materialize the small reduced reference from backend actions. Factor
  // this matrix on the host, independently of the directly assembled CPU matrix.
  mfem::DenseMatrix sampled(reduced.Width());
  mfem::Vector unit(reduced.Width()), column(reduced.Width());
  for (int j = 0; j < reduced.Width(); ++j) {
    auto *entry = unit.HostWrite();
    std::fill_n(entry, unit.Size(), 0.);
    entry[j] = 1.;
    reduced.Mult(unit, column);
    check_residency(unit, column, backend == "cuda");
    std::copy_n(column.HostRead(), column.Size(), sampled.GetColumn(j));
  }
  mfem::DenseMatrixInverse(sampled, true).Mult(rhs.HostRead(), result.HostWrite());
  reduced.expand(result, state);
  const double displacement = difference(state, cpu_state, 0, translations);
  const double rotation = difference(state, cpu_state, translations, dofs);
  mfem::Vector device_residual(reference.load.Size());
  reduced.Mult(result, device_residual);
  device_residual -= rhs;
  const double residual = device_residual.Normlinf();
  require(residual <= 1e-9, "recomputed reduced shell/solid residual exceeds 1e-9");
  require(displacement <= 1e-11 && rotation <= 1e-11, "shell/solid solution differs from CPU");
  full.Mult(state, forces);
  check_residency(state, forces, backend == "cuda");
  assembled.Mult(cpu_state, expected);
  forces -= load;
  expected -= load;
  const auto reactions = elimination.reactions(forces);
  const auto cpu_reactions = elimination.reactions(expected);
  double reaction_error = 0;
  tri6::Vector balance{0, 0, -10};
  for (std::size_t i = 0; i < constraints.size(); ++i) {
    reaction_error = std::max(reaction_error, std::abs(reactions[i] - cpu_reactions[i]));
    balance[constraints[i].dependent % 3] += reactions[i];
  }
  double balance_error = 0;
  for (double value : balance)
    balance_error = std::max(balance_error, std::abs(value));
  require(reaction_error <= 1e-9 && balance_error <= 1e-9, "shell/solid reactions or force balance failed");

  const auto B = shell.strain_operator(1. / 3, 1. / 3);
  mfem::Vector local(30), cpu_local(30), strain(8), cpu_strain(8);
  for (int i = 0; i < 30; ++i) {
    local[i] = state.HostRead()[elements[1].dofs[i]];
    cpu_local[i] = cpu_state.HostRead()[elements[1].dofs[i]];
  }
  B.Mult(local, strain);
  B.Mult(cpu_local, cpu_strain);
  const auto stress = laminate.ply_stress(1, .5, strain);
  const auto cpu_stress = laminate.ply_stress(1, .5, cpu_strain);
  double stress_error = 0;
  for (int d = 0; d < 3; ++d)
    stress_error = std::max(stress_error, std::abs(stress[d] - cpu_stress[d]));
  require(stress_error <= 1e-9, "shell ply stress differs from CPU");
  json translations_mm = json::array(), rotations_rad = json::array();
  for (int i = 0; i < translations; i += 3)
    translations_mm.push_back({state[i], state[i + 1], state[i + 2]});
  for (int i = translations; i < dofs; i += 2)
    rotations_rad.push_back({state[i], state[i + 1]});
  std::cout << "action " << action_force << " N, " << action_moment << " N mm, displacement " << displacement
            << " mm, rotation " << rotation << " rad, reaction " << reaction_error << " N, balance " << balance_error
            << " N, ply stress " << stress_error << " MPa, reduced residual " << residual << '\n';
  return {{"action_backend", backend}, {"element_matrix_backend", "cpu"}, {"factorization_backend", "cpu"},
          {"field_recovery_backend", "cpu"},
          {"displacement_mm", translations_mm}, {"shell_rotation_rad", rotations_rad},
          {"face_node_ids", face_ids}, {"ply_index", 1}, {"ply_fraction", .5}, {"ply_stress_MPa", stress}};
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 4 ? argv[1] : "";
  require(backend == "cpu" || backend == "debug" || backend == "cuda",
          "usage: check_shell_solid_device cpu|debug|cuda input.json result.json");
  if (backend == "cuda") {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << ", visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("test was built without CUDA");
#endif
  }
  mfem::Device device(argv[1]);
  require(backend != "cuda" || mfem::Device::Allows(mfem::Backend::CUDA), "native CUDA backend inactive");
  require(backend != "debug" || mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "debug device inactive");
  device.Print();
  std::cout << std::setprecision(12);
  std::ifstream input(argv[2]);
  const auto result = solve(json::parse(input), backend);
  std::ofstream output(argv[3]);
  require(bool(output << result.dump(2) << '\n' << std::flush), "could not write shell/solid fields");
  std::cout << "PASS " << backend << " shell/solid assembly and ply field parity\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
