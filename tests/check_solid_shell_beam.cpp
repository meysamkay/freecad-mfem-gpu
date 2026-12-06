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
using json = nlohmann::json;
using Vec = tri6::Vector;
namespace mpc = multipoint_constraints;
namespace line = line_elements::device;
using shell_kinematics::ShellSolidElement;

constexpr int translations = 30, beam_start = 42, tip_start = 48, dofs = 54;
constexpr std::array<int, 6> face{0, 1, 2, 4, 7, 5}; // Tri6 corners then edges 01, 12, 20.
constexpr std::array<int, 4> supports{3, 6, 8, 9};
constexpr double action_tol = 1e-9, state_tol = 1e-11;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

void add(Vec &left, const Vec &right) {
  for (int d = 0; d < 3; ++d)
    left[d] += right[d];
}

Vec difference(const Vec &left, const Vec &right) {
  return {left[0] - right[0], left[1] - right[1], left[2] - right[2]};
}

double magnitude(const Vec &value) {
  return std::max({std::abs(value[0]), std::abs(value[1]), std::abs(value[2])});
}

Vec triple(const mfem::Vector &value, int start) {
  const auto *data = value.HostRead() + start;
  return {data[0], data[1], data[2]};
}

struct Wrench {
  Vec force{}, moment{};

  void add_at(const Vec &arm, const Vec &f, const Vec &couple = {}) {
    add(force, f);
    add(moment, tri6::cross(arm, f));
    add(moment, couple);
  }
};

void check_device(bool cuda, std::initializer_list<const mfem::Vector *> vectors) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda) {
    require(cudaGetLastError() == cudaSuccess && cudaDeviceSynchronize() == cudaSuccess,
            "coupled CUDA action failed");
    for (const auto *vector : vectors) {
      require(vector->GetMemory().DeviceIsValid(), "coupled action has no current device result");
      cudaPointerAttributes attributes{};
      require(cudaPointerGetAttributes(&attributes, vector->Read()) == cudaSuccess &&
                  attributes.type == cudaMemoryTypeDevice,
              "coupled action vector is not CUDA resident");
    }
  }
#else
  (void)cuda;
  (void)vectors;
#endif
}

// Compose the two existing packed actions. Beam gathers/scatters operate on
// a contiguous block, with the actual connection handled by affine elimination.
class CoupledAction final : public mfem::Operator {
public:
  CoupledAction(const std::vector<ShellSolidElement> &elements, const mfem::DenseMatrix &beam,
                bool cuda)
      : Operator(dofs), shell_solid_(dofs, elements), beam_(2, {{0, 1, beam}}), cuda_(cuda),
        beam_state_(12), beam_force_(12) {}

  mfem::MemoryClass GetMemoryClass() const override { return mfem::Device::GetDeviceMemoryClass(); }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
    shell_solid_.Mult(x, y);
    check_device(cuda_, {&x, &y});
    const auto *input = x.Read();
    auto *beam_state = beam_state_.Write();
    mfem::forall(12, [=] MFEM_HOST_DEVICE(int i) { beam_state[i] = input[beam_start + i]; });
    beam_.Mult(beam_state_, beam_force_);
    check_device(cuda_, {&beam_state_, &beam_force_});
    const auto *beam_force = beam_force_.Read();
    auto *output = y.ReadWrite();
    mfem::forall(12, [=] MFEM_HOST_DEVICE(int i) { output[beam_start + i] += beam_force[i]; });
    check_device(cuda_, {&y});
    ++applications_;
  }

  int applications() const { return applications_; }

private:
  shell_kinematics::ShellSolidOperator shell_solid_;
  line::LineOperator beam_;
  bool cuda_;
  mutable mfem::Vector beam_state_, beam_force_;
  mutable int applications_ = 0;
};

std::vector<ShellSolidElement> shell_solid(const json &input, const tet10::Nodes &nodes) {
  const auto ids = input.at("node_ids").get<std::array<int, 10>>();
  const auto &section = input.at("section");
  json face_ids = json::array();
  for (int node : face)
    face_ids.push_back(ids[node]);
  require(section.at("face_node_ids") == face_ids, "expected the W26D4 ordered interface");
  const shell_kinematics::FlatTri6 shell({{nodes[0], nodes[1], nodes[2]}});
  require(shell.axes()[0] == Vec{1, 0, 0} && shell.axes()[1] == Vec{0, 1, 0},
          "the reference requires the XY shell frame");
  for (int i = 0; i < 3; ++i)
    for (int d = 0; d < 3; ++d)
      require(nodes[face[i + 3]][d] == .5 * (nodes[i][d] + nodes[(i + 1) % 3][d]),
              "expected the six matching affine face nodes");
  std::vector<shell_kinematics::Ply> plies;
  for (const auto &ply : section.at("plies"))
    plies.push_back({ply.at("thickness_mm"), ply.at("angle_rad"), ply.at("E1_MPa"),
                     ply.at("E2_MPa"), ply.at("nu12"), ply.at("G12_MPa"), ply.at("G13_MPa"),
                     ply.at("G23_MPa")});
  const shell_kinematics::Laminate laminate(plies, section.at("offset_mm"),
                                            section.at("shear_factor"));
  const linear_elastic::Material material(linear_isotropic::Material(2100, .27));
  std::vector<ShellSolidElement> elements{{{}, tet10::elastic_tangent(nodes, material)},
                                          {{}, shell.stiffness_from_section(laminate.stiffness())}};
  for (int i = 0; i < translations; ++i)
    elements[0].dofs[i] = i;
  for (int i = 0; i < 6; ++i) {
    for (int d = 0; d < 3; ++d)
      elements[1].dofs[5 * i + d] = 3 * face[i] + d;
    for (int d = 0; d < 2; ++d)
      elements[1].dofs[5 * i + 3 + d] = translations + 2 * i + d;
  }
  return elements;
}

double check_connection(const mfem::Vector &state, const Vec &offset, double chord) {
  const auto *values = state.HostRead();
  const Vec rotation{values[30], values[31], (values[4] - values[1]) / chord};
  Vec translated = triple(state, 0);
  add(translated, tri6::cross(rotation, offset));
  return std::max(magnitude(difference(translated, triple(state, beam_start))),
                  magnitude(difference(rotation, triple(state, beam_start + 3))));
}

json solve(const json &fixture, std::string_view backend) {
  const bool cuda = backend == "cuda";
  const auto nodes = fixture.at("nodes_mm").get<tet10::Nodes>();
  tet10::validate_geometry(nodes);
  const auto elements = shell_solid(fixture, nodes);
  const Vec offset{0, 0, -.5};
  const double chord = nodes[1][0] - nodes[0][0];
  Vec root = nodes[0];
  add(root, offset);
  Vec tip = root;
  add(tip, {-3, 0, 0});
  const auto beam =
      line_elements::beam_stiffness(root, tip, {0, 1, 0}, 70000., 26000., {.30, .08, .06, .11});

  std::vector<mpc::Equation> constraints;
  for (int node : supports)
    for (int d = 0; d < 3; ++d)
      constraints.push_back({3 * node + d, {}});
  // The shell has two directors and no drill DOF. Take rotation about the
  // normal from the two-point in-plane chord; the map reproduces any rigid rotation.
  constraints.push_back({42, {{0, 1}, {31, offset[2]}}});
  constraints.push_back({43, {{1, 1}, {30, -offset[2]}}});
  constraints.push_back({44, {{2, 1}}});
  constraints.push_back({45, {{30, 1}}});
  constraints.push_back({46, {{31, 1}}});
  constraints.push_back({47, {{4, 1 / chord}, {1, -1 / chord}}});
  const mpc::Elimination elimination(dofs, constraints);
  const CoupledAction full(elements, beam, cuda);
  const line::ReducedOperator reduced(full, elimination);
  require(reduced.Width() == 36, "unexpected coupled reduced size");

  mfem::DenseMatrix assembled(dofs);
  assembled = 0.;
  for (const auto &element : elements)
    for (int i = 0; i < 30; ++i)
      for (int j = 0; j < 30; ++j)
        assembled(element.dofs[i], element.dofs[j]) += element.stiffness(i, j);
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j)
      assembled(beam_start + i, beam_start + j) += beam(i, j);

  // Exercise the physical map independently with a rigid motion, including the
  // shell's absent drilling coordinate and the lever arm at the beam root.
  const Vec translation{.07, -.02, .03}, spin{.013, -.02, .031};
  mfem::Vector rigid(dofs), direction(dofs), actual(dofs), expected(dofs);
  const auto put = [](mfem::Vector &values, int start, const Vec &entry) {
    std::copy(entry.begin(), entry.end(), values.HostReadWrite() + start);
  };
  const auto motion = [&](const Vec &point) {
    auto move = translation;
    add(move, tri6::cross(spin, difference(point, nodes[0])));
    return move;
  };
  for (int i = 0; i < 10; ++i)
    put(rigid, 3 * i, motion(nodes[i]));
  for (int i = 0; i < 6; ++i) {
    rigid[translations + 2 * i] = spin[0];
    rigid[translations + 2 * i + 1] = spin[1];
  }
  put(rigid, beam_start, motion(root));
  put(rigid, beam_start + 3, spin);
  put(rigid, tip_start, motion(tip));
  put(rigid, tip_start + 3, spin);
  full.Mult(rigid, actual);
  const double rigid_error = actual.Normlinf();
  require(actual.CheckFinite() == 0 && check_connection(rigid, offset, chord) <= state_tol &&
              rigid_error <= action_tol,
          "coupled rigid-motion check failed");

  for (int i = 0; i < dofs; ++i)
    direction[i] = .01 * std::sin(i + 1.);
  assembled.Mult(direction, expected);
  full.Mult(direction, actual);
  actual -= expected;
  const double full_error = actual.Normlinf();
  require(actual.CheckFinite() == 0 && full_error <= action_tol,
          "full action differs from CPU assembly");

  const Vec force{1.5, -2, -4}, couple{.35, -.25, .2};
  mfem::Vector load(dofs);
  load = 0.;
  put(load, tip_start, force);
  put(load, tip_start + 3, couple);
  const auto reference = elimination.reduce(assembled, load);
  mfem::Vector rhs(reduced.Height()), result(reduced.Width()), cpu(reduced.Width()),
      unit(reduced.Width()), column(reduced.Height()), state(dofs);
  reduced.reduce_load(load, rhs);
  check_device(cuda, {&rhs});
  mfem::Vector load_error(rhs);
  load_error -= reference.load;
  require(load_error.CheckFinite() == 0 && load_error.Normlinf() <= 1e-12, "reduced loads differ");
  mfem::DenseMatrix sampled(reduced.Width());
  double reduced_error = 0;
  for (int j = 0; j < reduced.Width(); ++j) {
    auto *entries = unit.HostWrite();
    std::fill_n(entries, unit.Size(), 0.);
    entries[j] = 1.;
    reduced.Mult(unit, column);
    check_device(cuda, {&unit, &column});
    const auto *values = column.HostRead();
    for (int i = 0; i < column.Size(); ++i) {
      require(std::isfinite(values[i]), "nonfinite sampled action");
      sampled(i, j) = values[i];
      reduced_error = std::max(reduced_error, std::abs(values[i] - reference.stiffness(i, j)));
    }
  }
  require(reduced_error <= action_tol, "sampled reduced action differs from CPU assembly");
  mfem::DenseMatrixInverse(reference.stiffness, true)
      .Mult(reference.load.HostRead(), cpu.HostWrite());
  mfem::DenseMatrixInverse(sampled, true).Mult(rhs.HostRead(), result.HostWrite());
  const auto cpu_state = elimination.expand(cpu);
  reduced.expand(result, state);
  check_device(cuda, {&state});
  mfem::Vector state_error(state);
  state_error -= cpu_state;
  const double solve_error = state_error.Normlinf();
  const double kinematic_error = check_connection(state, offset, chord);
  require(state_error.CheckFinite() == 0 && solve_error <= state_tol &&
              kinematic_error <= state_tol,
          "coupled solve or interface kinematics differ from reference");
  reduced.Mult(result, column);
  check_device(cuda, {&result, &column});
  column -= rhs;
  const double residual = column.Normlinf();
  require(column.CheckFinite() == 0 && residual <= action_tol,
          "recomputed reduced residual too large");

  full.Mult(state, actual);
  assembled.Mult(cpu_state, expected);
  actual -= load;
  expected -= load;
  const auto reactions = elimination.reactions(actual);
  const auto cpu_reactions = elimination.reactions(expected);
  mfem::Vector reaction_error(reactions);
  reaction_error -= cpu_reactions;
  require(reaction_error.CheckFinite() == 0 && reaction_error.Normlinf() <= action_tol,
          "support or interface reactions differ from CPU");

  const auto local_action = [&](const ShellSolidElement &element) {
    mfem::Vector local(30), internal(30);
    const auto *u = state.HostRead();
    for (int i = 0; i < 30; ++i)
      local[i] = u[element.dofs[i]];
    element.stiffness.Mult(local, internal);
    return internal;
  };
  const auto solid_force = local_action(elements[0]);
  const auto shell_force = local_action(elements[1]);
  mfem::Vector beam_state(12), beam_force(12);
  std::copy_n(state.HostRead() + beam_start, 12, beam_state.HostWrite());
  beam.Mult(beam_state, beam_force);

  // Check independent cuts at the beam root and across the six shared
  // shell/solid translations, plus the global support balance.
  const Vec beam_root_force = triple(beam_force, 0), beam_root_moment = triple(beam_force, 3);
  Wrench root_balance, support_balance, solid_cut, tip_wrench;
  root_balance.add_at({}, beam_root_force, beam_root_moment);
  root_balance.add_at(difference(tip, root), force, couple);
  tip_wrench.add_at(difference(tip, nodes[0]), force, couple);
  support_balance = tip_wrench;
  for (int i = 0; i < 4; ++i)
    support_balance.add_at(difference(nodes[supports[i]], nodes[0]), triple(reactions, 3 * i));
  for (int node : face)
    solid_cut.add_at(difference(nodes[node], nodes[0]), triple(solid_force, 3 * node));
  const double force_balance =
      std::max({magnitude(root_balance.force), magnitude(support_balance.force),
                magnitude(difference(solid_cut.force, tip_wrench.force))});
  const double moment_balance =
      std::max({magnitude(root_balance.moment), magnitude(support_balance.moment),
                magnitude(difference(solid_cut.moment, tip_wrench.moment))});
  require(force_balance <= action_tol && moment_balance <= action_tol,
          "beam root, solid interface or global support wrench does not balance");
  require(magnitude(solid_cut.force) > 1. && magnitude(solid_cut.moment) > 1.,
          "fixture lacks a nonzero transmitted solid wrench");

  // Virtual work of the actual beam-root wrench at the offset and chord:
  // shell directors receive x/y couples, while z couple becomes a y-force pair.
  Vec transferred_moment = beam_root_moment;
  add(transferred_moment, tri6::cross(offset, beam_root_force));
  const double chord_force = transferred_moment[2] / chord;
  double interface_error = 0., remote_shell_force = 0.;
  for (int i = 0; i < 6; ++i) {
    Vec balance = triple(solid_force, 3 * face[i]);
    const Vec shell_nodal_force = triple(shell_force, 5 * i);
    add(balance, shell_nodal_force);
    if (i == 0) {
      add(balance, beam_root_force);
      balance[1] -= chord_force;
    } else if (i == 1) {
      balance[1] += chord_force;
    } else {
      remote_shell_force = std::max(remote_shell_force, magnitude(shell_nodal_force));
    }
    interface_error = std::max(interface_error, magnitude(balance));
    for (int d = 0; d < 2; ++d) {
      const double moment = shell_force[5 * i + 3 + d] + (i == 0 ? transferred_moment[d] : 0.);
      interface_error = std::max(interface_error, std::abs(moment));
    }
  }
  require(interface_error <= action_tol && remote_shell_force > .1 && std::abs(chord_force) > .1 &&
              std::hypot(transferred_moment[0], transferred_moment[1]) > 1.,
          "coupled interface force, offset moment or chord transfer failed");
  require(full.applications() == reduced.Width() + 5, "unexpected coupled action count");
  std::cout << "stage backends: solid/shell action=" << backend << ", beam action=" << backend
            << ", reduction=" << backend << ", matrices/factorization/reactions=cpu"
            << "; coupled actions=" << full.applications()
            << ", device residency=" << (cuda ? "verified" : "not applicable") << '\n';
  std::cout << "full/reduced action " << full_error << '/' << reduced_error << ", state "
            << solve_error << ", reduced residual " << residual << ", rigid action " << rigid_error
            << ", kinematics " << kinematic_error << ", reactions " << reaction_error.Normlinf()
            << ", interface " << interface_error << ", force " << force_balance << " N, moment "
            << moment_balance << " N mm, chord force " << chord_force << " N, remote shell force "
            << remote_shell_force << " N\n";

  return {{"backend", backend},
          {"coupled_actions", full.applications()},
          {"device_residency", cuda},
          {"state", std::vector<double>(state.HostRead(), state.HostRead() + state.Size())},
          {"constraint_reactions",
           std::vector<double>(reactions.HostRead(), reactions.HostRead() + reactions.Size())},
          {"solid_cut_force_N", solid_cut.force},
          {"solid_cut_moment_N_mm", solid_cut.moment},
          {"remote_shell_force_N", remote_shell_force},
          {"chord_force_N", chord_force}};
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 4 ? argv[1] : "";
  require(backend == "cpu" || backend == "debug" || backend == "cuda",
          "usage: check_solid_shell_beam cpu|debug|cuda shell-solid.json result.json");
  if (backend == "cuda") {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto error = cudaGetDeviceCount(&count);
    if (error != cudaSuccess || count == 0) {
      std::cerr << "cudaGetDeviceCount: " << cudaGetErrorName(error)
                << ", visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("test was built without CUDA");
#endif
  }
  mfem::Device device(argv[1]);
  require(backend != "cuda" || mfem::Device::Allows(mfem::Backend::CUDA), "native CUDA inactive");
  require(backend != "debug" || mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE),
          "debug device inactive");
  device.Print();
  std::cout << std::setprecision(12);
  std::ifstream input(argv[2]);
  require(bool(input), "cannot open the W26D4 fixture");
  const auto result = solve(json::parse(input), backend);
  std::ofstream output(argv[3]);
  require(bool(output << result.dump(2) << '\n' << std::flush), "could not write coupled result");
  std::cout << "PASS " << backend
            << " coupled solid/shell/beam action, solve and wrench transfer\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
