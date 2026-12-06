// SPDX-License-Identifier: MIT
#include "line_elements_device.hpp"

#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
namespace dev = line_elements::device;
namespace mpc = multipoint_constraints;
using line_elements::Vector;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

void check_residency(const mfem::Vector &input, const mfem::Vector &output, bool cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda)
    for (const auto *pointer : {input.Read(), output.Read()}) {
      cudaPointerAttributes attributes{};
      require(cudaPointerGetAttributes(&attributes, pointer) == cudaSuccess && attributes.type == cudaMemoryTypeDevice,
              "line action vector is not CUDA resident");
    }
#else
  (void)input;
  (void)output;
  (void)cuda;
#endif
}

mfem::DenseMatrix assemble(int nodes, const std::vector<dev::Element> &elements) {
  mfem::DenseMatrix result(6 * nodes);
  result = 0.;
  for (const auto &element : elements) {
    const int base[] = {6 * element.first, 6 * element.second};
    for (int i = 0; i < 12; ++i)
      for (int j = 0; j < 12; ++j)
        result(base[i / 6] + i % 6, base[j / 6] + j % 6) += element.stiffness(i, j);
  }
  return result;
}

struct ForceError { double force = 0, moment = 0; };

ForceError difference(const mfem::Vector &actual, const mfem::Vector &expected) {
  const auto *a = actual.HostRead(), *b = expected.HostRead();
  ForceError error;
  for (int i = 0; i < actual.Size(); ++i) {
    auto &component = i % 6 < 3 ? error.force : error.moment;
    component = std::max(component, std::abs(a[i] - b[i]));
  }
  return error;
}

void beam_patches(bool flexible, bool cuda) {
  constexpr int nodes = 3;
  constexpr double E = 210000, G = 80000, L = 60;
  constexpr line_elements::Section section{40, 140, 380, 100};
  constexpr Vector x{.6, .8, 0}, y{-.64, .48, .6}, z{.48, -.36, .8};
  const Vector positions[] = {{0, 0, 0}, {36, 48, 0}, {72, 96, 0}};
  std::vector<dev::Element> elements;
  for (int i = 0; i < nodes - 1; ++i) {
    const auto K = flexible ? line_elements::timoshenko_beam_stiffness(
                                 positions[i], positions[i + 1], y, E, G, section, {30, 25})
                            : line_elements::beam_stiffness(positions[i], positions[i + 1], y, E, G, section);
    elements.push_back({i, i + 1, K});
  }
  const dev::LineOperator op(nodes, elements);
  const auto reference = assemble(nodes, elements);
  ForceError largest, analytic;
  constexpr double slope = .0002;
  for (int mode = 0; mode < 5; ++mode) {
    mfem::Vector u(6 * nodes), actual(6 * nodes), cpu(6 * nodes), exact(6 * nodes);
    auto *values = u.HostWrite();
    auto *expected = exact.HostWrite();
    std::fill_n(expected, exact.Size(), 0.);
    for (int n = 0; n < nodes; ++n) {
      const double s = n * L;
      for (int d = 0; d < 3; ++d) {
        switch (mode) {
        case 0: // Uniform extension.
          values[6 * n + d] = slope * s * x[d];
          values[6 * n + 3 + d] = 0;
          break;
        case 1: // Constant curvature, local y bending.
          values[6 * n + d] = .5 * slope * s * s * y[d];
          values[6 * n + 3 + d] = slope * s * z[d];
          break;
        case 2: // Constant curvature, local z bending.
          values[6 * n + d] = .5 * slope * s * s * z[d];
          values[6 * n + 3 + d] = -slope * s * y[d];
          break;
        case 3: // Uniform twist.
          values[6 * n + d] = 0;
          values[6 * n + 3 + d] = slope * s * x[d];
          break;
        default: // Translation and infinitesimal rigid rotation about z.
          values[6 * n + d] = .1 + slope * s * y[d];
          values[6 * n + 3 + d] = slope * z[d];
        }
        if (n != 1) {
          const double sign = n == 0 ? -1 : 1;
          if (mode == 0)
            expected[6 * n + d] = sign * E * section.area_mm2 * slope * x[d];
          else if (mode == 1)
            expected[6 * n + 3 + d] = sign * E * section.Iz_mm4 * slope * z[d];
          else if (mode == 2)
            expected[6 * n + 3 + d] = -sign * E * section.Iy_mm4 * slope * y[d];
          else if (mode == 3)
            expected[6 * n + 3 + d] = sign * G * section.torsion_constant_mm4 * slope * x[d];
        }
      }
    }
    reference.Mult(u, cpu);
    op.Mult(u, actual);
    check_residency(u, actual, cuda);
    const auto parity = difference(actual, cpu), exact_error = difference(actual, exact);
    largest.force = std::max(largest.force, parity.force);
    largest.moment = std::max(largest.moment, parity.moment);
    analytic.force = std::max(analytic.force, exact_error.force);
    analytic.moment = std::max(analytic.moment, exact_error.moment);
  }
  require(largest.force <= 1e-9 && largest.moment <= 1e-8 &&
          analytic.force <= 1e-9 && analytic.moment <= 1e-8, "beam patch action failed");
  std::cout << (flexible ? "Timoshenko" : "Euler-Bernoulli")
            << " patch CPU differences " << largest.force << " N, " << largest.moment
            << " N mm, analytic errors " << analytic.force << " N, " << analytic.moment << " N mm\n";
}

void mixed_constraints(bool cuda) {
  constexpr int A = 0, B = 6, C = 12, D = 18, y = 1, rz = 5;
  const std::vector<dev::Element> elements{
      {0, 1, line_elements::timoshenko_beam_stiffness({0, 0, 0}, {40, 0, 0}, {0, 1, 0},
                                                    2000, 800, {30, 20, 40, 28}, {24, 22})},
      {2, 3, line_elements::connector_stiffness({0, 1, 0}, 450, 0)},
      {2, 3, line_elements::connector_stiffness({0, 0, 1}, 0, 1800)},
  };
  const dev::LineOperator full(4, elements);
  const auto stiffness = assemble(4, elements);
  std::vector<mpc::Equation> equations{{D + y, {{C + y, .3}}, .008}};
  const auto link = mpc::rigid_link(B, C, {15, 0, 0});
  equations.insert(equations.end(), link.begin(), link.end());
  for (int i = 0; i < 6; ++i) {
    equations.push_back({A + i, {}});
    if (i != y && i != rz)
      equations.push_back({B + i, {}});
    if (i != y)
      equations.push_back({D + i, {}});
  }
  const mpc::Elimination elimination(24, equations);
  const dev::ReducedOperator op(full, elimination);
  mfem::Vector load(24);
  load = 0.;
  load[C + y] = 25;
  load[B + rz] = 60;
  const auto reference = elimination.reduce(stiffness, load);
  mfem::Vector rhs(2), cpu(2), result(2), direction(2), action(2), expected(2);
  direction[0] = .021;
  direction[1] = -.004;
  op.Mult(direction, action);
  check_residency(direction, action, cuda);
  reference.stiffness.Mult(direction, expected);
  action -= expected;
  const double action_error = action.Normlinf();
  op.reduce_load(load, rhs);
  expected = rhs;
  expected -= reference.load;
  const double load_error = expected.Normlinf();
  require(action_error <= 1e-9 && load_error <= 1e-9, "affine reduction action or load differs from CPU");
  mfem::DenseMatrixInverse(reference.stiffness, true).Mult(reference.load.HostRead(), cpu.HostWrite());

  mfem::CGSolver cg;
  cg.SetOperator(op);
  cg.SetRelTol(1e-13);
  cg.SetMaxIter(16);
  cg.SetPrintLevel(-1);
  cg.Mult(rhs, result);
  require(cg.GetConverged(), "device reduced CG failed");
  mfem::Vector expanded(24), force(24), expected_force(24);
  op.expand(result, expanded);
  const auto reference_state = elimination.expand(cpu);
  const auto displacement_error = difference(expanded, reference_state);
  full.Mult(expanded, force);
  check_residency(expanded, force, cuda);
  stiffness.Mult(reference_state, expected_force);
  force -= load;
  expected_force -= load;
  const auto actual_reactions = elimination.reactions(force);
  const auto reference_reactions = elimination.reactions(expected_force);
  double compatibility = 0, reaction_force = 0, reaction_moment = 0;
  const auto *state = expanded.HostRead();
  for (std::size_t i = 0; i < equations.size(); ++i) {
    const auto &eq = equations[i];
    double value = eq.value;
    for (const auto &term : eq.terms)
      value += term.coefficient * state[term.dof];
    compatibility = std::max(compatibility, std::abs(state[eq.dependent] - value));
    auto &error = eq.dependent % 6 < 3 ? reaction_force : reaction_moment;
    error = std::max(error, std::abs(actual_reactions[i] - reference_reactions[i]));
  }
  require(displacement_error.force <= 1e-11 && displacement_error.moment <= 1e-11 &&
          compatibility <= 1e-12 && reaction_force <= 1e-9 && reaction_moment <= 1e-8,
          "mixed constraint displacement or reaction differs from CPU");
  std::cout << "Mixed constraint action error " << action_error << ", affine load error " << load_error
            << ", displacement " << displacement_error.force << " mm, rotation " << displacement_error.moment
            << " rad, compatibility " << compatibility << ", reactions " << reaction_force << " N, "
            << reaction_moment << " N mm\n";
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 2 ? argv[1] : "";
  require(backend == "cpu" || backend == "debug" || backend == "cuda", "usage: check_line_elements_device cpu|debug|cuda");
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
    throw std::runtime_error("test was built without CUDA");
#endif
  }
  mfem::Device device(argv[1]);
  require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA), "native CUDA backend inactive");
  require(backend != "debug" || mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "debug device inactive");
  device.Print();
  std::cout << std::setprecision(12);
  beam_patches(false, cuda);
  beam_patches(true, cuda);
  mixed_constraints(cuda);
  std::cout << "PASS " << backend << " beam patches and mixed constraint parity\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
