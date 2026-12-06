// SPDX-License-Identifier: MIT
#include "increment_state.hpp"
#include "material_point_state.hpp"
#include "small_strain_j2.hpp"

#include <iomanip>
#include <iostream>

namespace {
using namespace small_strain_j2;
constexpr double E = 210000, nu = 0.3, yield = 250, H = 1800;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

double directional_error(const Material &material, const SymmetricTensor &strain,
                         const State &committed, const SymmetricTensor &direction, double h,
                         bool plastic) {
  auto plus = strain, minus = strain;
  for (int i = 0; i < 6; ++i) {
    plus[i] += h * direction[i];
    minus[i] -= h * direction[i];
  }
  const auto a = material.evaluate(plus, committed);
  const auto b = material.evaluate(minus, committed);
  const auto increased = [&](const auto &response) {
    return response.state.equivalent_plastic_strain > committed.equivalent_plastic_strain;
  };
  require(increased(a) == plastic && increased(b) == plastic, "centered difference crossed the yield surface");
  const auto tangent = material.tangent_action(strain, committed, direction);
  double error2 = 0, reference2 = 0;
  for (int i = 0; i < 6; ++i) {
    const double difference = (a.stress_MPa[i] - b.stress_MPa[i]) / (2 * h) - tangent[i];
    const double weight = i < 3 ? 1 : 2;
    error2 += weight * difference * difference;
    reference2 += weight * tangent[i] * tangent[i];
  }
  return std::sqrt(error2 / reference2);
}

void check_point(const Material &material) {
  const auto committed = material.evaluate({0.002, -0.001, 0, 0.001, 0, -0.0007}, {}).state;
  const SymmetricTensor direction{0.23, -0.11, 0.37, 0.51, -0.13, 0.29};
  const SymmetricTensor plastic{0.004, -0.0011, -0.0003, 0.0015, 0.002, 0.0016};
  auto elastic = committed.plastic_strain;
  elastic[0] += 0.0001;
  const double coarse = directional_error(material, plastic, committed, direction, 1e-5, true);
  const double fine = directional_error(material, plastic, committed, direction, 1e-7, true);
  const double unload = directional_error(material, elastic, committed, direction, 1e-7, false);
  require(fine <= 1e-8 && fine < coarse / 20 && unload <= 1e-8, "inconsistent material point tangent");
  std::cout << "Material tangent relative errors, plastic h=1e-5 " << coarse
            << ", plastic h=1e-7 " << fine << ", elastic unloading " << unload << '\n';
}

// A right Tet4 of edge length L has one movable vertex on the x axis, with
// only its y/z translations free. Its constant strain is pure tensor shear
// and its internal free-DOF force is (volume/L) times the two shear stresses.
constexpr double L = 10, volume_over_L = L * L / 6;
SymmetricTensor strain(const mfem::Vector &displacement) {
  return {0, 0, 0, displacement[0] / (2 * L), displacement[1] / (2 * L), 0};
}

struct Cache {
  void cache(const mfem::Vector &) {}
};

void solve_increment(const Material &material, const State &committed, const std::array<double, 2> &shear,
                     mfem::Vector &u, material_state::State::Trial &trial, int step) {
  const auto residual = [&](const Response &response) {
    mfem::Vector r(2);
    for (int i = 0; i < 2; ++i)
      r[i] = volume_over_L * (response.stress_MPa[3 + i] - shear[i]);
    return r;
  };
  auto response = material.evaluate(strain(u), committed);
  auto r = residual(response);
  std::cout << "Tet4 increment " << step << " residuals N";
  for (int iteration = 0; iteration <= 20; ++iteration) {
    const double norm = r.Norml2();
    std::cout << ' ' << norm;
    if (norm <= 1e-10) {
      auto *values = trial.edit(false).point(0, 0);
      std::copy(response.state.plastic_strain.begin(), response.state.plastic_strain.end(), values);
      values[6] = response.state.equivalent_plastic_strain;
      std::cout << '\n';
      if (step == 3)
        require(iteration >= 2 && iteration <= 10, "unexpected nonproportional Newton iteration count");
      return;
    }
    mfem::DenseMatrix tangent(2);
    for (int i = 0; i < 2; ++i) {
      SymmetricTensor direction{};
      direction[3 + i] = 1 / (2 * L);
      const auto ds = material.tangent_action(strain(u), committed, direction);
      for (int j = 0; j < 2; ++j)
        tangent(j, i) = volume_over_L * ds[3 + j];
    }
    mfem::Vector correction(2);
    mfem::DenseMatrixInverse(tangent, true).Mult(r, correction);
    bool reduced = false;
    for (double scale = 1; scale >= 1.0 / 1024; scale *= 0.5) {
      mfem::Vector candidate(u);
      candidate.Add(-scale, correction);
      const auto next = material.evaluate(strain(candidate), committed);
      auto next_r = residual(next);
      if (next_r.Norml2() < norm) {
        u = candidate;
        response = next;
        r.Swap(next_r);
        reduced = true;
        break;
      }
    }
    require(reduced, "Tet4 Newton step failed to reduce the residual");
  }
  throw std::runtime_error("Tet4 Newton iteration limit");
}

void check_structure(const Material &material) {
  constexpr double G = E / (2 * (1 + nu));
  const std::array<double, 2> path[] = {{100, 0}, {146, 0}, {138, 50}, {75, 25}};
  material_state::State points({1}, state_components);
  nonlinear::IncrementState displacement(2);
  Cache op;
  std::array<double, 2> plastic_shear{};
  double alpha = 0, max_displacement_error = 0, max_state_error = 0;
  int step = 0;
  for (const auto &shear : path) {
    ++step;
    const auto *values = points.accepted(false).point(0, 0);
    State committed;
    std::copy_n(values, 6, committed.plastic_strain.begin());
    committed.equivalent_plastic_strain = values[6];
    points.advance([&](auto &trial) {
      displacement.advance(op, step, [&](mfem::Vector &u) { solve_increment(material, committed, shear, u, trial, step); });
    });

    // Under stress control the yield radius and flow direction follow directly
    // from the applied stress. This reference does not evaluate the return map.
    const double magnitude = std::hypot(shear[0], shear[1]);
    const double next_alpha = std::max(alpha, (std::sqrt(3.0) * magnitude - yield) / H);
    values = points.accepted(false).point(0, 0);
    for (int i = 0; i < 2; ++i) {
      plastic_shear[i] += std::sqrt(3.0) * (next_alpha - alpha) * shear[i] / magnitude;
      const double expected = L * (shear[i] / G + plastic_shear[i]);
      max_displacement_error = std::max(max_displacement_error, std::abs(displacement.displacement()[i] - expected));
      max_state_error = std::max(max_state_error, std::abs(values[3 + i] - plastic_shear[i] / 2));
    }
    alpha = next_alpha;
    max_state_error = std::max(max_state_error, std::abs(values[6] - alpha));
  }
  std::cout << "Tet4 maximum displacement error " << max_displacement_error << " mm, state error " << max_state_error
            << '\n';
  require(displacement.accepted_increments() == 4 && max_displacement_error <= 1e-11 && max_state_error <= 1e-12,
          "Tet4 solution disagrees with stress-controlled reference");
}
} // namespace

int main() try {
  mfem::Device device("cpu");
  std::cout << std::setprecision(12);
  const Material material(E, nu, yield, H);
  check_point(material);
  check_structure(material);
  std::cout << "PASS small-strain J2 consistent tangent and Tet4 Newton history\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
