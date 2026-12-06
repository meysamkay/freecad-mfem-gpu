// SPDX-License-Identifier: MIT
#pragma once

#include "beam_mass.hpp"
#include "checkpoint.hpp"
#include "initial_modes.hpp"
#include "linear_buckling.hpp"

namespace modal {

// Uniform pinned beam with an axial clamp at the first end and a conservative
// axial load at the second. The checkpoint stores only the axial DOFs.
struct Beam {
  int elements, increments;
  double length_mm, young_MPa, shear_MPa, area_mm2, inertia_mm4, line_mass_tonne_per_mm, compression_N;
};

class PrestressedBeam {
public:
  explicit PrestressedBeam(const Beam &beam) : beam_(beam) {
    using line_elements::detail::positive;
    if (beam_.elements <= 0 || beam_.elements > std::sqrt(std::numeric_limits<int>::max()) / 2 ||
        !positive(beam_.length_mm) || !positive(beam_.young_MPa) || !positive(beam_.shear_MPa) ||
        !positive(beam_.area_mm2) || !positive(beam_.inertia_mm4) || !positive(beam_.line_mass_tonne_per_mm) ||
        !std::isfinite(beam_.compression_N) || !positive(axial_stiffness()))
      throw std::invalid_argument("Invalid prestressed beam model");
    schedule_ = load_steps::schedule(checkpoint::json::object(), {{"steps", beam_.increments}});
  }

  // Solve the axial preload through the requested increment and save its
  // accepted displacement and history using the existing checkpoint format.
  void solve_preload(const std::filesystem::path &path, int through) const {
    if (through < 1 || through > beam_.increments)
      throw std::invalid_argument("Beam preload endpoint is outside the load schedule");
    const int n = beam_.elements;
    const double k = axial_stiffness();
    mfem::DenseMatrix A(n);
    A = 0.;
    A(n - 1, n - 1) = k;
    for (int i = 0; i < n - 1; ++i) {
      A(i, i) = 2 * k;
      A(i, i + 1) = A(i + 1, i) = -k;
    }
    if (A.CheckFinite() != 0)
      throw std::invalid_argument("Beam axial stiffness is out of range");
    const mfem::DenseMatrixInverse inverse(A, true);
    mfem::Vector rhs(n);
    rhs = 0.;
    std::vector<double> displacement(n + 1), force;
    auto history = checkpoint::json::array();
    for (int i = 0; i < through; ++i) {
      const double applied = beam_.compression_N * schedule_[i].factor;
      rhs[n - 1] = -applied;
      inverse.Mult(rhs.HostRead(), displacement.data() + 1);
      const double residual = check_equilibrium(displacement, applied, force);
      // In the axial small-strain reference, 1 + du/dx is the length ratio.
      const double length_ratio = 1 - (*std::max_element(force.begin(), force.end()) / k) / spacing();
      history.push_back({{"step", i + 1}, {"steps", beam_.increments}, {"iteration", 0},
                         {"residual_N", residual}, {"min_J", length_ratio}});
    }
    auto saved = fingerprint().metadata(through, schedule_[through - 1].factor);
    saved["displacement"] = displacement;
    saved["history"] = std::move(history);
    checkpoint::write(path, saved);
  }

  std::vector<Mode> modes_from_checkpoint(const std::filesystem::path &path,
                                          line_elements::MassForm form, int count) const {
    const int n = beam_.elements;
    const auto saved = checkpoint::validate(path, fingerprint(), schedule_);
    const auto displacement = checkpoint::validate_state(saved, n + 1, schedule_, false);
    std::vector<double> force;
    check_equilibrium(displacement, beam_.compression_N * saved.at("load_factor").get<double>(), force);
    const double h = spacing();
    const auto elastic = line_elements::beam_stiffness({0, 0, 0}, {h, 0, 0}, {0, 1, 0},
                                                        beam_.young_MPa, beam_.shear_MPa,
                                                        {beam_.area_mm2, beam_.inertia_mm4,
                                                         beam_.inertia_mm4, beam_.inertia_mm4});
    const auto mass = line_elements::beam_bending_mass(h, beam_.line_mass_tonne_per_mm, form);
    constexpr int slots[] = {1, 5, 7, 11};
    mfem::DenseMatrix K(2 * n), M(2 * n);
    K = 0.;
    M = 0.;
    for (int e = 0; e < n; ++e) {
      const auto G = linear_buckling::beam_geometric_stiffness(h, force[e]);
      const bool end = e + 1 == n;
      const int map[] = {2 * e - 1, 2 * e, end ? -1 : 2 * e + 1, 2 * e + 2 - end};
      for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
          if (map[i] >= 0 && map[j] >= 0) {
            K(map[i], map[j]) += elastic(slots[i], slots[j]) - G(i, j);
            M(map[i], map[j]) += mass(i, j);
          }
    }
    return first_modes(K, M, count);
  }

private:
  double spacing() const { return beam_.length_mm / beam_.elements; }
  double axial_stiffness() const { return beam_.young_MPa * beam_.area_mm2 / spacing(); }

  double check_equilibrium(const std::vector<double> &u, double applied, std::vector<double> &force) const {
    if (u.front() != 0.)
      throw std::runtime_error("Beam checkpoint violates the axial support");
    const double k = axial_stiffness();
    force.resize(beam_.elements);
    for (int e = 0; e < beam_.elements; ++e) {
      const double shortening = u[e] - u[e + 1];
      const double length_ratio = 1 - shortening / spacing();
      force[e] = k * shortening;
      if (!std::isfinite(force[e]) || !std::isfinite(length_ratio) || length_ratio <= 0.)
        throw std::runtime_error("Invalid axial element state in beam preload");
    }
    double residual = std::abs(force.back() - applied);
    for (int e = 1; e < beam_.elements; ++e)
      residual = std::max(residual, std::abs(force[e] - force[e - 1]));
    if (residual > 1e-9 * std::max(1., std::abs(applied)))
      throw std::runtime_error("Beam checkpoint is not in axial equilibrium");
    return residual;
  }

  checkpoint::Fingerprint fingerprint() const {
    auto nodes = checkpoint::json::array(), elements = checkpoint::json::array();
    for (int i = 0; i <= beam_.elements; ++i)
      nodes.push_back({i * spacing(), 0, 0});
    for (int i = 0; i < beam_.elements; ++i)
      elements.push_back({i, i + 1});
    return checkpoint::Fingerprint({{"nodes", nodes}, {"elements", elements}, {"analysis", "pinned_beam_preload"},
        {"steps", beam_.increments}, {"young_MPa", beam_.young_MPa}, {"shear_MPa", beam_.shear_MPa},
        {"area_mm2", beam_.area_mm2}, {"inertia_mm4", beam_.inertia_mm4},
        {"line_mass_tonne_per_mm", beam_.line_mass_tonne_per_mm}, {"compression_N", beam_.compression_N}});
  }

  Beam beam_;
  std::vector<load_steps::Increment> schedule_;
};

} // namespace modal
