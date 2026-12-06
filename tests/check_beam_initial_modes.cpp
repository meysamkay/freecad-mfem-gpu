// SPDX-License-Identifier: MIT
#include "beam_mass.hpp"
#include "initial_modes.hpp"

#include <iomanip>
#include <iostream>

namespace {
using line_elements::MassForm;
constexpr double length = 1000, E = 210000, I = 1500, area = 110, density_kg_per_m3 = 7800;
constexpr double line_mass = density_kg_per_m3 * 1e-12 * area;
const double pi = std::acos(-1.);

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

double check_element_mass(MassForm form) {
  constexpr double span = 120, mass = span * line_mass, start = .6, slope = .009;
  const auto M = line_elements::beam_bending_mass(span, line_mass, form);
  const mfem::Vector translation({1., 0., 1., 0.});
  mfem::Vector inertia(4);
  M.Mult(translation, inertia);
  const double mass_error = std::abs((translation * inertia) / mass - 1);
  require(mass_error <= 1e-14, "beam element does not preserve translating mass");
  if (form == MassForm::consistent) {
    const mfem::Vector field({start, slope, start + span * slope, slope});
    M.Mult(field, inertia);
    const double gradient = span * slope;
    const double exact = mass * (start * start + start * gradient + gradient * gradient / 3);
    require(std::abs((field * inertia) / exact - 1) <= 1e-14, "consistent beam mass failed affine kinetic energy");
  } else {
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        require(i == j ? M(i, j) > 0 : M(i, j) == 0, "lumped beam mass is not positive diagonal");
  }
  return mass_error;
}

struct Check {
  double frequency = 0, correlation = 1, normalization = 0, residual = 0;
};

Check check_modes(int elements, MassForm form, bool pinned) {
  const int size = 2 * (elements + 1) - (pinned ? 2 : 0);
  const double h = length / elements;
  const auto full = line_elements::beam_stiffness({0, 0, 0}, {h, 0, 0}, {0, 1, 0},
                                                   E, 80000, {area, I, I, 2500});
  const auto mass = line_elements::beam_bending_mass(h, line_mass, form);
  constexpr int slots[] = {1, 5, 7, 11}; // Local y bending and z slope.
  const auto w = [pinned, elements](int node) {
    return pinned ? (node == 0 || node == elements ? -1 : 2 * node - 1) : 2 * node;
  };
  const auto slope = [pinned, elements](int node) {
    return pinned ? 2 * node - (node == elements) : 2 * node + 1;
  };
  mfem::DenseMatrix K(size), M(size);
  K = 0.;
  M = 0.;
  for (int e = 0; e < elements; ++e) {
    const int map[] = {w(e), slope(e), w(e + 1), slope(e + 1)};
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        if (map[i] >= 0 && map[j] >= 0) {
          K(map[i], map[j]) += full(slots[i], slots[j]);
          M(map[i], map[j]) += mass(i, j);
        }
  }
  const int rigid = pinned ? 0 : 2;
  const auto modes = modal::first_modes(K, M, 3 + rigid);
  require(modes.size() == static_cast<std::size_t>(3 + rigid), "wrong number of beam modes");
  Check check;
  const double free_roots[] = {4.7300407448627, 7.8532046240958, 10.9956078380017};
  std::cout << (form == MassForm::consistent ? "Consistent" : "Lumped")
            << (pinned ? " pinned" : " free") << " beam, " << elements << " elements\n";
  for (int i = 0; i < 3 + rigid; ++i) {
    const auto &mode = modes[i];
    const double omega = mode.angular_frequency_rad_per_s;
    if (i < rigid) {
      require(omega == 0., "free beam rigid mode did not have zero frequency");
    } else {
      const int rank = i - rigid;
      const double betaL = pinned ? (rank + 1) * pi : free_roots[rank];
      const double exact = std::pow(betaL / length, 2) * std::sqrt(E * I / line_mass);
      require(omega > 0., "flexible beam mode lost its positive frequency");
      check.frequency = std::max(check.frequency, std::abs(omega / exact - 1));
      std::cout << "Mode " << rank + 1 << ", " << omega / (2 * pi) << " Hz, reference " << exact / (2 * pi) << " Hz\n";
      if (pinned) {
        mfem::Vector analytical(elements - 1), transverse(elements - 1);
        for (int j = 1; j < elements; ++j) {
          analytical[j - 1] = std::sin(betaL * j / elements);
          transverse[j - 1] = mode.shape[w(j)];
        }
        const double correlation = std::abs(transverse * analytical) / (transverse.Norml2() * analytical.Norml2());
        require(std::isfinite(correlation), "invalid beam eigenvector");
        check.correlation = std::min(check.correlation, correlation);
      }
    }
    mfem::Vector inertia(size), elastic(size);
    M.Mult(mode.shape, inertia);
    K.Mult(mode.shape, elastic);
    const double scale = i < rigid ? K.MaxMaxNorm() * mode.shape.Norml2() : elastic.Norml2();
    elastic.Add(-omega * omega, inertia);
    check.residual = std::max(check.residual, elastic.Norml2() / scale);
    for (int j = 0; j < 3 + rigid; ++j)
      check.normalization = std::max(check.normalization, std::abs((modes[j].shape * inertia) - (j == i)));
  }
  std::cout << "Rigid modes " << rigid << ", max frequency error " << check.frequency
            << ", minimum correlation " << check.correlation << ", mass orthogonality error " << check.normalization
            << ", max scaled residual " << check.residual << '\n';
  require(check.normalization <= 1e-12 && check.residual <= 1e-8 && check.correlation >= .99999,
          "beam mode normalization, residual or shape failed");
  return check;
}

void check_invalid_pencil() {
  mfem::DenseMatrix K(2), M(2);
  K = M = 0.;
  K(0, 0) = K(1, 1) = M(0, 0) = 1;
  try {
    modal::first_modes(K, M, 1);
    throw std::runtime_error("modal solver accepted singular mass");
  } catch (const std::invalid_argument &) {
  }
  M(1, 1) = 1;
  K(1, 1) = -1;
  try {
    modal::first_modes(K, M, 1);
    throw std::runtime_error("modal solver accepted unstable stiffness");
  } catch (const std::invalid_argument &) {
  }
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  check_invalid_pencil();
  for (const auto form : {MassForm::consistent, MassForm::lumped}) {
    const double mass_error = check_element_mass(form);
    const auto coarse = check_modes(12, form, true);
    const auto fine = check_modes(24, form, true);
    const auto free_coarse = check_modes(12, form, false);
    const auto free_fine = check_modes(24, form, false);
    const bool consistent = form == MassForm::consistent;
    const double pinned_limit = consistent ? 1e-4 : 3e-3;
    // Free endpoints retain a full end element's diagonal lumping error and
    // converge more slowly than constrained endpoints on this mesh pair.
    const double free_limit = consistent ? 1e-4 : .02;
    require(fine.frequency < coarse.frequency && fine.frequency <= pinned_limit &&
            free_fine.frequency < free_coarse.frequency && free_fine.frequency <= free_limit,
            "beam frequencies failed analytical refinement tolerance");
    std::cout << "Relative translating mass error " << mass_error << '\n';
  }
  std::cout << "PASS consistent and lumped beam mass, frequencies and mass normalization\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
