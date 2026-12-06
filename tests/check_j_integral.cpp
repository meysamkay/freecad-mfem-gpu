// SPDX-License-Identifier: MIT
#include "j_integral.hpp"
#include "linear_isotropic.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <limits>

namespace {
using fracture::ElasticField2D;
using fracture::Point2;
using Gradient = std::array<Point2, 2>;

constexpr double young = 70000., poisson = 0.3, intensity = 40., t_stress = 15.;
constexpr double shear = young / (2. * (1. + poisson)), kappa = 3. - 4. * poisson;
constexpr double t_dx = t_stress * (1. - poisson * poisson) / young;
constexpr double t_dy = -t_stress * poisson * (1. + poisson) / young;
constexpr double expected = (1. - poisson * poisson) * intensity * intensity / young;
const double pi = std::acos(-1.);
const linear_isotropic::Material material(young, poisson);

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

ElasticField2D stress_field(const Gradient &gradient) {
  const auto &[u, v] = gradient;
  const auto stress = material.stress({u[0], v[1], 0., 0.5 * (u[1] + v[0]), 0., 0.});
  return {gradient, {stress[0], stress[1], stress[3]}};
}

// Plane-strain mode-I displacement around a traction-free slit on x < 0,
// with a uniform crack-parallel T stress superposed.
Point2 displacement(Point2 x) {
  const double r = std::hypot(x[0], x[1]), theta = std::atan2(x[1], x[0]);
  const double scale =
      (intensity / (2. * shear)) * std::sqrt(r / (2. * pi)) * (kappa - std::cos(theta));
  return {scale * std::cos(theta / 2.) + t_dx * x[0], scale * std::sin(theta / 2.) + t_dy * x[1]};
}

Gradient exact_gradient(Point2 x) {
  const double r = std::hypot(x[0], x[1]), theta = std::atan2(x[1], x[0]);
  const double s = std::sin(theta), c = std::cos(theta);
  const Point2 angular{std::cos(theta / 2.), std::sin(theta / 2.)};
  const Point2 derivative{-0.5 * angular[1], 0.5 * angular[0]};
  const double scale = intensity / (2. * shear * std::sqrt(2. * pi * r));
  Gradient gradient{};
  for (int i = 0; i < 2; ++i) {
    const double radial = 0.5 * (kappa - c) * angular[i];
    const double circumferential = s * angular[i] + (kappa - c) * derivative[i];
    gradient[i] = {scale * (c * radial - s * circumferential),
                   scale * (s * radial + c * circumferential)};
  }
  gradient[0][0] += t_dx;
  gradient[1][1] += t_dy;
  return gradient;
}

ElasticField2D exact_field(Point2 p) { return stress_field(exact_gradient(p)); }

ElasticField2D sampled_field(Point2 p, double spacing) {
  Gradient gradient{};
  for (int d = 0; d < 2; ++d) {
    // Stay on the same flank when differencing across the slit direction.
    const double h = d == 1 && p[0] < 0. ? std::min(spacing, 0.45 * std::abs(p[1])) : spacing;
    auto left = p, right = p;
    left[d] -= h;
    right[d] += h;
    const auto before = displacement(left), after = displacement(right);
    for (int i = 0; i < 2; ++i)
      gradient[i][d] = (after[i] - before[i]) / (2. * h);
  }
  return stress_field(gradient);
}
} // namespace

int main() try {
  const std::vector<std::vector<Point2>> paths{
      {{-0.55, 0.}, {-0.55, -0.4}, {0.37, -0.45}, {0.5, 0.33}, {-0.55, 0.61}, {-0.55, 0.}},
      {{-2.5, 0.}, {-2.5, -1.1}, {0.8, -1.1}, {1.6, -0.4}, {1.6, 1.2}, {-2.5, 1.2}, {-2.5, 0.}},
      {{-0.9, 0.}, {-0.7, -0.8}, {0.8, -0.7}, {1.0, 0.6}, {-0.9, 0.4}, {-0.9, 0.}}};

  std::cout << std::setprecision(9);
  double previous = 1., last_spread = 0.;
  for (int subdivisions : {4, 8, 16, 32, 64}) {
    double error = 0., smallest = std::numeric_limits<double>::infinity(), largest = 0.;
    for (const auto &path : paths) {
      const double j = fracture::j_integral(path, subdivisions, exact_field);
      smallest = std::min(smallest, j);
      largest = std::max(largest, j);
      error = std::max(error, std::abs(j - expected));
    }
    last_spread = largest - smallest;
    std::cout << subdivisions << " contour subdivisions: max J error " << error
              << " N/mm, path spread " << last_spread << " N/mm\n";
    require(error < 0.2 * previous, "Contour quadrature did not converge under refinement");
    previous = error;
  }
  require(previous < 1e-9 && last_spread < 1e-9, "J differs across paths or from K_I²/E'");

  // Check convergence when the gradients are recovered from displacement samples.
  previous = 1.;
  for (double spacing : {0.02, 0.01, 0.005, 0.0025}) {
    const double j = fracture::j_integral(paths.front(), 64,
                                          [=](Point2 x) { return sampled_field(x, spacing); });
    const double error = std::abs(j - expected);
    require(error < 0.35 * previous, "Displacement-sampling refinement did not converge");
    previous = error;
    std::cout << "Displacement spacing " << spacing << " mm: J error " << error << " N/mm\n";
  }
  require(previous < 1e-6, "Refined displacement samples failed the J tolerance");

  auto reversed = paths.front();
  std::reverse(reversed.begin(), reversed.end());
  require(std::abs(fracture::j_integral(reversed, 64, exact_field) + expected) < 1e-9,
          "Reversing the path should reverse the signed J-integral");
  auto rotated = paths.front();
  for (auto &p : rotated)
    p = {3. - p[1], 2. + p[0]};
  const auto rotated_field = [](Point2 p) {
    const auto gradient = exact_gradient({p[1] - 2., 3. - p[0]});
    const auto &[u, v] = gradient;
    return stress_field({Point2{v[1], -v[0]}, Point2{-u[1], u[0]}});
  };
  require(std::abs(fracture::j_integral(rotated, 64, rotated_field, {0., 2.}) - expected) < 1e-9,
          "Rotating the crack direction, contour and field changed the recovered J");
  const auto uniform = stress_field({Point2{t_dx, 0.}, Point2{0., t_dy}});
  require(std::abs(fracture::j_integral(paths.front(), 64, [&](Point2) { return uniform; })) <
              1e-13,
          "A uniform field produces a spurious crack-tip force");

  try {
    fracture::j_integral({{1., 0.}, {1., 0.}}, 4, exact_field);
    throw std::logic_error("Zero-length contour segment was accepted");
  } catch (const std::invalid_argument &) {
  }
  std::cout << "Reference J " << expected << " N/mm for K_I " << intensity
            << " MPa sqrt(mm)\nPASS mode-I J path independence, signed normal and refinement\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
