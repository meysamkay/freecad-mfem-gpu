// SPDX-License-Identifier: MIT
#include "thermal_tet10.hpp"
#include "thermal_tri6.hpp"

#include <iomanip>
#include <iostream>

namespace {
using thermal::FaceBoundary;
using Face = std::array<int, 6>;
constexpr Face cooled{0, 2, 1, 5, 7, 4}, heated{0, 1, 3, 4, 8, 6};
constexpr double sigma = 5.670374419e-14;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

double sum(const mfem::Vector &values) {
  double result = 0.;
  for (int i = 0; i < values.Size(); ++i)
    result += values[i];
  return result;
}

tri6::Nodes face_geometry(const tet10::Nodes &nodes, const Face &face) {
  tri6::Nodes result;
  for (int i = 0; i < 6; ++i)
    result[i] = nodes[face[i]];
  return result;
}

std::array<double, 6> face_temperature(const mfem::Vector &values, const Face &face) {
  std::array<double, 6> result;
  for (int i = 0; i < 6; ++i)
    result[i] = values[face[i]];
  return result;
}

// Independent tensor-product Gauss integration on the Duffy triangle.
template <typename Integrand>
double integrate(const Integrand &value) {
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 20);
  double result = 0.;
  for (int i = 0; i < rule.GetNPoints(); ++i)
    for (int j = 0; j < rule.GetNPoints(); ++j) {
      const auto &a = rule.IntPoint(i), &b = rule.IntPoint(j);
      result += a.weight * b.weight * (1 - a.x) * value(a.x, (1 - a.x) * b.x);
    }
  return result;
}

void check_planar_balance() {
  const tet10::Nodes nodes{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1},
                            {.5, 0, 0}, {0, .5, 0}, {0, 0, .5}, {.5, .5, 0}, {.5, 0, .5}, {0, .5, .5}}};
  const auto K = thermal::conduction_capacity(nodes, .004, 1.).conduction_W_per_K;
  const auto cold_face = face_geometry(nodes, cooled), hot_face = face_geometry(nodes, heated);
  constexpr FaceBoundary inlet{.015}, exchange{0., .0001, 295., .8, 285.};
  const auto inward = thermal::boundary_terms(hot_face, {}, inlet);
  require(inward.tangent_W_per_K.MaxMaxNorm() == 0., "Prescribed inward flux produced a thermal tangent");
  mfem::Vector T(10), residual(10), correction(10);
  T = 300.;
  int updates = 0;
  for (; updates < 10; ++updates) {
    K.Mult(T, residual);
    auto tangent = K;
    const auto outward = thermal::boundary_terms(cold_face, face_temperature(T, cooled), exchange);
    for (int i = 0; i < 6; ++i) {
      residual[heated[i]] += inward.residual_W[i];
      residual[cooled[i]] += outward.residual_W[i];
      for (int j = 0; j < 6; ++j)
        tangent(cooled[i], cooled[j]) += outward.tangent_W_per_K(i, j);
    }
    if (residual.Normlinf() <= 1e-13)
      break;
    mfem::DenseMatrixInverse(tangent, true).Mult(residual, correction);
    T -= correction;
  }
  const auto face_T = face_temperature(T, cooled);
  const auto authored = thermal::boundary_terms(cold_face, face_T, exchange);
  const double reference = integrate([&](double u, double v) {
    const double a = 1 - u - v;
    const double Tq = a * (2 * a - 1) * face_T[0] + u * (2 * u - 1) * face_T[1] +
                      v * (2 * v - 1) * face_T[2] + 4 * (a * u * face_T[3] + u * v * face_T[4] + v * a * face_T[5]);
    return exchange.convection_W_per_mm2_K * (Tq - exchange.ambient_K) +
           exchange.emissivity * sigma * (std::pow(Tq, 4) - std::pow(exchange.surroundings_K, 4));
  });
  const double input = .5 * inlet.inward_flux_W_per_mm2;
  const double balance = std::abs(reference - input);
  const double integration_error = std::abs(reference - sum(authored.residual_W));
  require(updates < 10 && balance <= 1e-12 && integration_error <= 1e-12 &&
          std::abs(sum(inward.residual_W) + input) <= 1e-12, "Steady inward and outward heat did not balance");
  std::cout << "Planar Tet10 heat in " << input << " W, heat out " << reference
            << " W, balance error " << balance << " W, face integration error " << integration_error
            << " W, Newton updates " << updates << '\n';
}

void check_curved_radiation() {
  // The physical map is (u,v,-uv/2), so |dX/du x dX/dv| is known.
  const tri6::Nodes nodes{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {.5, 0, 0}, {.5, .5, -.125}, {0, .5, 0}}};
  constexpr FaceBoundary radiation{0., 0., 0., .72, 290.};
  const double area = integrate([](double u, double v) { return std::sqrt(1 + .25 * (u * u + v * v)); });
  std::array<double, 6> uniform;
  uniform.fill(350.);
  const auto terms = thermal::boundary_terms(nodes, uniform, radiation);
  const double expected = area * radiation.emissivity * sigma * (std::pow(350., 4) - std::pow(290., 4));
  const double curved_error = std::abs(sum(terms.residual_W) - expected);
  const auto inward = thermal::boundary_terms(nodes, uniform, {.025});
  require(curved_error <= 1e-13 && std::abs(sum(inward.residual_W) + .025 * area) <= 1e-13,
          "Curved thermal boundary power differed from the area reference");
  uniform.fill(radiation.surroundings_K);
  require(thermal::boundary_terms(nodes, uniform, radiation).residual_W.Normlinf() <= 1e-15,
          "Equal radiation temperatures did not cancel");
  uniform.fill(280.);
  require(sum(thermal::boundary_terms(nodes, uniform, radiation).residual_W) < 0.,
          "Colder face did not absorb radiation");

  const std::array<double, 6> temperature{310, 355, 335, 324, 348, 317};
  const mfem::Vector direction({.4, -.7, .3, .8, -1., .25});
  auto plus = temperature, minus = temperature;
  constexpr double h = 1e-3;
  for (int i = 0; i < 6; ++i) {
    plus[i] += h * direction[i];
    minus[i] -= h * direction[i];
  }
  auto finite_difference = thermal::boundary_terms(nodes, plus, radiation).residual_W;
  finite_difference -= thermal::boundary_terms(nodes, minus, radiation).residual_W;
  finite_difference /= 2 * h;
  const auto tangent = thermal::boundary_terms(nodes, temperature, radiation).tangent_W_per_K;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < i; ++j)
      require(tangent(i, j) == tangent(j, i), "Radiation tangent lost symmetry");
  mfem::Vector exact(6);
  tangent.Mult(direction, exact);
  finite_difference -= exact;
  const double tangent_error = finite_difference.Norml2() / exact.Norml2();
  require(tangent_error <= 1e-9 && direction * exact > 0., "Radiation tangent did not match centered difference");
  std::cout << "Curved area " << area << " mm^2, radiant power error " << curved_error
            << " W, relative radiation tangent error " << tangent_error << '\n';

  uniform.fill(-1.);
  try {
    thermal::boundary_terms(nodes, uniform, radiation);
    throw std::logic_error("Negative absolute temperature accepted in radiation");
  } catch (const std::invalid_argument &) {
  }
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  check_planar_balance();
  check_curved_radiation();
  std::cout << "PASS Tri6 flux, convection, radiation heat balance and tangent\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
