// SPDX-License-Identifier: MIT
#include "forming_springback.hpp"

#include <array>
#include <iomanip>
#include <iostream>

namespace {
using forming::Kinematics;
using forming::SectionState;

constexpr double young = 210000., yield = 350., width = 3., imposed = 0.005;
constexpr double area_inertia = width * 8. / 12.;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

template <typename Field>
std::array<double, 2> integrate(const SectionState &state, const Field &field) {
  std::array<double, 2> result{};
  const auto &edges = state.edges_mm;
  for (std::size_t i = 0; i < state.layers.size(); ++i) {
    const double center = 0.5 * (edges[i] + edges[i + 1]);
    const double h = 0.5 * (edges[i + 1] - edges[i]);
    for (double xi : {-1. / std::sqrt(3.), 1. / std::sqrt(3.)}) {
      const double z = center + xi * h;
      const auto &local = state.layers[i];
      const double value = field(z, local.plastic_strain + local.slope_per_mm * h * xi);
      result[0] += h * value;
      result[1] += h * value * z;
    }
  }
  return result;
}

std::vector<double> mesh(int layers, double stretch) {
  std::vector<double> result;
  for (int i = 0; i <= layers; ++i)
    result.push_back(-1. + 2. * std::pow(static_cast<double>(i) / layers, stretch));
  return result;
}

forming::PlasticMoments check_conservation(const SectionState &source, const SectionState &target) {
  const auto strain = [](double, double p) { return p; };
  const auto donor = integrate(source, strain), receiver = integrate(target, strain);
  return {std::abs(donor[0] - receiver[0]), std::abs(donor[1] - receiver[1])};
}

forming::PlasticMoments check_arbitrary_source() {
  const SectionState source{{-1., -0.43, 0.07, 0.57, 1.},
                            {{0.002, 0.001}, {0.004, -0.002}, {-0.001, 0.003}, {0.006, 0.005}}};
  const auto target = forming::remap(source, {-1., -0.81, -0.29, 0.11, 0.33, 0.97, 1.});
  // The offset and first moment are both nonzero in this discontinuous donor.
  const auto independent = integrate(source, [](double, double p) { return p; });
  require(std::abs(independent[0]) > 1e-5 && std::abs(independent[1]) > 1e-5,
          "Arbitrary remap fixture did not exercise both moments");
  const auto error = check_conservation(source, target);
  require(error.integral_mm < 1e-13 && error.first_moment_mm2 < 1e-13,
          "Nonmatching remap lost plastic strain or its first moment");

  const auto release = forming::release_tools(target);
  require(std::abs(release.axial_strain - independent[0] / 2.) < 1e-13 &&
              std::abs(release.curvature_per_mm - 1.5 * independent[1]) < 1e-13,
          "Asymmetric transferred state gave incorrect free extension or curvature");
  return error;
}

std::array<double, 2> resultants(const SectionState &state, Kinematics kinematics) {
  return integrate(state, [=](double z, double plastic) {
    return width * young * (kinematics.axial_strain + kinematics.curvature_per_mm * z - plastic);
  });
}

template <typename Check> void must_reject(Check check) {
  try {
    check();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("Invalid forming state accepted");
}
} // namespace

int main() try {
  const double elastic_core = yield / (young * imposed);
  // Integrate the elastic core and constant outer yield stresses.
  const double formed_moment = width * yield * (1. - elastic_core * elastic_core / 3.);
  const double reference = imposed - formed_moment / (young * area_inertia);
  std::cout << std::setprecision(9);
  auto peak_remap = check_arbitrary_source();
  double previous_error = 1., peak_force = 0., peak_residual_moment = 0., peak_residual_stress = 0.;
  for (int layers : {8, 16, 32, 64}) {
    const auto formed = forming::form_to_curvature(mesh(layers, 1.), imposed, young, yield);
    const auto transferred = forming::remap(formed, mesh(3 * layers / 2 + 1, 1.2));
    const auto remap_error = check_conservation(formed, transferred);
    peak_remap.integral_mm = std::max(peak_remap.integral_mm, remap_error.integral_mm);
    peak_remap.first_moment_mm2 =
        std::max(peak_remap.first_moment_mm2, remap_error.first_moment_mm2);
    const auto released = forming::release_tools(transferred);
    const auto [force, moment] = resultants(transferred, released);
    peak_force = std::max(peak_force, std::abs(force));
    peak_residual_moment = std::max(peak_residual_moment, std::abs(moment));
    for (std::size_t i = 0; i < transferred.layers.size(); ++i) {
      const auto &layer = transferred.layers[i];
      const double a = transferred.edges_mm[i], b = transferred.edges_mm[i + 1];
      for (double z : {a, b}) {
        const double plastic = layer.plastic_strain + layer.slope_per_mm * (z - 0.5 * (a + b));
        const double stress =
            young * (released.axial_strain + released.curvature_per_mm * z - plastic);
        peak_residual_stress = std::max(peak_residual_stress, std::abs(stress));
      }
    }

    const auto before_release = resultants(formed, {0., imposed});
    const double error = std::abs(released.curvature_per_mm - reference);
    require(std::abs(released.curvature_per_mm - forming::release_tools(formed).curvature_per_mm) <
                1e-13,
            "Changing the through-thickness mesh altered retained curvature");
    require(std::abs(imposed - released.curvature_per_mm -
                     before_release[1] / (young * area_inertia)) < 1e-13,
            "Tool release did not recover the elastic curvature change");
    require(error < 0.35 * previous_error, "Springback did not converge under layer refinement");
    previous_error = error;
    std::cout << layers << " donor layers: retained curvature " << released.curvature_per_mm
              << " 1/mm, error " << error << " 1/mm\n";
  }
  require(previous_error < 1e-6 && peak_remap.integral_mm < 1e-13 &&
              peak_remap.first_moment_mm2 < 1e-13 && peak_force < 1e-10 &&
              peak_residual_moment < 1e-10 && peak_residual_stress < yield,
          "Springback reference, remap or free resultants exceeded tolerance");

  const auto elastic = forming::form_to_curvature(mesh(8, 1.), 0.0005, young, yield);
  require(forming::release_tools(elastic).curvature_per_mm == 0.,
          "Elastic bending retained permanent curvature");
  const auto reversed = forming::form_to_curvature(mesh(64, 1.), -imposed, young, yield);
  require(std::abs(forming::release_tools(reversed).curvature_per_mm + reference) < 1e-6,
          "Reversed bending produced incorrect retained curvature");
  must_reject([&] { forming::remap(elastic, {-0.99, 0., 1.}); });
  must_reject([&] { forming::remap(elastic, {-1., -1., 1.}); });
  std::cout << "Reference curvature " << reference << " 1/mm, peak transfer errors "
            << peak_remap.integral_mm << " mm and " << peak_remap.first_moment_mm2
            << " mm², released force " << peak_force << " N and moment " << peak_residual_moment
            << " N mm, peak residual stress " << peak_residual_stress
            << " MPa\nPASS conservative forming transfer and refined elastic springback\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
