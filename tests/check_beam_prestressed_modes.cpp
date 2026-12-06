// SPDX-License-Identifier: MIT
#include "beam_prestressed_modes.hpp"

#include <iomanip>
#include <iostream>

namespace {
constexpr double E = 210000, I = 1500, length = 1000, area = 110, line_mass = 7800e-12 * area;
const double pi = std::acos(-1.), euler_N = E * I * std::pow(pi / length, 2);
using line_elements::MassForm;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

checkpoint::json read(const std::filesystem::path &path) {
  std::ifstream source(path);
  return checkpoint::json::parse(source);
}

template <typename Operation>
void rejects(Operation operation, const char *message) {
  try {
    operation();
  } catch (const std::runtime_error &error) {
    require(std::string_view(error.what()).find(message) != std::string_view::npos, error.what());
    return;
  } catch (const std::invalid_argument &error) {
    require(std::string_view(error.what()).find(message) != std::string_view::npos, error.what());
    return;
  }
  throw std::runtime_error("Invalid prestressed beam case was accepted");
}

double check_frequencies(const char *label, const std::vector<modal::Mode> &modes,
                         const std::vector<modal::Mode> &unloaded, double compression_N) {
  require(modes.size() == 3, "Expected three prestressed beam modes");
  double error = 0;
  for (int i = 0; i < 3; ++i) {
    const double wave = (i + 1) * pi / length, omega = modes[i].angular_frequency_rad_per_s;
    const double exact = std::sqrt((E * I * wave * wave - compression_N) * wave * wave / line_mass);
    const double shift = omega / unloaded[i].angular_frequency_rad_per_s;
    const double expected_shift = std::sqrt(1 - compression_N / (E * I * wave * wave));
    error = std::max(error, std::abs(omega / exact - 1));
    require(std::abs(shift / expected_shift - 1) <= 1e-4, "Prestressed frequency shift differs from analytical");
    std::cout << label << " mode " << i + 1 << ", " << omega / (2 * pi) << " Hz, analytical "
              << exact / (2 * pi) << " Hz, frequency ratio " << shift << ", analytical " << expected_shift << '\n';
  }
  return error;
}
} // namespace

int main(int argc, char **argv) try {
  require(argc == 2, "usage: check_beam_prestressed_modes results-directory");
  const std::filesystem::path out(argv[1]);
  const modal::Beam geometry{24, 4, length, E, 80000, area, I, line_mass, 0};
  auto compressed = geometry, tensioned = geometry, unstable = geometry;
  compressed.compression_N = .8 * euler_N;
  tensioned.compression_N = -.4 * euler_N;
  unstable.compression_N = 1.2 * euler_N;
  const modal::PrestressedBeam zero(geometry), compression(compressed), tension(tensioned), beyond_critical(unstable);
  zero.solve_preload(out / "unloaded.json", 4);
  compression.solve_preload(out / "half.json", 2);
  compression.solve_preload(out / "compressed.json", 4);
  tension.solve_preload(out / "tensioned.json", 4);
  beyond_critical.solve_preload(out / "unstable.json", 4);

  const auto intermediate = read(out / "half.json");
  const auto full = read(out / "compressed.json");
  require(intermediate.at("accepted_increments") == 2 && intermediate.at("load_factor") == .5 &&
          full.at("accepted_increments") == 4 && full.at("load_factor") == 1 &&
          intermediate.at("model_hash") == full.at("model_hash"), "Unexpected preload checkpoint metadata");
  const auto end_displacement = full.at("displacement").back().get<double>();
  require(std::abs(end_displacement + compressed.compression_N * length / (E * area)) <= 1e-12,
          "Static preload displacement differs from the axial reference");
  std::cout << std::setprecision(12);
  constexpr auto mass = MassForm::consistent;
  const auto unloaded = zero.modes_from_checkpoint(out / "unloaded.json", mass, 3);
  const double error = std::max({
      check_frequencies("Unloaded", unloaded, unloaded, 0),
      check_frequencies("Half compression", compression.modes_from_checkpoint(out / "half.json", mass, 3),
                        unloaded, .5 * compressed.compression_N),
      check_frequencies("Full compression", compression.modes_from_checkpoint(out / "compressed.json", mass, 3),
                        unloaded, compressed.compression_N),
      check_frequencies("Tension", tension.modes_from_checkpoint(out / "tensioned.json", mass, 3),
                        unloaded, tensioned.compression_N)});
  require(error <= 1e-4 && full == read(out / "compressed.json"), "Loaded beam frequency or checkpoint changed");
  auto modified = compressed;
  modified.inertia_mm4 *= 2;
  rejects([&] { modal::PrestressedBeam(modified).modes_from_checkpoint(out / "compressed.json", mass, 3); }, "model hash");
  auto damaged = full;
  damaged["displacement"][5] = 0.;
  checkpoint::write(out / "invalid-displacement.json", damaged);
  rejects([&] { compression.modes_from_checkpoint(out / "invalid-displacement.json", mass, 3); }, "axial equilibrium");
  rejects([&] { beyond_critical.modes_from_checkpoint(out / "unstable.json", mass, 3); }, "negative eigenvalue");
  std::cout << "Max relative frequency error " << error << ", compressed end displacement " << end_displacement
            << " mm\nPASS loaded beam checkpoint and analytical prestressed modes\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
