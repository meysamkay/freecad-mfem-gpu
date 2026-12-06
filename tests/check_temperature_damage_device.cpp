// SPDX-License-Identifier: MIT
#include "temperature_damage_device.hpp"

#include <mfem.hpp>

#include <iomanip>
#include <iostream>
#include <limits>
#include <string_view>

namespace {
namespace dev = temperature_damage_device;
using crack_band_damage::Material;

constexpr int point_count = 129;
constexpr double E = 2000, strength = 10, area = 3, length = 4;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

void verify_residency(std::initializer_list<const void *> pointers, bool cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda)
    for (const auto *pointer : pointers) {
      cudaPointerAttributes attributes{};
      require(cudaPointerGetAttributes(&attributes, pointer) == cudaSuccess && attributes.type == cudaMemoryTypeDevice,
              "temperature/damage buffer is not CUDA resident");
    }
#else
  (void)pointers;
  (void)cuda;
#endif
}

std::array<double, 2> table_series(bool cuda) {
  const material_table::Table cpu({250, 300, 300, 400}, {.1, 1, 1, 4},
                                  {.20, .22, .26, .28,
                                   .23, .25, .29, .31,
                                   .24, .27, .31, .33,
                                   .29, .32, .36, .40});
  const auto host = cpu.view();
  mfem::Vector temperatures(host.temperature_count), rates(host.rate_count),
      values(host.temperature_count * host.rate_count);
  std::copy_n(host.temperatures, temperatures.Size(), temperatures.HostWrite());
  std::copy_n(host.rates, rates.Size(), rates.HostWrite());
  std::copy_n(host.values, values.Size(), values.HostWrite());
  const material_table::View table{temperatures.Read(), rates.Read(), values.Read(),
                                   host.temperature_count, host.rate_count};
  mfem::Array<dev::Query> queries(point_count + 1);
  auto *input = queries.HostWrite();
  input[0] = {275, .55};
  input[1] = {400, 1};
  const double t[] = {0, 250, std::nextafter(300., 250.), 300, std::nextafter(300., 400.), 400, 900};
  const double r[] = {0, .1, std::nextafter(1., 0.), 1, std::nextafter(1., 2.), 4, 400};
  int row = 2;
  for (double temperature : t)
    for (double rate : r)
      input[row++] = {temperature, rate};
  for (; row < point_count; ++row)
    input[row] = {230. + 2 * row, .03 * (row - 50)};
  input[point_count] = {300, std::numeric_limits<double>::quiet_NaN()};
  const auto *q = queries.Read();
  mfem::Array<dev::TableResult> results(queries.Size());
  auto *out = results.Write();
  verify_residency({table.temperatures, table.rates, table.values, q, out}, cuda);
  dev::evaluate_table(queries.Size(), table, q, out);
  const auto *result = results.HostRead();
  const auto *reference = queries.HostRead();
  double error = 0;
  for (int i = 0; i < point_count; ++i) {
    require(result[i].valid == 1, "valid table lookup was rejected");
    error = std::max(error, std::abs(result[i].value - cpu.evaluate(reference[i].temperature_K, reference[i].rate_per_s)));
  }
  require(result[point_count].valid == 0, "nonfinite rate was accepted");
  require(error <= 1e-14 && std::abs(result[0].value - .225) <= 1e-14 && result[1].value == .36,
          "temperature/rate parity or environmental inputs disagree");
  std::cout << "Temperature/rate maximum difference " << error
            << " N/mm, selected fracture energies " << result[0].value << " and " << result[1].value << " N/mm\n";
  return {result[0].value, result[1].value};
}

class DamageBatch {
public:
  DamageBatch(const std::vector<Material> &materials, bool cuda)
      : coefficients_(materials.size()), strain_(materials.size()), accepted_(materials.size()),
        trial_(materials.size()), results_(materials.size()), verify_(cuda) {
    accepted_ = 0.;
    auto *c = coefficients_.HostWrite();
    for (int i = 0; i < coefficients_.Size(); ++i)
      c[i] = materials[i].coefficients();
  }

  const dev::DamageResult *evaluate(const std::vector<double> &strain) {
    std::copy(strain.begin(), strain.end(), strain_.HostWrite());
    const auto *c = coefficients_.Read();
    const auto *e = strain_.Read(), *a = accepted_.Read();
    auto *t = trial_.Write();
    auto *r = results_.Write();
    if (verify_) {
      verify_residency({c, e, a, t, r}, true);
      verify_ = false;
    }
    dev::evaluate_damage(strain_.Size(), c, e, a, t, r);
    return results_.HostRead();
  }

  const double *accepted() const { return accepted_.HostRead(); }
  const double *trial() const { return trial_.HostRead(); }
  void commit() { accepted_.Swap(trial_); }

private:
  mfem::Array<crack_band_damage::Coefficients> coefficients_;
  mfem::Vector strain_, accepted_, trial_;
  mfem::Array<dev::DamageResult> results_;
  bool verify_;
};

void damage_series(bool cuda) {
  std::vector<Material> materials;
  for (int i = 0; i < point_count; ++i)
    materials.emplace_back(E, strength, .25, .5 + .005 * i);
  DamageBatch batch(materials, cuda);
  std::vector<double> strain(point_count);
  std::vector<crack_band_damage::State> history(point_count);
  double stress = 0, tangent = 0, energy = 0, state = 0;
  for (double load : {.001, .005, .017, .009, -.012, .022, .12, .01}) {
    for (int i = 0; i < point_count; ++i)
      strain[i] = load * (1 + .002 * i);
    const auto *response = batch.evaluate(strain);
    const auto *trial = batch.trial();
    for (int i = 0; i < point_count; ++i) {
      require(response[i].valid == 1, "valid damage point was rejected");
      const auto cpu = materials[i].evaluate(strain[i], history[i]);
      stress = std::max(stress, std::abs(cpu.stress_MPa - response[i].stress_MPa));
      tangent = std::max(tangent, std::abs(cpu.tangent_MPa - response[i].tangent_MPa));
      energy = std::max({energy, std::abs(cpu.dissipated_energy_MPa - response[i].dissipated_energy_MPa),
                         std::abs(cpu.stored_energy_MPa - response[i].stored_energy_MPa)});
      state = std::max({state, std::abs(cpu.damage - response[i].damage),
                        std::abs(cpu.state.max_tensile_strain - trial[i])});
      history[i] = cpu.state;
    }
    batch.commit();
  }
  const auto *accepted = batch.accepted();
  const std::vector<double> snapshot(accepted, accepted + point_count);
  std::fill(strain.begin(), strain.end(), .4);
  strain[0] = std::numeric_limits<double>::quiet_NaN();
  const auto *rejected = batch.evaluate(strain);
  require(rejected[0].valid == 0 && rejected[1].valid == 1 &&
          std::equal(snapshot.begin(), snapshot.end(), batch.accepted()),
          "rejecting a partially valid damage batch changed accepted history");
  std::cout << "Damage maximum stress error " << stress << " MPa, tangent " << tangent
            << " MPa, energy density " << energy << " MPa, state " << state << '\n';
  require(stress <= 1e-11 && tangent <= 1e-10 && energy <= 1e-12 && state <= 1e-12,
          "damage material-point parity exceeded tolerance");
}

struct MeshResult { double work, dissipation; };

MeshResult solve_bar(int elements, double Gf, double expected_Gf, bool cuda) {
  const double h = length / elements;
  const int weak = elements / 2;
  std::vector<Material> materials(elements, Material(E, 1.2 * strength, Gf, h));
  materials[weak] = Material(E, strength, Gf, h);
  DamageBatch batch(materials, cuda);
  std::vector<double> strain(elements);
  const double peak = length * strength / E, final = 2 * expected_Gf / strength;
  double work = 0, previous_U = 0, previous_force = 0, dissipation = 0;
  double force_error = 0, interior_error = 0, energy_balance = 0;
  for (int step = 1; step <= 32; ++step) {
    const double U = step <= 8 ? peak * step / 8 : peak + (final - peak) * (step - 8) / 24;
    // Solve the statically condensed bar equation using the active backend
    // for the weak element's stress on every trial.
    double low = 0, high = U / h;
    std::fill(strain.begin(), strain.end(), 0.);
    double axial = 0;
    for (int i = 0; i < 45; ++i) {
      strain[weak] = (low + high) / 2;
      const auto row = batch.evaluate(strain)[weak];
      require(row.valid == 1, "weak element trial failed");
      axial = row.stress_MPa;
      if (h * strain[weak] + (length - h) * axial / E < U)
        low = strain[weak];
      else
        high = strain[weak];
    }
    const double weak_strain = strain[weak];
    std::fill(strain.begin(), strain.end(), axial / E);
    strain[weak] = weak_strain;
    const auto *points = batch.evaluate(strain);
    const double force = area * points[elements - 1].stress_MPa;
    const double expected = area * strength * (U <= peak ? U / peak : (final - U) / (final - peak));
    force_error = std::max(force_error, std::abs(force - expected));
    require(std::abs(h * weak_strain + (length - h) * axial / E - U) <= 1e-13,
            "bar displacement constraint failed");
    double stored = 0;
    dissipation = 0;
    for (int i = 0; i < elements; ++i) {
      require(points[i].valid == 1 && (i == weak || points[i].damage == 0), "invalid or delocalized bar damage");
      interior_error = std::max(interior_error, std::abs(force - area * points[i].stress_MPa));
      stored += area * h * points[i].stored_energy_MPa;
      dissipation += area * h * points[i].dissipated_energy_MPa;
    }
    batch.commit();
    work += .5 * (force + previous_force) * (U - previous_U);
    energy_balance = std::max(energy_balance, std::abs(work - stored - dissipation));
    previous_U = U;
    previous_force = force;
  }
  std::cout << elements << " elements, Gf " << expected_Gf << " N/mm, dissipation " << dissipation
            << " N mm, work " << work << " N mm, force error " << force_error << " N, interior residual "
            << interior_error << " N, energy balance " << energy_balance << " N mm\n";
  require(force_error <= 1e-9 && interior_error <= 1e-9 && energy_balance <= 1e-10 &&
          std::abs(dissipation - area * expected_Gf) <= 1e-10 && std::abs(work - area * expected_Gf) <= 1e-10,
          "structural response did not match the independent bar reference");
  return {work, dissipation};
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 2 ? argv[1] : "";
  require(backend == "cpu" || backend == "debug" || backend == "cuda",
          "usage: check_temperature_damage_device cpu|debug|cuda");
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
  const auto Gf = table_series(cuda);
  damage_series(cuda);
  const double expected[] = {.225, .36};
  for (int i = 0; i < 2; ++i) {
    const auto coarse = solve_bar(4, Gf[i], expected[i], cuda);
    const auto fine = solve_bar(8, Gf[i], expected[i], cuda);
    require(std::abs(coarse.work - fine.work) <= 1e-10 &&
            std::abs(coarse.dissipation - fine.dissipation) <= 1e-10, "bar energy changed under mesh refinement");
  }
  std::cout << "PASS " << backend << " temperature/rate and damage material series and structural sensitivity\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
