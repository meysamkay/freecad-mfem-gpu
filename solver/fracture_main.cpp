// SPDX-License-Identifier: MIT
#include "fracture_device.hpp"

#include <nlohmann/json.hpp>

#include <fstream>
#include <iostream>
#include <string_view>

namespace {
using nlohmann::json;
namespace device = fracture_device;

void require(bool valid, const char *message) {
  if (!valid)
    throw std::runtime_error(message);
}

double real(const json &value) {
  require(value.is_number() && std::isfinite(value.get<double>()), "Expected finite fracture data");
  return value.get<double>();
}

fracture::Point2 pair(const json &entry) {
  require(entry.is_array() && entry.size() == 2,
          "Expected two fracture coordinates or intensities");
  return {real(entry[0]), real(entry[1])};
}

int count(const json &entries) {
  require(entries.is_array() && !entries.empty() &&
              entries.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
          "Expected nonempty fracture batch");
  return static_cast<int>(entries.size());
}

void finish(bool cuda, const void *input, const void *output) {
#ifdef MFEM_USE_CUDA
  if (cuda) {
    require(cudaDeviceSynchronize() == cudaSuccess, "Fracture CUDA kernel failed");
    for (const auto *pointer : {input, output}) {
      cudaPointerAttributes attributes{};
      require(cudaPointerGetAttributes(&attributes, pointer) == cudaSuccess &&
                  attributes.type == cudaMemoryTypeDevice,
              "Fracture batch buffer is not CUDA resident");
    }
  }
#else
  (void)cuda;
  (void)input;
  (void)output;
#endif
}

json solve(const json &job, bool cuda) {
  require(job.at("schema") == "mfem_fracture_batch_v1", "Unsupported fracture job schema");
  const auto &cohesion = job.at("cohesive");
  const cohesive::ModeI law(real(cohesion.at("stiffness_MPa_per_mm")),
                            real(cohesion.at("strength_MPa")),
                            real(cohesion.at("fracture_energy_N_per_mm")));
  const auto &area_rows = cohesion.at("areas_mm2");
  const int sites = count(area_rows);
  std::vector<double> areas;
  for (const auto &entry : area_rows) {
    const double area = real(entry);
    require(area > 0., "Fracture reference area must be positive");
    areas.push_back(area);
  }

  const auto &cracks = job.at("cracks");
  const double toughness = real(cracks.at("toughness_MPa_sqrt_mm"));
  const double step = real(cracks.at("step_mm"));
  require(toughness > 0. && step > 0., "Crack toughness and advance length must be positive");
  const auto &tip_rows = cracks.at("tips");
  const int tip_count = count(tip_rows);
  std::vector<fracture::CrackTip> accepted_tips;
  for (const auto &entry : tip_rows)
    accepted_tips.push_back({pair(entry.at("position_mm")), pair(entry.at("direction"))});
  std::vector<double> accepted_opening(sites);
  mfem::Array<device::OpeningQuery> openings(sites);
  mfem::Array<device::OpeningResult> cohesive_results(sites);
  mfem::Array<device::GrowthQuery> queries(tip_count);
  mfem::Array<device::GrowthResult> growth_results(tip_count);

  const auto &increments = job.at("increments");
  const int launches = count(increments);
  auto attempts = json::array();
  int accepted_steps = 0;
  for (const auto &increment : increments) {
    const bool accept = increment.at("accept").get<bool>();
    const auto &opening = increment.at("openings_mm");
    const auto &stresses = increment.at("stress_intensity_MPa_sqrt_mm");
    require(count(opening) == sites && count(stresses) == tip_count,
            "Fracture input batch size changed");
    auto *opening_queries = openings.HostWrite();
    for (int i = 0; i < sites; ++i)
      opening_queries[i] = {real(opening[i]), accepted_opening[i]};
    auto *growth_queries = queries.HostWrite();
    for (int i = 0; i < tip_count; ++i) {
      const auto intensity = pair(stresses[i]);
      growth_queries[i] = {accepted_tips[i], {intensity[0], intensity[1]}};
    }

    const auto *in_opening = openings.Read();
    auto *out_opening = cohesive_results.Write();
    device::evaluate_opening(sites, law.coefficients(), in_opening, out_opening);
    finish(cuda, in_opening, out_opening);
    const auto *in_growth = queries.Read();
    auto *out_growth = growth_results.Write();
    device::evaluate_growth(tip_count, toughness, step, in_growth, out_growth);
    finish(cuda, in_growth, out_growth);

    const auto *site = cohesive_results.HostRead();
    const auto *tip = growth_results.HostRead();
    auto site_rows = json::array(), growth_rows = json::array();
    double stored = 0., dissipated = 0.;
    for (int i = 0; i < sites; ++i) {
      require(site[i].valid, "Invalid cohesive trial");
      const auto &r = site[i];
      stored += areas[i] * r.stored_energy_N_per_mm;
      dissipated += areas[i] * r.dissipated_energy_N_per_mm;
      site_rows.push_back({{"traction_MPa", r.traction_MPa},
                           {"tangent_MPa_per_mm", r.tangent_MPa_per_mm},
                           {"damage", r.damage},
                           {"max_opening_mm", r.max_opening_mm}});
    }
    for (int i = 0; i < tip_count; ++i) {
      require(tip[i].status == fracture::detail::GrowthStatus::ok, "Invalid crack-growth trial");
      const auto &r = tip[i].value;
      growth_rows.push_back({{"position_mm", r.tip.position_mm},
                             {"direction", r.tip.direction},
                             {"kink_rad", r.kink_rad},
                             {"hoop_intensity_MPa_sqrt_mm", r.hoop_intensity_MPa_sqrt_mm},
                             {"advanced", r.advanced}});
    }
    require(std::isfinite(stored) && std::isfinite(dissipated), "Fracture energy is out of range");
    if (accept) {
      for (int i = 0; i < sites; ++i)
        accepted_opening[i] = site[i].max_opening_mm;
      for (int i = 0; i < tip_count; ++i)
        accepted_tips[i] = tip[i].value.tip;
      ++accepted_steps;
    }
    attempts.push_back({{"accepted", accept},
                        {"accepted_steps", accepted_steps},
                        {"trial_cohesive_sites", std::move(site_rows)},
                        {"trial_crack_tips", std::move(growth_rows)},
                        {"trial_stored_energy_N_mm", stored},
                        {"trial_dissipated_energy_N_mm", dissipated}});
  }
  const char *backend = cuda ? "cuda" : "cpu";
  return {{"schema", "mfem_fracture_batch_result_v1"},
          {"backend", backend},
          {"stage_backend",
           {{"cohesive_update", backend},
            {"crack_advance", backend},
            {"packing_commit_output", "cpu"}}},
          {"cohesive_batches", launches},
          {"growth_batches", launches},
          {"attempts", std::move(attempts)}};
}
} // namespace

int main(int argc, char **argv) {
  try {
    require(argc == 4, "Usage: mfem-fracture cpu|cuda JOB.json RESULT.json");
    const std::string_view backend = argv[1];
    require(backend == "cpu" || backend == "cuda", "Expected cpu or cuda fracture backend");
    const bool cuda = backend == "cuda";
    if (cuda) {
#ifdef MFEM_USE_CUDA
      int devices = 0;
      const auto status = cudaGetDeviceCount(&devices);
      if (status != cudaSuccess || devices < 1) {
        std::cerr << "cudaGetDeviceCount: " << cudaGetErrorName(status)
                  << ", visible devices=" << devices << '\n';
        return 2;
      }
#else
      throw std::runtime_error("Fracture executable built without CUDA");
#endif
    }
    mfem::Device backend_configuration(argv[1]);
    require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA),
            "Native CUDA backend was not enabled");
    std::ifstream input(argv[2]);
    require(bool(input), "Cannot open fracture job");
    const auto result = solve(json::parse(input), cuda);
    std::ofstream output(argv[3]);
    require(bool(output << result.dump(2) << '\n' << std::flush), "Cannot write fracture result");
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "MFEM fracture: " << error.what() << '\n';
    return 1;
  }
}
