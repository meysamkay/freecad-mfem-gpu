// SPDX-License-Identifier: MIT
#include "fatigue_cycles.hpp"
#include "forming_springback.hpp"
#include "strain_life.hpp"

#ifdef __CUDACC__
#include "forming_fatigue_cuda.cuh"
#endif

#include <nlohmann/json.hpp>

#include <fstream>
#include <iostream>

namespace {
using nlohmann::json;

double real(const json &value) {
  if (!value.is_number() || !std::isfinite(value.get<double>()))
    throw std::invalid_argument("Forming and fatigue inputs must be finite numbers");
  return value.get<double>();
}

std::vector<double> numbers(const json &values) {
  if (!values.is_array())
    throw std::invalid_argument("Expected an array of forming or fatigue samples");
  std::vector<double> result;
  result.reserve(values.size());
  for (const auto &value : values)
    result.push_back(real(value));
  return result;
}

json bending_history(const json &job, [[maybe_unused]] bool cuda) {
  const auto &material = job.at("material");
  const double young = real(material.at("young_MPa")), yield = real(material.at("yield_MPa"));
  const double width = real(job.at("width_mm")), imposed = real(job.at("imposed_curvature_per_mm"));
  if (!(width > 0.))
    throw std::invalid_argument("Forming strip width must be positive");
  const auto edges = numbers(job.at("source_edges_mm"));
  const auto formed =
#ifdef __CUDACC__
      cuda ? forming_fatigue_cuda::form(edges, imposed, young, yield) :
#endif
           forming::form_to_curvature(edges, imposed, young, yield);
  const auto transferred = forming::remap(formed, numbers(job.at("target_edges_mm")));
  const auto released = forming::release_tools(transferred);

  auto record = [=](const char *stage, const forming::SectionState &state,
                    forming::Kinematics kinematics) {
    const auto moments = forming::plastic_moments(state);
    const double thickness = state.edges_mm.back() - state.edges_mm.front();
    const double inertia = thickness * thickness * thickness / 12.;
    const double force =
        width * young * (thickness * kinematics.axial_strain - moments.integral_mm);
    const double bending =
        width * young * (inertia * kinematics.curvature_per_mm - moments.first_moment_mm2);
    if (!std::isfinite(force) || !std::isfinite(bending))
      throw std::runtime_error("Forming sectional resultants are out of range");
    return json{{"stage", stage},
                {"axial_strain", kinematics.axial_strain},
                {"curvature_per_mm", kinematics.curvature_per_mm},
                {"force_N", force},
                {"moment_N_mm", bending},
                {"plastic_integral_mm", moments.integral_mm},
                {"plastic_first_moment_mm2", moments.first_moment_mm2}};
  };
  auto layers = [](const forming::SectionState &state) {
    auto values = json::array();
    for (const auto &[strain, slope] : state.layers)
      values.push_back({{"plastic_strain", strain}, {"slope_per_mm", slope}});
    return json{{"edges_mm", state.edges_mm}, {"layers", std::move(values)}};
  };
  return {{"stages", json::array({record("formed", formed, {0., imposed}),
                                  record("transferred", transferred, {0., imposed}),
                                  record("released", transferred, released)})},
          {"formed_state", layers(formed)},
          {"transferred_state", layers(transferred)}};
}

json fatigue_history(const json &job, [[maybe_unused]] bool cuda) {
  const auto &material = job.at("material");
  const fatigue::StrainLife law(real(material.at("young_MPa")), real(material.at("strength_MPa")),
                                real(material.at("ductility")), real(material.at("b")),
                                real(material.at("c")));
  const auto correction = job.value("correction", std::string("none"));
  if (correction != "none" && correction != "swt")
    throw std::invalid_argument("Fatigue correction must be none or swt");
  const bool counted = job.contains("cycles"), swt = correction == "swt";
  if (counted == job.contains("strain_history") || (swt && !counted))
    throw std::invalid_argument(
        "Supply a strain history or counted cycles. SWT requires cycle peak stresses.");

  std::vector<fatigue::Cycle> cycles;
  std::vector<double> peak_stresses;
  if (counted) {
    const auto &rows = job.at("cycles");
    if (!rows.is_array() || rows.empty())
      throw std::invalid_argument("Expected nonempty fatigue cycle array");
    for (const auto &row : rows) {
      cycles.push_back({real(row.at("strain_range")), real(row.value("mean_strain", json(0.))),
                        real(row.at("count"))});
      if (swt)
        peak_stresses.push_back(real(row.at("maximum_stress_MPa")));
    }
  } else {
    cycles = fatigue::rainflow(numbers(job.at("strain_history")));
  }

#ifdef __CUDACC__
  const auto device_cycles = cuda ? forming_fatigue_cuda::evaluate(law, swt, cycles, peak_stresses)
                                  : std::vector<forming_fatigue_cuda::CycleResult>{};
#endif
  auto history = json::array();
  std::vector<fatigue::Cycle> one(1);
  long double damage = 0.;
  for (std::size_t i = 0; i < cycles.size(); ++i) {
    const auto cycle = cycles[i];
    double life = std::numeric_limits<double>::infinity();
    double increment;
#ifdef __CUDACC__
    if (cuda) {
      life = device_cycles[i].life;
      increment = device_cycles[i].damage;
    } else
#endif
    {
      one.front() = cycle;
      increment = fatigue::miner_damage(one, [&](double amplitude, double) {
        life = swt ? law.swt_cycles(amplitude, peak_stresses[i]) : law.cycles(amplitude);
        return life;
      });
    }
    damage += increment;
    const double accumulated = static_cast<double>(damage);
    if (!std::isfinite(accumulated))
      throw std::overflow_error("Cumulative fatigue damage is out of range");
    json row{{"strain_range", cycle.range},
             {"mean_strain", cycle.mean},
             {"count", cycle.count},
             {"cycles_to_failure", std::isfinite(life) ? json(life) : json(nullptr)},
             {"damage", increment},
             {"cumulative_damage", accumulated}};
    if (swt)
      row["maximum_stress_MPa"] = peak_stresses[i];
    history.push_back(std::move(row));
  }
  return {{"correction", correction},
          {"cycles", std::move(history)},
          {"total_damage", static_cast<double>(damage)}};
}

json solve(const json &job) {
  if (job.at("schema") != "mfem_forming_fatigue_v1")
    throw std::invalid_argument("Unsupported forming/fatigue job schema");
  const auto analysis = job.at("analysis");
  const auto backend = job.value("backend", std::string("cpu"));
  if (backend != "cpu" && backend != "cuda")
    throw std::invalid_argument("Expected cpu or cuda forming/fatigue backend");
  const bool cuda = backend == "cuda";
  if (cuda) {
#ifdef __CUDACC__
    forming_fatigue_cuda::require_device();
#else
    throw std::runtime_error("Forming/fatigue executable built without CUDA");
#endif
  }
  json result;
  if (analysis == "forming")
    result = bending_history(job, cuda);
  else if (analysis == "fatigue")
    result = fatigue_history(job, cuda);
  else
    throw std::invalid_argument("Expected forming or fatigue analysis");
  result["schema"] = "mfem_forming_fatigue_result_v1";
  result["analysis"] = analysis;
  result["backend"] = backend;
  if (cuda) {
    const bool forming = analysis == "forming";
    const auto count = forming ? result["formed_state"]["layers"].size() : result["cycles"].size();
    result["cuda"] = {{"kernel_launches", 1}, {"processed_items", count}, {"device_storage", true}};
    result["stage_backend"] =
        forming ? json{{"layer_update", "cuda"},
                       {"remap", "cpu"},
                       {"release", "cpu"},
                       {"section_resultants_output", "cpu"}}
                : json{{"rainflow", job.contains("strain_history") ? "cpu" : "unused"},
                       {"cycle_life_damage", "cuda"},
                       {"cumulative_damage_output", "cpu"}};
  }
  return result;
}
} // namespace

int main(int argc, char **argv) {
  try {
    if (argc != 3)
      throw std::invalid_argument("Usage: mfem-forming-fatigue JOB.json RESULT.json");
    std::ifstream input(argv[1]);
    if (!input)
      throw std::runtime_error("Cannot open forming/fatigue job");
    const auto result = solve(json::parse(input));
    std::ofstream output(argv[2]);
    if (!(output << result.dump(2) << '\n' << std::flush))
      throw std::runtime_error("Cannot write forming/fatigue result");
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "MFEM forming/fatigue: " << error.what() << '\n';
    return 1;
  }
}
