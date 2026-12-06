// SPDX-License-Identifier: MIT
#include "job_reader.hpp"

#include <fstream>
#include <iostream>

namespace {
using job_reader::json;

void check(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

template <typename Mutate>
void reject(json input, const char *message, Mutate mutate) {
  mutate(input);
  try {
    job_reader::read(std::move(input));
  } catch (const std::runtime_error &error) {
    if (std::string(error.what()).find(message) == std::string::npos)
      throw;
    return;
  }
  throw std::runtime_error(std::string("reader should reject: ") + message);
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 3)
    throw std::runtime_error("usage: check_contact_pair_reader rigid-plane.json multi-pair.json");
  std::ifstream old_file(argv[1]), new_file(argv[2]);
  const auto legacy_input = json::parse(old_file);
  const auto legacy = job_reader::read(legacy_input);
  check(legacy.element_type == job_reader::ElementType::tet4 &&
            legacy_input.at("contact").at("type") == "rigid_plane" &&
            legacy.input == legacy_input && !legacy.surface_contact,
        "legacy rigid-plane input was changed");

  const auto input = json::parse(new_file);
  const auto job = job_reader::read(input);
  check(job.surface_contact.has_value() && job.input == input, "multi-pair input was not retained");
  const auto &contact = *job.surface_contact;
  check(contact.surfaces.size() == 4 && contact.pairs.size() == 2, "wrong set or pair count");
  const auto &first = contact.pairs[0], &second = contact.pairs[1];
  check(first.id == "lower-interface" && first.slave == 1 && first.master == 0 &&
            first.penalty_N_per_mm3 == 2500 && first.search_distance_mm == 0.2 &&
            second.id == "upper-interface" && second.slave == 3 && second.master == 2 &&
            second.penalty_N_per_mm3 == 5000 && second.search_distance_mm == 0.3,
        "wrong pair IDs, surface indices or controls");
  const auto &base = contact.surfaces[0].facets.at(0);
  const auto &slope = contact.surfaces[2].facets.at(0);
  check(base.element == 0 && base.face == 3 &&
            base.nodes == std::vector<std::size_t>{0, 2, 1, 5, 7, 4} &&
            slope.element == 1 && slope.face == 0 &&
            slope.nodes == std::vector<std::size_t>{11, 12, 13, 17, 19, 18},
        "incorrect outward Tri6 face expansion");

  auto linear = input;
  linear["schema_version"] = 1;
  linear["nodes"] = json::array();
  for (std::size_t e = 0; e < job.elements.size(); ++e) {
    linear["elements"][e] = json::array();
    for (int a = 0; a < 4; ++a) {
      linear["elements"][e].push_back(linear["nodes"].size());
      linear["nodes"].push_back(input["nodes"][job.elements[e].nodes[a].get<std::size_t>()]);
    }
  }
  const auto linear_job = job_reader::read(std::move(linear));
  check(linear_job.surface_contact &&
            linear_job.surface_contact->surfaces[0].facets[0].nodes ==
                std::vector<std::size_t>{0, 2, 1},
        "incorrect outward Tet4 face expansion");

  reject(input, "duplicate surface ID", [](auto &j) {
    j["contact"]["surfaces"][1]["id"] = "lower-top";
  });
  reject(input, "duplicate face", [](auto &j) {
    j["contact"]["surfaces"][0]["faces"].push_back({{"element", 0}, {"face", 3}});
  });
  reject(input, ".element: expected a zero-based index", [](auto &j) {
    j["contact"]["surfaces"][0]["faces"][0]["element"] = 3;
  });
  reject(input, ".face: expected a zero-based index", [](auto &j) {
    j["contact"]["surfaces"][0]["faces"][0]["face"] = 4;
  });
  reject(input, "exactly one owner", [&](auto &j) {
    j["elements"].push_back(input["elements"][0]);
  });
  reject(input, "unknown surface ID", [](auto &j) {
    j["contact"]["pairs"][0]["master"] = "absent";
  });
  reject(input, "duplicate pair ID", [](auto &j) {
    j["contact"]["pairs"][1]["id"] = "lower-interface";
  });
  reject(input, "different surfaces", [](auto &j) {
    j["contact"]["pairs"][0]["master"] = "middle-base";
  });
  reject(input, ".penalty_N_per_mm3: expected a finite positive number", [](auto &j) {
    j["contact"]["pairs"][0]["penalty_N_per_mm3"] = 0;
  });
  reject(input, ".search_distance_mm: expected a finite nonnegative number", [](auto &j) {
    j["contact"]["pairs"][0]["search_distance_mm"] = -0.1;
  });
  std::cout << "PASS legacy rigid-plane read, two named pairs, outward Tri3/Tri6 expansion, "
               "and 10 invalid contract cases\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
