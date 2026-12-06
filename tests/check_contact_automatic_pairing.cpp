// SPDX-License-Identifier: MIT
#include "contact_broad_phase.hpp"

#include <fstream>
#include <iostream>

namespace {
using job_reader::json;
using Names = std::pair<std::string, std::string>;
using Interfaces = std::set<Names>;
using Positions = std::vector<contact_search::Position>;

void check(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

Names names(const job_reader::SurfaceContact &contact, std::size_t i) {
  const auto &pair = contact.pairs.at(i);
  return {contact.surfaces[pair.slave].id, contact.surfaces[pair.master].id};
}

Interfaces near(const job_reader::SurfaceContact &contact, const Positions &positions) {
  const auto candidates = contact_search::broad_phase(contact, positions);
  Interfaces result;
  for (std::size_t i = 0; i < candidates.size(); ++i)
    if (!candidates[i].empty())
      result.insert(names(contact, i));
  return result;
}

template <class Edit> void rejects(json input, Edit edit, const char *reason) {
  edit(input["contact"]);
  try {
    job_reader::read(std::move(input));
  } catch (const std::runtime_error &error) {
    if (std::string(error.what()).find(reason) == std::string::npos)
      throw;
    return;
  }
  throw std::runtime_error(std::string("missing validation: ") + reason);
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2)
    throw std::runtime_error("usage: check_contact_automatic_pairing multi_pair_contact_v2.json");
  std::ifstream file(argv[1]);
  auto input = json::parse(file);
  const auto explicit_upper = input["contact"]["pairs"].at(1);
  input["contact"].erase("pairs");
  input["contact"]["automatic_pairing"] = {{"penalty_N_per_mm3", 1750}, {"search_distance_mm", 0.3}};
  input["contact"]["pair_exclusions"] =
      json::array({{"upper-base", "lower-top"}, {"middle-slope", "lower-top"}, {"upper-base", "middle-base"}});
  const auto job = job_reader::read(input);
  const auto &contact = *job.surface_contact;
  const Positions position = job.input.at("nodes").get<Positions>();
  const Names lower{"lower-top", "middle-base"}, upper{"middle-slope", "upper-base"};
  check(near(contact, position) == Interfaces{lower, upper} && contact.pairs.size() == 2,
        "automatic pairing did not find exactly the intended interfaces");
  for (const auto &pair : contact.pairs)
    check(pair.penalty_N_per_mm3 == 1750 && pair.search_distance_mm == 0.3, "wrong automatic controls");
  std::cout << "three-body fixture: lower-top/middle-base and middle-slope/upper-base\n";

  auto moved = position;
  const auto upper_element = contact.surfaces.at(3).facets.at(0).element;
  for (const auto &node : job.elements.at(upper_element).nodes)
    moved[node.get<std::size_t>()][2] += 3;
  check(near(contact, moved) == Interfaces{lower}, "current coordinates did not remove distant interface");
  check(near(contact, position) == Interfaces{lower, upper}, "return motion did not restore the interface");

  auto unrestricted = input;
  unrestricted["contact"].erase("pair_exclusions");
  const auto all = *job_reader::read(std::move(unrestricted)).surface_contact;
  check(all.pairs.size() == 5, "expected five cross-body surface pairs with exclusions disabled");
  const auto nearby = near(all, position);
  check(nearby.count({"lower-top", "upper-base"}) == 1 &&
            nearby.count({"middle-base", "middle-slope"}) == 0,
        "exclusion or same-body suppression did not affect nearby interfaces");

  auto mixed = input;
  mixed["contact"]["pairs"] = json::array({explicit_upper});
  const auto mixed_job = *job_reader::read(mixed).surface_contact;
  check(mixed_job.pairs.size() == 2 && names(mixed_job, 0) == Names{"upper-base", "middle-slope"} &&
            mixed_job.pairs[0].id == "upper-interface" && mixed_job.pairs[0].penalty_N_per_mm3 == 5000 &&
            names(mixed_job, 1) == lower,
        "explicit roles and controls must override automatic pairing without duplicating it");

  auto reordered = input;
  auto &surfaces = reordered["contact"]["surfaces"];
  std::reverse(surfaces.begin(), surfaces.end());
  const auto reordered_contact = *job_reader::read(std::move(reordered)).surface_contact;
  for (std::size_t i = 0; i < contact.pairs.size(); ++i)
    check(names(contact, i) == names(reordered_contact, i) &&
              contact.pairs[i].id == reordered_contact.pairs[i].id,
          "automatic pair IDs and roles changed when surfaces were reordered");

  rejects(input, [](auto &c) { c["automatic_pairing"] = true; }, "expected an object");
  rejects(input, [](auto &c) { c["automatic_pairing"]["search_distance_mm"] = -1; }, "finite nonnegative");
  rejects(input, [](auto &c) { c["pair_exclusions"][0][0] = "missing"; }, "unknown surface ID");
  rejects(mixed, [](auto &c) { c["pair_exclusions"].push_back({"middle-slope", "upper-base"}); },
          "explicit pair conflicts");
  rejects(input, [](auto &c) { c["surfaces"][0]["faces"].push_back({{"element", 2}, {"face", 0}}); },
          "spans multiple bodies");
  std::cout << "PASS automatic pairing, unordered exclusions, motion, explicit override and validation\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
