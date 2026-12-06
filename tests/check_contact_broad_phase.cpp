// SPDX-License-Identifier: MIT
#include "contact_broad_phase.hpp"

#include <fstream>
#include <iostream>

namespace {
using contact_search::FacetPair;
using contact_search::Position;
using job_reader::SurfaceContact;
using job_reader::json;
using CandidateSets = std::vector<std::vector<FacetPair>>;

void check(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

std::pair<long double, long double> interval(const job_reader::ContactFacet &facet,
                                             const std::vector<Position> &positions, int d) {
  std::vector<long double> controls;
  for (const auto node : facet.nodes)
    controls.push_back(positions.at(node)[d]);
  if (controls.size() == 6)
    for (int edge = 0; edge < 3; ++edge)
      controls[edge + 3] = 2 * controls[edge + 3] -
                           (controls[edge] + controls[(edge + 1) % 3]) / 2;
  const auto extremes = std::minmax_element(controls.begin(), controls.end());
  return {*extremes.first, *extremes.second};
}

CandidateSets brute_force(const SurfaceContact &contact, const std::vector<Position> &positions) {
  CandidateSets result;
  for (const auto &pair : contact.pairs) {
    const auto &slave = contact.surfaces[pair.slave].facets;
    const auto &master = contact.surfaces[pair.master].facets;
    auto &candidates = result.emplace_back();
    for (std::size_t s = 0; s < slave.size(); ++s)
      for (std::size_t m = 0; m < master.size(); ++m) {
        long double gap = 0.0;
        for (int d = 0; d < 3; ++d) {
          const auto [slo, shi] = interval(slave[s], positions, d);
          const auto [mlo, mhi] = interval(master[m], positions, d);
          gap = std::max(gap, std::max(slo, mlo) - std::min(shi, mhi));
        }
        if (gap <= pair.search_distance_mm)
          candidates.emplace_back(s, m);
      }
  }
  return result;
}

CandidateSets compare(const char *label, const SurfaceContact &contact,
                      const std::vector<Position> &positions) {
  auto actual = contact_search::broad_phase(contact, positions);
  check(actual == brute_force(contact, positions), label);
  std::cout << "  " << label << " candidates per interface";
  for (const auto &set : actual)
    std::cout << ' ' << set.size();
  std::cout << '\n';
  return actual;
}

job_reader::Job tiled(const json &fixture, int copies) {
  auto input = fixture;
  const auto &nodes = fixture.at("nodes");
  const auto &elements = fixture.at("elements");
  input["nodes"] = json::array();
  input["elements"] = json::array();
  auto &surfaces = input["contact"]["surfaces"];
  for (auto &surface : surfaces)
    surface["faces"] = json::array();
  for (int copy = 0; copy < copies; ++copy) {
    for (auto point : nodes.get<std::vector<Position>>()) {
      point[1] += 2.5 * copy;
      input["nodes"].push_back(point);
    }
    for (auto element : elements) {
      for (auto &node : element.at("nodes"))
        node = node.get<std::size_t>() + copy * nodes.size();
      input["elements"].push_back(std::move(element));
    }
    for (std::size_t s = 0; s < surfaces.size(); ++s)
      for (auto face : fixture["contact"]["surfaces"][s]["faces"]) {
        face["element"] = face["element"].get<std::size_t>() + copy * elements.size();
        surfaces[s]["faces"].push_back(std::move(face));
      }
  }
  return job_reader::read(std::move(input));
}

Position rotate(const Position &x) {
  const double a = 0.8 * x[0] - 0.6 * x[1], b = 0.6 * x[0] + 0.8 * x[1];
  return {a, 0.6 * b - 0.8 * x[2], 0.8 * b + 0.6 * x[2]};
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2)
    throw std::runtime_error("usage: check_contact_broad_phase multi_pair_contact_v2.json");
  std::ifstream file(argv[1]);
  const auto fixture = json::parse(file);
  constexpr int copies = 8;
  const auto job = tiled(fixture, copies);
  const auto &contact = *job.surface_contact;
  const auto base = job.input.at("nodes").get<std::vector<Position>>();
  const auto reference = compare("reference", contact, base);
  check(reference[0].size() == copies && reference[1].size() == copies,
        "reference tiles must each contribute one candidate per interface");

  auto translated = base;
  for (auto &point : translated) {
    point[0] += 7.25;
    point[1] -= 12.5;
    point[2] += 2.0;
  }
  check(compare("translated assembly", contact, translated) == reference,
        "common translation changed the candidate set");

  auto rotated = translated;
  for (auto &point : rotated)
    point = rotate(point);
  compare("rotated assembly", contact, rotated);

  auto moved = base;
  for (std::size_t n = 0; n < 10; ++n)
    moved[n][1] += 2.5; // Lower body of tile zero moves to tile one.
  const Position pivot = base[20];
  for (std::size_t n = 20; n < 30; ++n) {
    Position relative;
    for (int d = 0; d < 3; ++d)
      relative[d] = base[n][d] - pivot[d];
    moved[n] = rotate(relative);
    for (int d = 0; d < 3; ++d)
      moved[n][d] += pivot[d];
  }
  const auto updated = compare("relative body motion", contact, moved);
  check(updated != reference &&
            std::binary_search(updated[0].begin(), updated[0].end(), FacetPair{1, 0}) &&
            !std::binary_search(updated[0].begin(), updated[0].end(), FacetPair{0, 0}),
        "updated coordinates must remove and introduce the expected interface candidates");

  SurfaceContact probe{{{"slave", {{0, 0, {0, 1, 2}}}}, {"master", {{1, 0, {3, 4, 5}}}}},
                       {{"probe", 0, 1, 1.0, 0.25}}};
  std::vector<Position> points{{0, 0, 0}, {1, 0, 0}, {0, 1, 0},
                               {1.25, 0, 0}, {2.25, 0, 0}, {1.25, 1, 0}};
  check(compare("padding boundary", probe, points)[0] == std::vector<FacetPair>{{0, 0}},
        "touching padded bounds must be included");
  for (int i = 3; i < 6; ++i)
    points[i][0] += 0.125;
  check(compare("beyond padding", probe, points)[0].empty(), "padding must be applied only once");

  // The slave edge evaluates to z=1.125 at x=0.75, beyond its nodal z maximum of 1.
  probe.pairs[0].search_distance_mm = 0.0;
  probe.surfaces[0].facets[0].nodes = {0, 1, 2, 6, 7, 8};
  points = {{0, 0, 0}, {1, 0, 1}, {0, 1, 0},
            {0.75, 0, 1.125}, {0.875, 0, 1.125}, {0.75, 0.125, 1.125},
            {0.5, 0, 1}, {0.5, 0.5, 0.5}, {0, 0.5, 0}};
  check(compare("curved edge protrusion", probe, points)[0] == std::vector<FacetPair>{{0, 0}},
        "curved facet bounds must retain a candidate beyond the nodal box");
  std::cout << "PASS CPU broad-phase candidates matched brute force\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
