// SPDX-License-Identifier: MIT
#include "contact_curved_penalty.hpp"

#include <fstream>
#include <iostream>

namespace {
using contact_search::FacetPair;
using contact_search::Position;
using Positions = std::vector<Position>;
using job_reader::json;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

struct Fold {
  Positions positions;
  job_reader::SurfaceContact contact{{{"folded wings", {}}}, {{"self", 0, 0, 2000, 0.15, true}}};
};

Fold folded_strip(bool curved, double gap) {
  Fold fold;
  // The strip returns from x=4. Only its two overlapping end panels are in
  // the contact set. The bridge still connects the panels through mesh nodes.
  for (const auto &[x, z] : {std::array<double, 2>{0, 0}, {1, 0}, {3, 1},
                            {4, 1}, {1, gap}, {0, gap}})
    for (double y : {0.0, 1.0})
      fold.positions.push_back({x, y, z});
  std::map<FacetPair, std::size_t> midsides;
  for (std::size_t i = 0; i < 5; ++i) {
    const auto a = 2 * i, b = a + 2;
    std::size_t triangle_row = 0;
    for (auto nodes : {std::vector<std::size_t>{a, b, b + 1}, {a, b + 1, a + 1}}) {
      if (curved) {
        for (std::size_t edge = 0; edge < 3; ++edge) {
          const auto n = nodes[edge], m = nodes[(edge + 1) % 3];
          const auto [mid, inserted] = midsides.try_emplace(std::minmax(n, m), fold.positions.size());
          if (inserted) {
            Position p{};
            for (int d = 0; d < 3; ++d)
              p[d] = (fold.positions[n][d] + fold.positions[m][d]) / 2;
            fold.positions.push_back(p);
          }
          nodes.push_back(mid->second);
        }
      }
      if (i == 0 || i == 4)
        fold.contact.surfaces[0].facets.push_back({2 * i + triangle_row, 0, std::move(nodes)});
      ++triangle_row;
    }
  }
  if (curved)
    for (auto &p : fold.positions)
      p[2] += 0.04 * p[1] * p[1];
  return fold;
}

void check_zero(const Positions &residual) {
  for (const auto &r : residual)
    require(r == Position{}, "open or same-facing fold has contact force");
}

void check_fold(bool curved) {
  using namespace contact_search;
  const auto residual = curved ? assemble_curved_penalty_residual : assemble_linear_penalty_residual;
  const auto open = folded_strip(curved, 0.05);
  const auto closed = folded_strip(curved, -0.05);
  const std::vector<FacetPair> expected{{0, 2}, {0, 3}, {1, 2}, {1, 3}};
  for (const auto *fold : {&open, &closed})
    require(broad_phase(fold->contact, fold->positions).at(0) == expected,
            "expected only unique nonadjacent cross-wing candidates");
  check_zero(residual(open.contact, open.positions));
  const auto forces = residual(closed.contact, closed.positions);
  const auto &facets = closed.contact.surfaces[0].facets;
  std::set<std::size_t> lower, upper;
  for (std::size_t row = 0; row < facets.size(); ++row) {
    auto &wing = row < 2 ? lower : upper;
    wing.insert(facets[row].nodes.begin(), facets[row].nodes.end());
  }
  double bottom = 0, top = 0;
  Position net{};
  for (std::size_t i = 0; i < forces.size(); ++i) {
    for (int d = 0; d < 3; ++d)
      net[d] += forces[i][d];
    if (lower.count(i))
      bottom -= forces[i][2];
    else if (upper.count(i))
      top -= forces[i][2];
    else
      require(forces[i] == Position{}, "node outside the contact panels was loaded");
  }
  require(std::hypot(net[0], net[1], net[2]) <= 1e-10 && top > 95 && top < 105,
          "closed fold needs balanced forces that push its two wings apart");
  if (!curved)
    require(std::abs(top - 100) <= 1e-10, "flat patch did not integrate 100 N");
  auto aligned = closed.contact;
  for (std::size_t row = 2; row < facets.size(); ++row) {
    auto &nodes = aligned.surfaces[0].facets[row].nodes;
    std::swap(nodes[1], nodes[2]);
    if (curved)
      std::swap(nodes[3], nodes[5]);
  }
  require(broad_phase(aligned, closed.positions).at(0) == expected,
          "orientation control unexpectedly changed broad-phase candidates");
  check_zero(residual(aligned, closed.positions));
  check_zero(residual(open.contact, open.positions));
  std::cout << (curved ? "Tri6" : "Tri3") << " fold: " << expected.size()
            << " nonadjacent candidates, lower/upper physical force " << bottom << ' ' << top
            << " N, opening and same-facing force zero\n";
}

void shared_midside() {
  auto fold = folded_strip(true, -0.05);
  auto first = fold.contact.surfaces[0].facets[0];
  auto second = first;
  ++second.element;
  for (std::size_t a = 0; a < second.nodes.size(); ++a)
    if (a != 3) {
      const auto p = fold.positions[second.nodes[a]];
      second.nodes[a] = fold.positions.size();
      fold.positions.push_back(p);
    }
  fold.contact.surfaces[0].facets = {first, second};
  require(contact_search::broad_phase(fold.contact, fold.positions).at(0).empty(),
          "facets sharing only a midside node must be excluded");
}

void reader(json input) {
  auto &pair = input["contact"]["pairs"][0];
  pair["master"] = pair["slave"];
  pair["self_contact"] = true;
  const auto accepted = job_reader::read(input);
  require(accepted.surface_contact->pairs[0].self_contact, "self-contact flag was not retained");
  pair["self_contact"] = false;
  try {
    job_reader::read(std::move(input));
  } catch (const std::runtime_error &error) {
    require(std::string(error.what()).find("unless self_contact is true") != std::string::npos,
            "same-surface rejection lacked the opt-in diagnostic");
    return;
  }
  throw std::runtime_error("same-surface pairing enabled without opt-in");
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2)
    throw std::runtime_error("usage: check_contact_self multi_pair_contact_v2.json");
  std::ifstream file(argv[1]);
  reader(json::parse(file));
  check_fold(false);
  check_fold(true);
  shared_midside();
  std::cout << "PASS folded self-contact adjacency and outward orientation\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
