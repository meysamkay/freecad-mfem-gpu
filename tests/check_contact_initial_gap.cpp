// SPDX-License-Identifier: MIT
#include "contact_curved_penalty.hpp"

#include <fstream>
#include <iostream>

namespace {
using contact_search::Position;
using Positions = std::vector<Position>;
using job_reader::SurfaceContact;
using job_reader::json;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

struct Fit {
  SurfaceContact contact;
  Positions positions;

  Fit() {
    constexpr double shaft = 0.96875;
    for (int axis = 0; axis < 2; ++axis)
      for (const int sign : {-1, 1}) {
        add_wall(axis, sign, shaft, shaft, false);
        add_wall(axis, sign, 1, 1, true);
        const auto n = contact.surfaces.size();
        contact.pairs.push_back({"fit-" + std::to_string(n), n - 2, n - 1,
                                 2048, 0.00390625, false, -0.046875});
      }
  }

  void add_wall(int axis, int sign, double radius, double width, bool socket) {
    const auto a = positions.size();
    const int orientation = axis == 0 ? sign : -sign;
    for (const auto [side, z] : {std::array<double, 2>{-1, 0}, {1, 0}, {1, 1}, {-1, 1}}) {
      Position p{};
      p[axis] = sign * radius;
      p[1 - axis] = side * orientation * width;
      p[2] = z;
      positions.push_back(p);
    }
    job_reader::ContactSurface wall{"wall-" + std::to_string(a),
                                   {{a, 0, {a, a + 1, a + 2}}, {a + 1, 0, {a, a + 2, a + 3}}}};
    if (socket)
      for (auto &facet : wall.facets)
        std::swap(facet.nodes[1], facet.nodes[2]);
    contact.surfaces.push_back(std::move(wall));
  }
};

void press_fit() {
  using namespace contact_search;
  const Fit fit;
  const auto residual = assemble_linear_penalty_residual(fit.contact, fit.positions);
  const auto state = refresh_linear_contact(fit.contact, fit.positions);
  require(state.active.size() == 24, "expected all 24 press-fit quadrature samples active");
  for (const auto &sample : state.active) {
    require(std::abs(sample.gap - 0.03125) <= 1e-14, "incorrect measured wall clearance");
    require(std::abs(sample.effective_gap() + 0.015625) <= 1e-14, "incorrect effective penetration");
  }
  for (int wall = 0; wall < 4; ++wall) {
    const int axis = wall / 2, sign = wall % 2 == 0 ? -1 : 1;
    Position shaft_force{}, socket_force{};
    for (int a = 0; a < 4; ++a)
      for (int d = 0; d < 3; ++d) {
        shaft_force[d] -= residual[8 * wall + a][d];
        socket_force[d] -= residual[8 * wall + 4 + a][d];
      }
    for (int d = 0; d < 3; ++d) {
      const double expected = d == axis ? -sign * 62 : 0;
      require(std::abs(shaft_force[d] - expected) <= 1e-10 &&
                  std::abs(socket_force[d] + expected) <= 1e-10,
              "incorrect press-fit pressure resultant or reaction");
    }
  }
  std::cout << "square press fit: geometric/effective gap 0.03125 -0.015625 mm, "
               "24 active samples, pressure 32 MPa, balanced 62 N per wall\n";

  auto unadjusted = fit.contact;
  for (auto &pair : unadjusted.pairs)
    pair.initial_gap_offset_mm = 0;
  require(refresh_linear_contact(unadjusted, fit.positions).active.empty(),
          "nominal clearance produced preload without an offset");
  auto interference = fit.positions;
  for (int wall = 0; wall < 4; ++wall) {
    const int axis = wall / 2, sign = wall % 2 == 0 ? -1 : 1;
    for (int a = 0; a < 4; ++a)
      interference[8 * wall + a][axis] += sign * 0.046875;
    unadjusted.pairs[wall].search_distance_mm = 0.0625;
  }
  const auto measured = assemble_linear_penalty_residual(unadjusted, interference);
  for (std::size_t i = 0; i < measured.size(); ++i)
    for (int d = 0; d < 3; ++d)
      require(std::abs(measured[i][d] - residual[i][d]) <= 1e-10,
              "geometric interference did not reproduce virtual interference");
  for (auto &pair : unadjusted.pairs)
    pair.initial_gap_offset_mm = 0.015625;
  require(refresh_linear_contact(unadjusted, interference).active.empty(),
          "exactly neutral effective gap must be inactive");
  for (auto &pair : unadjusted.pairs)
    pair.initial_gap_offset_mm = 0.03125;
  for (const auto &r : assemble_linear_penalty_residual(unadjusted, interference))
    require(r == Position{}, "added clearance did not unload the interference");
  std::cout << "measured interference matches virtual interference, neutral and positive gap unload\n";
}

void curved_tangent() {
  using namespace contact_search;
  const SurfaceContact contact{
      {{"master", {{0, 0, {0, 1, 2, 3, 4, 5}}}}, {"slave", {{1, 0, {6, 7, 8, 9, 10, 11}}}}},
      {{"pair", 1, 0, 2000, 0.01, false, -0.075}}};
  Positions x{{0, 0, 0}, {2, 0, 0}, {0, 2, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
              {0.35, 0.3, 0}, {0.35, 0.8, 0}, {0.8, 0.3, 0},
              {0.35, 0.55, 0}, {0.575, 0.55, 0}, {0.575, 0.3, 0}};
  Positions direction(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) {
    auto &[u, v, z] = x[i];
    z = 0.12 * u * u + 0.09 * v * v + 0.04 * u * v + (i < 6 ? 0 : 0.035);
    const double row = i + 1;
    direction[i] = {0.2 * std::sin(row), 0.3 * std::cos(row), 0.4 * std::sin(2 * row)};
  }
  const auto state = refresh_curved_contact(contact, x);
  require(state.active.size() == static_cast<std::size_t>(tri6::surface_rule().GetNPoints()),
          "curved offset did not activate the full patch");
  for (const auto &sample : state.active)
    require(sample.gap > 0 && sample.effective_gap() < 0 && sample.interior_projection,
            "curved fixture did not exercise virtual interference");
  const auto tangent = apply_normal_contact_tangent(state, direction);
  auto plus = x, minus = x;
  constexpr double h = 2e-5;
  for (std::size_t i = 0; i < x.size(); ++i)
    for (int d = 0; d < 3; ++d) {
      plus[i][d] += h * direction[i][d];
      minus[i][d] -= h * direction[i][d];
    }
  require(refresh_curved_contact(contact, plus).active.size() == state.active.size() &&
              refresh_curved_contact(contact, minus).active.size() == state.active.size(),
          "curved offset directional check crossed an active-set transition");
  const auto rp = assemble_curved_penalty_residual(contact, plus);
  const auto rm = assemble_curved_penalty_residual(contact, minus);
  double error = 0, reference = 0;
  for (std::size_t i = 0; i < x.size(); ++i)
    for (int d = 0; d < 3; ++d) {
      const auto fd = (rp[i][d] - rm[i][d]) / (2 * h);
      const auto diff = tangent[i][d] - fd;
      error += diff * diff;
      reference += fd * fd;
    }
  const auto relative = std::sqrt(error / reference);
  require(relative <= 1e-7, "offset-contact tangent disagrees with centered difference");
  std::cout << "curved offset tangent relative error " << relative << '\n';
}

void reader(json input) {
  auto &contact = input["contact"];
  contact["pairs"][0]["initial_gap_offset_mm"] = -0.046875;
  const auto job = job_reader::read(input);
  require(job.surface_contact->pairs[0].initial_gap_offset_mm == -0.046875 &&
              job.surface_contact->pairs[1].initial_gap_offset_mm == 0,
          "reader lost press-fit offset or its zero default");
  auto automatic = input;
  automatic["contact"].erase("pairs");
  automatic["contact"]["automatic_pairing"] = {{"penalty_N_per_mm3", 2048}, {"search_distance_mm", 0.1},
                                               {"initial_gap_offset_mm", 0.03125}};
  const auto generated = job_reader::read(std::move(automatic));
  require(!generated.surface_contact->pairs.empty(), "missing automatic contact pairs");
  for (const auto &pair : generated.surface_contact->pairs)
    require(pair.initial_gap_offset_mm == 0.03125, "automatic pair lost its offset");
  contact["pairs"][0]["initial_gap_offset_mm"] = "interference";
  try {
    job_reader::read(std::move(input));
  } catch (const std::runtime_error &error) {
    require(std::string(error.what()).find("initial_gap_offset_mm: expected a finite number") != std::string::npos,
            "invalid offset lacked the expected diagnostic");
    return;
  }
  throw std::runtime_error("reader accepted an invalid initial gap offset");
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2)
    throw std::runtime_error("usage: check_contact_initial_gap multi_pair_contact_v2.json");
  std::ifstream file(argv[1]);
  reader(json::parse(file));
  press_fit();
  curved_tangent();
  std::cout << "PASS initial clearance and press-fit interference\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
