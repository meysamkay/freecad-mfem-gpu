// SPDX-License-Identifier: MIT
#include "contact_linear_projection.hpp"

#include <iostream>

namespace {
using contact_search::FacetPair;
using contact_search::LinearProjection;
using contact_search::Position;
using contact_search::TriangleFeature;
using Triangle = std::array<Position, 3>;

void check(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

Position rotate(const Position &p) { return {0.6 * p[0] - 0.8 * p[2], p[1], 0.8 * p[0] + 0.6 * p[2]}; }

Position rigid_transform(const Position &p) {
  auto q = rotate(p);
  q[0] += 5.25;
  q[1] -= 3.0;
  q[2] += 2.5;
  return q;
}

struct Errors {
  double point = 0.0, normal = 0.0, barycentric = 0.0, gap = 0.0, distance = 0.0;

  void compare(const LinearProjection &actual, const LinearProjection &expected) {
    check(actual.feature == expected.feature, "incorrect closest-point feature");
    double sum = 0;
    for (int i = 0; i < 3; ++i) {
      check(actual.barycentric[i] >= 0 && actual.barycentric[i] <= 1, "barycentric value outside face");
      sum += actual.barycentric[i];
      point = std::max(point, std::abs(actual.point[i] - expected.point[i]));
      normal = std::max(normal, std::abs(actual.normal[i] - expected.normal[i]));
      barycentric = std::max(barycentric, std::abs(actual.barycentric[i] - expected.barycentric[i]));
    }
    check(std::abs(sum - 1) <= 1e-14, "barycentric coordinates must sum to one");
    gap = std::max(gap, std::abs(actual.gap_mm - expected.gap_mm));
    distance = std::max(distance, std::abs(actual.distance_mm - expected.distance_mm));
  }
};

Errors check_projection() {
  using contact_search::closest_point_linear;
  const Triangle triangle{{{0, 0, 0}, {2, 0, 0}, {0, 2, 0}}};
  const Position normal{0, 0, 1};
  struct Case {
    Position query;
    LinearProjection expected;
  };
  const Case cases[] = {
      {{0.5, 0.75, 0.125}, {{0.5, 0.75, 0}, {0.375, 0.25, 0.375}, normal, 0.125, 0.125,
                              TriangleFeature::face}},
      {{1.25, 1.25, -0.5}, {{1, 1, 0}, {0, 0.5, 0.5}, normal, -0.5, std::sqrt(0.375),
                              TriangleFeature::edge}},
      {{1, -0.5, 0.25}, {{1, 0, 0}, {0.5, 0.5, 0}, normal, 0.25, std::sqrt(0.3125),
                           TriangleFeature::edge}},
      {{-1, -0.5, -0.25}, {{0, 0, 0}, {1, 0, 0}, normal, -0.25, std::sqrt(1.3125),
                            TriangleFeature::vertex}},
      {{2, 0, 0.5}, {{2, 0, 0}, {0, 1, 0}, normal, 0.5, 0.5, TriangleFeature::vertex}},
  };
  const Triangle transformed{rigid_transform(triangle[0]), rigid_transform(triangle[1]),
                             rigid_transform(triangle[2])};
  const Triangle reversed{triangle[0], triangle[2], triangle[1]};
  Errors errors;
  for (const auto &entry : cases) {
    errors.compare(closest_point_linear(triangle, entry.query), entry.expected);
    auto expected = entry.expected;
    expected.point = rigid_transform(expected.point);
    expected.normal = rotate(expected.normal);
    errors.compare(closest_point_linear(transformed, rigid_transform(entry.query)), expected);

    expected = entry.expected;
    expected.normal[2] *= -1;
    expected.gap_mm *= -1;
    std::swap(expected.barycentric[1], expected.barycentric[2]);
    errors.compare(closest_point_linear(reversed, entry.query), expected);
  }

  bool rejected = false;
  try {
    closest_point_linear(Triangle{{{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}}, {0, 0, 1});
  } catch (const std::runtime_error &error) {
    rejected = std::string(error.what()).find("degenerate") != std::string::npos;
  }
  check(rejected, "degenerate linear facet must fail clearly");
  return errors;
}

void check_filter() {
  job_reader::SurfaceContact contact{{{"slave", {{0, 0, {0, 1, 2}}}}, {"master", {}}},
                                     {{"interface", 0, 1, 1.0, 0.25}}};
  const Triangle triangle{{{0, 0, 0}, {1, 0, -1}, {0, 1, 0}}}; // Unit normal (1,0,1)/sqrt(2).
  std::vector<Position> positions(triangle.begin(), triangle.end());
  const auto face = [&](double shift, bool opposed) {
    const auto first = positions.size();
    for (auto p : triangle) {
      p[0] += shift;
      p[2] += shift;
      positions.push_back(p);
    }
    auto nodes = std::vector<std::size_t>{first, first + 1, first + 2};
    if (opposed)
      std::swap(nodes[1], nodes[2]);
    auto &facets = contact.surfaces[1].facets;
    facets.push_back({facets.size() + 1, 0, std::move(nodes)});
  };
  face(0.125, true);  // Opposed and close.
  face(0.125, false); // Same-facing AABB candidate.
  face(-0.125, true); // Negative gap.
  face(0.25, true);   // Overlapping AABBs but a positive plane gap of sqrt(2)/4.
  const std::vector<FacetPair> broad_expected{{0, 0}, {0, 1}, {0, 2}, {0, 3}};
  const std::vector<FacetPair> filtered_expected{{0, 0}, {0, 2}};
  const auto broad = contact_search::broad_phase(contact, positions).at(0);
  check(broad == broad_expected, "filter fixture should have four broad-phase candidates");
  check(contact_search::filter_linear_facets(contact, 0, broad, positions) == filtered_expected,
        "facet filter failed to remove same-facing and separated pairs");
  for (auto &p : positions)
    p = rigid_transform(p);
  const auto moved_broad = contact_search::broad_phase(contact, positions).at(0);
  check(contact_search::filter_linear_facets(contact, 0, moved_broad, positions) == filtered_expected,
        "rigid motion changed the filtered candidate set");
  std::cout << "  filter retained 2 of 4 broad-phase pairs, including the negative-gap pair\n";
}
} // namespace

int main() try {
  const auto errors = check_projection();
  check_filter();
  constexpr double tolerance = 1e-12;
  check(std::max({errors.point, errors.normal, errors.barycentric, errors.gap, errors.distance}) <=
            tolerance,
        "linear projection error exceeded tolerance");
  std::cout << "PASS linear facet filtering and projection\n"
            << "  max component error in point [mm], normal and barycentric: " << errors.point
            << ", " << errors.normal << ", " << errors.barycentric << '\n'
            << "  max signed gap and distance errors [mm]: " << errors.gap << ", "
            << errors.distance << '\n';
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
