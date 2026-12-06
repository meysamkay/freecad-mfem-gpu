// SPDX-License-Identifier: MIT
#include "material_table.hpp"

#include <iomanip>
#include <iostream>
#include <limits>

namespace {
using material_table::Table;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

template <typename Invalid>
void rejects(Invalid invalid) {
  try {
    invalid();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("invalid material table input was accepted");
}

void check_jumps() {
  const Table table({250, 300, 300, 400}, {0, 2, 2, 6},
                    {10, 14, 24, 32,
                     20, 24, 34, 42,
                     50, 54, 64, 72,
                     70, 74, 84, 92});
  const auto below_T = std::nextafter(300., 0.), above_T = std::nextafter(300., 400.);
  const auto below_rate = std::nextafter(2., 0.), above_rate = std::nextafter(2., 6.);
  struct Query { double temperature, rate, value; };
  const Query near_jump[] = {
      {below_T, 1, 22}, {above_T, 1, 52}, {275, below_rate, 19}, {275, above_rate, 29},
      {below_T, below_rate, 24}, {below_T, 2, 34}, {300, below_rate, 54}, {above_T, above_rate, 64},
  };
  double jump_error = 0;
  for (const auto &query : near_jump)
    jump_error = std::max(jump_error, std::abs(table.evaluate(query.temperature, query.rate) - query.value));
  require(jump_error <= 2e-13, "interpolation bridged a repeated knot or selected the wrong limit");
  require(table.evaluate(300, 1) == 52 && table.evaluate(275, 2) == 29 && table.evaluate(300, 2) == 64,
          "exact repeated knot did not use the right limit");
  require(table.evaluate(275, 1) == 17 && table.evaluate(325, 4) == 73,
          "linear interpolation on either side of jumps is incorrect");
  require(table.evaluate(230, 0) == 10 && table.evaluate(450, 7) == 92 &&
          table.evaluate(250, 6) == 32 && table.evaluate(400, 0) == 70,
          "limits or out-of-range clamping are incorrect");
  std::cout << "Maximum one-sided representable-neighbor error " << jump_error << " property units\n";
}

void check_bounds_and_interpolation() {
  const Table coupled({300, 400, 500}, {1, 2, 3},
                      {4, 6, 8,
                       8, 13, 18,
                       12, 20, 28});
  require(coupled.evaluate(350, 2.5) == 11.25, "temperature/rate bilinear interpolation is incorrect");
  require(coupled.evaluate(400, 2) == 13, "ordinary knot value was not preserved");
  require(coupled.evaluate(350, 0) == 6 && coupled.evaluate(400, 100) == 18 &&
          coupled.evaluate(100, 2.5) == 7 && coupled.evaluate(800, 2.5) == 24,
          "bounds were not clamped independently");
  const Table endpoint_jump({250, 250, 400, 400}, {0}, {1, 4, 7, 9});
  require(endpoint_jump.evaluate(200, 100) == 4 && endpoint_jump.evaluate(250, 0) == 4 &&
          endpoint_jump.evaluate(std::nextafter(400., 250.), 0) < 8 &&
          endpoint_jump.evaluate(400, 0) == 9 && endpoint_jump.evaluate(450, 0) == 9,
          "endpoint jump did not follow the clamped right-limit convention");
  const Table constant({295}, {0}, {-2});
  require(constant.evaluate(100, 42) == -2, "singleton grid is not constant");
}

void check_invalid() {
  const auto nan = std::numeric_limits<double>::quiet_NaN();
  const auto inf = std::numeric_limits<double>::infinity();
  rejects([] { Table({}, {0}, {}); });
  rejects([] { Table({300}, {}, {}); });
  rejects([] { Table({300, 280}, {0}, {1, 2}); });
  rejects([] { Table({300}, {0, 1, 1, 1}, {1, 2, 3, 4}); });
  rejects([] { Table({300}, {-1}, {3}); });
  rejects([] { Table({300, 400}, {1, 2}, {1, 2, 3, 4, 5}); });
  rejects([&] { Table({300}, {0}, {nan}); });
  rejects([&] { Table({inf}, {0}, {4}); });
  const Table table({300}, {1}, {4});
  rejects([&] { table.evaluate(-1, 1); });
  rejects([&] { table.evaluate(300, -1); });
  rejects([&] { table.evaluate(nan, 1); });
  rejects([&] { table.evaluate(300, inf); });
}
} // namespace

int main() try {
  std::cout << std::setprecision(12);
  check_jumps();
  check_bounds_and_interpolation();
  check_invalid();
  std::cout << "PASS material table bilinear interpolation, bounds, knots and discontinuities\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
