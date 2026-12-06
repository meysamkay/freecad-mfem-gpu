// SPDX-License-Identifier: MIT
#include "fatigue_cycles.hpp"

#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <utility>

namespace {

using Tally = std::map<std::pair<double, double>, double>;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

Tally tally(const std::vector<fatigue::Cycle> &cycles) {
  Tally result;
  for (const auto &[range, mean, count] : cycles)
    result[{range, mean}] += count;
  return result;
}

void check_sequence() {
  // ASTM E1049 Figure 6 turning points; include the means of each pair.
  const std::vector<double> sequence{-2., 1., -3., 5., -1., 3., -4., 4., -2.};
  const Tally expected{{{3., -0.5}, 0.5}, {{4., -1.}, 0.5}, {{4., 1.}, 1.},  {{6., 1.}, 0.5},
                       {{8., 0.}, 0.5},   {{8., 1.}, 0.5},  {{9., 0.5}, 0.5}};
  const auto cycles = fatigue::rainflow(sequence);
  require(cycles.size() == 7 && tally(cycles) == expected, "ASTM rainflow reference mismatch");

  std::vector<double> plateau;
  for (std::size_t i = 0; i < sequence.size(); ++i) {
    if (i > 0)
      plateau.push_back((sequence[i - 1] + sequence[i]) / 2.);
    plateau.push_back(sequence[i]);
    plateau.push_back(sequence[i]);
  }
  require(tally(fatigue::rainflow(plateau)) == expected,
          "Plateaus or monotone points changed cycles");
  require(fatigue::rainflow({}).empty() && fatigue::rainflow({4.}).empty() &&
              fatigue::rainflow({4., 4., 4.}).empty(),
          "Constant history produced rainflow cycles");
  require(tally(fatigue::rainflow({0., 0.2, 0.5, 1., 1.})) == Tally{{{1., 0.5}, 0.5}},
          "Monotone history must contain one half cycle");
  require(tally(fatigue::rainflow({-1., 1., -1., 1., -1.})) == Tally{{{2., 0.}, 2.}},
          "Equal-range reversals were counted incorrectly");

  // The two range-eight half cycles have different means. Use a supplied
  // synthetic curve to check the amplitude/mean arguments independently.
  const auto life = [](double amplitude, double mean) { return 100. / (amplitude + mean + 5.); };
  const double damage = fatigue::miner_damage(cycles, life);
  const double reference = (0.5 * (6. + 6. + 9. + 9. + 10. + 10.) + 8.) / 100.;
  require(std::abs(damage - reference) < 1e-14, "Range, amplitude, mean or count in Miner sum");
  require(fatigue::miner_damage(
              cycles, [](double, double) { return std::numeric_limits<double>::infinity(); }) == 0.,
          "Explicit infinite life contributed damage");
  std::cout
      << "ASTM E1049: 7 events, 4 equivalent cycles, exact range/mean tally; synthetic damage "
      << damage << '\n';
}

struct FatigueTest {
  const char *name;
  double first_amplitude, second_amplitude;
  int first_cycles, second_cycles;
  double published_damage;
};

void check_life_dataset() {
  // Hectors et al. (2023), Metals 13, 621. A37JC rolling-direction
  // specimens, Eq. (4) and the 260/235 and 235/260 MPa rows of A4/A6.
  const FatigueTest tests[] = {{"high–low", 260., 235., 66266, 772804, 0.87},
                               {"low–high", 235., 260., 532573, 171816, 1.02}};
  const auto life = [](double amplitude, double mean) {
    require(mean == 0., "The reference S–N fit is for fully reversed rotating bending");
    return std::pow(649.95 / amplitude, 1. / 0.072684);
  };
  require(std::abs(life(235., 0.) - 1198209.909739602) < 1e-5 &&
              std::abs(life(260., 0.) - 298176.2599925444) < 1e-5,
          "Published S–N fit evaluated incorrectly");

  for (const auto &test : tests) {
    // The paper gives cycle counts for each block. Apply their
    // multiplicities to independently counted fully reversed cycles.
    auto first =
        fatigue::rainflow({-test.first_amplitude, test.first_amplitude, -test.first_amplitude});
    auto second =
        fatigue::rainflow({-test.second_amplitude, test.second_amplitude, -test.second_amplitude});
    for (auto &cycle : first)
      cycle.count *= test.first_cycles;
    for (auto &cycle : second)
      cycle.count *= test.second_cycles;
    auto combined = first;
    combined.insert(combined.end(), second.begin(), second.end());
    const double damage = fatigue::miner_damage(combined, life);
    const double reference = test.first_cycles / life(test.first_amplitude, 0.) +
                             test.second_cycles / life(test.second_amplitude, 0.);
    const double predicted_second =
        (1. - fatigue::miner_damage(first, life)) * life(test.second_amplitude, 0.);
    require(std::abs(damage - reference) < 1e-14 &&
                std::abs(damage - test.published_damage) < 0.005,
            "Miner damage disagrees with the reference blocks or rounded published table");
    require(test.first_amplitude > test.second_amplitude ? predicted_second > test.second_cycles
                                                         : predicted_second < test.second_cycles,
            "Predicted and experimental block lives have an unexpected ordering");
    std::cout << test.name << ": damage at failure " << damage << " (published "
              << test.published_damage << "), second block predicted/measured " << predicted_second
              << '/' << test.second_cycles << " cycles\n";
  }
}

template <typename F> void must_reject(F check) {
  try {
    check();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("Invalid fatigue data accepted");
}

} // namespace

int main() try {
  std::cout << std::setprecision(10);
  check_sequence();
  check_life_dataset();
  must_reject([] { fatigue::rainflow({1., std::numeric_limits<double>::quiet_NaN()}); });
  must_reject([] { fatigue::miner_damage({{2., 0., -1.}}, [](double, double) { return 2.; }); });
  must_reject([] { fatigue::miner_damage({{2., 0., 1.}}, [](double, double) { return 0.; }); });
  std::cout << "PASS rainflow counts and published fatigue-life damage comparison\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
