// SPDX-License-Identifier: MIT
#pragma once

#include "material_point_numeric.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace material_table {

// A borrowed view of axes and values validated by Table. Pointers must be
// accessible in the execution space using the view.
struct View {
  const double *temperatures, *rates, *values;
  std::size_t temperature_count, rate_count;

  MFEM_MATERIAL_HD static bool valid_coordinate(double x) {
    return material_point_numeric::finite(x) && x >= 0;
  }

  // The caller checks both coordinates with valid_coordinate before lookup.
  MFEM_MATERIAL_HD double lookup(double temperature_K, double rate_per_s) const {
    const auto temperature = locate(temperatures, temperature_count, temperature_K);
    const auto rate = locate(rates, rate_count, rate_per_s);
    const auto *lower = values + temperature.lower * rate_count;
    const auto *upper = values + temperature.upper * rate_count;
    return interpolate(interpolate(lower[rate.lower], lower[rate.upper], rate.fraction),
                       interpolate(upper[rate.lower], upper[rate.upper], rate.fraction), temperature.fraction);
  }

private:
  struct Span {
    std::size_t lower, upper;
    double fraction;
  };

  MFEM_MATERIAL_HD static Span locate(const double *axis, std::size_t count, double x) {
    x = x < axis[0] ? axis[0] : (x > axis[count - 1] ? axis[count - 1] : x);
    // Upper bound selects the last copy at a repeated knot.
    std::size_t first = 0, last = count;
    while (first < last) {
      const auto mid = first + (last - first) / 2;
      if (axis[mid] <= x)
        first = mid + 1;
      else
        last = mid;
    }
    const auto lower = first - 1;
    if (x == axis[lower])
      return {lower, lower, 0};
    return {lower, first, (x - axis[lower]) / (axis[first] - axis[lower])};
  }

  MFEM_MATERIAL_HD static double interpolate(double left, double right, double fraction) {
    if (fraction == 0)
      return left;
    const double value = (1 - fraction) * left + fraction * right;
    const double low = left < right ? left : right, high = left < right ? right : left;
    return value < low ? low : (value > high ? high : value);
  }
};

class Table {
public:
  // A scalar property in caller-defined units. Values are temperature-major
  // with strain rate varying fastest. A repeated knot stores its left and
  // right limits in that order.
  Table(std::vector<double> temperatures_K, std::vector<double> rates_per_s,
        std::vector<double> values)
      : temperatures_(std::move(temperatures_K)), rates_(std::move(rates_per_s)),
        values_(std::move(values)) {
    validate_axis(temperatures_, "Temperature axis must be nonempty, finite and nonnegative in kelvin");
    validate_axis(rates_, "Strain-rate axis must be nonempty, finite and nonnegative in s^-1");
    if (values_.size() / rates_.size() != temperatures_.size() || values_.size() % rates_.size() != 0 ||
        !std::all_of(values_.begin(), values_.end(), [](double v) { return std::isfinite(v); }))
      throw std::invalid_argument("Material table requires one finite value per temperature/rate grid entry");
  }

  // Clamp each axis independently, interpolate linearly in the supplied
  // units, and select the right limit at an exact repeated knot.
  double evaluate(double temperature_K, double rate_per_s) const {
    if (!View::valid_coordinate(temperature_K) || !View::valid_coordinate(rate_per_s))
      throw std::invalid_argument("Material table requires finite nonnegative temperature and strain rate");
    return view().lookup(temperature_K, rate_per_s);
  }

  View view() const {
    return {temperatures_.data(), rates_.data(), values_.data(), temperatures_.size(), rates_.size()};
  }

private:
  static void validate_axis(const std::vector<double> &axis, const char *message) {
    if (axis.empty() || !std::all_of(axis.begin(), axis.end(), View::valid_coordinate))
      throw std::invalid_argument(message);
    if (!std::is_sorted(axis.begin(), axis.end()))
      throw std::invalid_argument("Material table axes must be in nondecreasing order");
    for (std::size_t i = 2; i < axis.size(); ++i)
      if (axis[i] == axis[i - 2])
        throw std::invalid_argument("Material table knot may occur at most twice");
  }

  std::vector<double> temperatures_, rates_, values_;
};

} // namespace material_table
