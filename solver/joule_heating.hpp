// SPDX-License-Identifier: MIT
#pragma once

#include "job_reader.hpp"
#include "thermal_tet10.hpp"

namespace electrothermal {

struct Electrode {
  double voltage_V;
  std::vector<int> rows;
};

// Steady, isotropic electrical conduction on the thermal mesh. Assemble
// current and power with the same geometry and quadrature.
template <typename Component>
job_reader::json deposit(const job_reader::json &input, const std::vector<tet10::Point> &points,
                         const std::vector<job_reader::Element> &cells, const Component &root,
                         mfem::Vector &thermal_load) {
  using job_reader::json;
  const auto real = [](const json &value) {
    if (!value.is_number() || !std::isfinite(value.get<double>()))
      throw std::invalid_argument("Electrical inputs must be finite numbers");
    return value.get<double>();
  };
  const double sigma = real(input.at("conductivity_S_per_mm"));
  if (!(sigma > 0.))
    throw std::invalid_argument("Electrical conductivity must be positive");
  const auto &entries = input.at("electrodes");
  if (!entries.is_array() || entries.size() < 2)
    throw std::invalid_argument("Electrical conduction requires at least two electrodes");
  std::vector<Electrode> electrodes;
  std::set<int> fixed, anchored;
  const int size = thermal_load.Size();
  for (const auto &entry : entries) {
    Electrode electrode{real(entry.at("voltage_V")), {}};
    const auto &rows = entry.at("rows");
    if (!rows.is_array() || rows.empty())
      throw std::invalid_argument("Each electrical electrode must contain node rows");
    for (const auto &row : rows) {
      const int i = job_reader::node_reference(row, size, "Electrical electrode rows");
      if (!fixed.insert(i).second)
        throw std::invalid_argument("Electrical electrode rows must be unique across electrodes");
      electrode.rows.push_back(i);
      anchored.insert(root(i));
    }
    electrodes.push_back(std::move(electrode));
  }
  for (int i = 0; i < size; ++i)
    if (anchored.count(root(i)) == 0)
      throw std::invalid_argument("Electrical component has no prescribed voltage");

  const auto quadrature = [&](auto visit) {
    for (const auto &cell : cells) {
      const auto rows = cell.nodes.get<std::array<int, 10>>();
      tet10::Nodes geometry;
      for (int i = 0; i < 10; ++i)
        geometry[i] = points[rows[i]];
      thermal::detail::integrate(
          geometry, [&](const auto &basis, const auto &jacobian, double det, double weight) {
            visit(rows, basis.values,
                  tet10::detail::physical_gradients(basis.reference_gradients, jacobian, det),
                  sigma * weight);
          });
    }
  };
  mfem::SparseMatrix conduction(size);
  quadrature([&](const auto &rows, const auto &, const auto &gradients, double weight) {
    for (int i = 0; i < 10; ++i)
      for (int j = 0; j <= i; ++j) {
        const double entry = weight * std::inner_product(gradients[i].begin(), gradients[i].end(),
                                                         gradients[j].begin(), 0.);
        conduction.Add(rows[i], rows[j], entry);
        if (i != j)
          conduction.Add(rows[j], rows[i], entry);
      }
  });
  conduction.Finalize(0);
  if (conduction.CheckFinite() != 0)
    throw std::invalid_argument("Electrical conduction matrix is out of range");

  // Subtract a common voltage gauge to keep the solve and power independent of absolute bias.
  const double gauge = electrodes.front().voltage_V;
  mfem::SparseMatrix constrained(conduction);
  mfem::Vector rhs(size), potential(size), current(size);
  rhs = 0.;
  potential = 0.;
  for (const auto &[voltage, rows] : electrodes) {
    const double offset = voltage - gauge;
    if (!std::isfinite(offset))
      throw std::invalid_argument("Electrical voltage difference is out of range");
    for (int i : rows) {
      constrained.EliminateRowCol(i, offset, rhs);
      potential[i] = offset;
    }
  }
  if (rhs.CheckFinite() != 0)
    throw std::invalid_argument("Electrical right-hand side is out of range");
  mfem::GSSmoother smoother(constrained);
  mfem::CGSolver solver;
  solver.SetPreconditioner(smoother);
  solver.SetOperator(constrained);
  solver.SetRelTol(1e-12);
  solver.SetAbsTol(0.);
  solver.SetMaxIter(1000);
  solver.SetPrintLevel(-1);
  solver.iterative_mode = true;
  solver.Mult(rhs, potential);
  if (!solver.GetConverged() || potential.CheckFinite() != 0)
    throw std::runtime_error("Electrical conduction solve failed to converge");
  for (const auto &[voltage, rows] : electrodes)
    for (int i : rows)
      potential[i] = voltage - gauge;

  conduction.Mult(potential, current);
  double net = 0., total_current = 0., input_power = 0.;
  json electrode_result = json::array();
  for (const auto &[voltage, rows] : electrodes) {
    double incoming = 0.;
    for (int i : rows)
      incoming += current[i];
    net += incoming;
    total_current += std::abs(incoming);
    input_power += (voltage - gauge) * incoming;
    electrode_result.push_back({{"voltage_V", voltage}, {"incoming_current_A", incoming}});
  }
  for (int i : fixed)
    current[i] = 0.;
  const double current_tolerance = 1e-12 + 1e-9 * total_current;
  if (current.CheckFinite() != 0 || !std::isfinite(total_current) ||
      !(std::abs(net) <= current_tolerance && current.Normlinf() <= current_tolerance))
    throw std::runtime_error("Electrical current balance failed");

  mfem::Vector joule_load(size);
  joule_load = 0.;
  double generated = 0.;
  quadrature([&](const auto &rows, const auto &shape, const auto &gradients, double weight) {
    tet10::Point gradient{};
    for (int i = 1; i < 10; ++i)
      for (int d = 0; d < 3; ++d)
        gradient[d] += gradients[i][d] * (potential[rows[i]] - potential[rows[0]]);
    const double power =
        weight * std::inner_product(gradient.begin(), gradient.end(), gradient.begin(), 0.);
    generated += power;
    for (int i = 0; i < 10; ++i)
      joule_load[rows[i]] += shape[i] * power;
  });
  const double power_tolerance = 1e-12 + 1e-9 * generated;
  if (joule_load.CheckFinite() != 0 || !std::isfinite(generated) ||
      !(std::abs(input_power - generated) <= power_tolerance &&
        std::abs(joule_load.Sum() - generated) <= power_tolerance))
    throw std::runtime_error("Electrical work and deposited Joule heat do not balance");
  thermal_load += joule_load;

  potential += gauge;
  if (potential.CheckFinite() != 0)
    throw std::runtime_error("Absolute electrical potential is out of range");
  for (const auto &[voltage, rows] : electrodes)
    for (int i : rows)
      potential[i] = voltage;
  return {{"potential_V", std::vector<double>(potential.GetData(), potential.GetData() + size)},
          {"electrodes", std::move(electrode_result)},
          {"current_balance_A", net},
          {"input_power_W", input_power},
          {"joule_heat_W", generated},
          {"deposited_heat_W", joule_load.Sum()}};
}

} // namespace electrothermal
