// SPDX-License-Identifier: MIT
#pragma once

#include "multipoint_constraints.hpp"

#include <limits>

namespace truss_sensitivity {

struct Member {
  int first, second;
  double young_MPa, area_mm2;
};

struct Result {
  mfem::Vector displacement_mm;
  double compliance_N_mm;
  std::vector<double> area_gradient_N_per_mm;
};

// Fixed geometry, forces and homogeneous affine constraints. For C = f^T u,
// equilibrium and symmetry give dC/dA_e = -u_e^T (dK_e/dA_e) u_e.
inline Result evaluate(const std::vector<line_elements::Vector> &nodes,
                       const std::vector<Member> &members, const mfem::Vector &force_N,
                       const multipoint_constraints::Elimination &constraints) {
  const int dofs = constraints.basis().Height();
  if (dofs % 3 != 0 || nodes.size() != static_cast<std::size_t>(dofs / 3) || members.empty() ||
      force_N.Size() != dofs || force_N.CheckFinite() != 0)
    throw std::invalid_argument(
        "Truss sensitivity requires matching nodes, members and finite loads");
  if (constraints.offset().Normlinf() != 0.)
    throw std::invalid_argument("Truss compliance sensitivity requires homogeneous constraints");

  mfem::DenseMatrix stiffness(dofs);
  stiffness = 0.;
  for (const auto &member : members) {
    if (member.first < 0 || member.first >= dofs / 3 || member.second < 0 ||
        member.second >= dofs / 3)
      throw std::invalid_argument("Truss sensitivity member refers to an invalid node");
    const auto local = line_elements::truss_stiffness(nodes[member.first], nodes[member.second],
                                                      member.young_MPa, member.area_mm2);
    const int ends[] = {3 * member.first, 3 * member.second};
    for (int j = 0; j < 6; ++j)
      for (int i = 0; i < 6; ++i)
        stiffness(ends[i / 3] + i % 3, ends[j / 3] + j % 3) += local(i, j);
  }
  if (stiffness.CheckFinite() != 0)
    throw std::runtime_error("Assembled truss stiffness is out of range");
  auto reduced = constraints.reduce(stiffness, force_N);
  if (reduced.stiffness.CheckFinite() != 0 || reduced.load.CheckFinite() != 0)
    throw std::runtime_error("Reduced truss system is out of range");

  const int free = reduced.load.Size();
  if (free != 0) {
    mfem::Array<int> pivots(free);
    const double pivot_tolerance =
        std::numeric_limits<mfem::real_t>::epsilon() * free * reduced.stiffness.MaxMaxNorm();
    mfem::LUFactors factors(reduced.stiffness.HostReadWrite(), pivots.GetData());
    if (!factors.Factor(free, pivot_tolerance))
      throw std::runtime_error("Constrained truss stiffness is singular");
    // LAPACK's LU does not apply the optional MFEM pivot tolerance.
    for (int i = 0; i < free; ++i)
      if (!(std::abs(reduced.stiffness(i, i)) > pivot_tolerance))
        throw std::runtime_error("Constrained truss stiffness is singular");
    factors.Solve(free, 1, reduced.load.HostReadWrite());
  }

  Result result{constraints.expand(reduced.load), 0., {}};
  result.compliance_N_mm = force_N * result.displacement_mm;
  if (result.displacement_mm.CheckFinite() != 0 || !std::isfinite(result.compliance_N_mm))
    throw std::runtime_error("Truss compliance is out of range");

  result.area_gradient_N_per_mm.reserve(members.size());
  const auto *u = result.displacement_mm.HostRead();
  for (const auto &member : members) {
    line_elements::Vector axis{};
    const double length =
        line_elements::detail::direction(nodes[member.first], nodes[member.second], axis);
    double extension = 0.;
    for (int d = 0; d < 3; ++d)
      extension += axis[d] * (u[3 * member.second + d] - u[3 * member.first + d]);
    const double derivative = -member.young_MPa * (extension / length) * extension;
    if (!std::isfinite(derivative))
      throw std::runtime_error("Truss area sensitivity is out of range");
    result.area_gradient_N_per_mm.push_back(derivative);
  }
  return result;
}

} // namespace truss_sensitivity
