// SPDX-License-Identifier: MIT
#pragma once

#include <mfem.hpp>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace diffusion_adaptivity {

// Serial CPU reference for unit diffusion, scalar Q1 and straight quadrilaterals.
// Enable the mesh's nonconforming hierarchy before creating the space.
inline mfem::Vector estimate(mfem::GridFunction &solution) {
  if (!solution.FESpace())
    throw std::invalid_argument("Diffusion adaptivity requires an attached finite element space");
  auto &space = *solution.FESpace();
  auto &mesh = *space.GetMesh();
  if (mesh.GetNE() == 0 || mesh.Dimension() != 2 || mesh.SpaceDimension() != 2 || mesh.GetNodes() ||
      !mesh.Nonconforming() || space.GetVDim() != 1 ||
      !dynamic_cast<const mfem::H1_FECollection *>(space.FEColl()) ||
      space.GetMaxElementOrder() != 1)
    throw std::invalid_argument("Diffusion adaptivity requires scalar Q1 on a straight 2D NC mesh");
  for (int i = 0; i < mesh.GetNE(); ++i)
    if (mesh.GetElementBaseGeometry(i) != mfem::Geometry::SQUARE)
      throw std::invalid_argument("Diffusion adaptivity requires a quadrilateral mesh");
  if (space.GetNE() != mesh.GetNE() || solution.GetSequence() != space.GetSequence() ||
      solution.CheckFinite() != 0)
    throw std::invalid_argument("Diffusion adaptivity requires a current, finite solution");

  mfem::DiffusionIntegrator diffusion;
  mfem::FiniteElementSpace recovered_gradient(&mesh, space.FEColl(), 2);
  mfem::ZienkiewiczZhuEstimator recovery(diffusion, solution, recovered_gradient);
  mfem::Vector indicators(recovery.GetLocalErrors());
  if (indicators.CheckFinite() != 0)
    throw std::runtime_error("Recovered gradient error is out of range");
  return indicators;
}

namespace detail {
// Keep the field usable as an initial guess. Callers must update or rebuild
// any other finite element spaces and assembled forms on the modified mesh.
inline void transfer(mfem::GridFunction &solution) {
  auto &space = *solution.FESpace();
  space.Update();
  solution.Update();
  space.UpdatesFinished();
}
} // namespace detail

// Mark the smallest descending set accounting for the requested fraction
// of squared indicators. Break ties in mesh order.
inline bool refine(mfem::GridFunction &solution, double fraction) {
  if (!(fraction > 0. && fraction <= 1.))
    throw std::invalid_argument("Diffusion refinement fraction must be in (0, 1]");
  const auto indicators = estimate(solution);
  const double scale = indicators.Normlinf();
  if (scale == 0.)
    return false;

  std::vector<double> weights(indicators.Size());
  std::vector<int> order(indicators.Size());
  std::iota(order.begin(), order.end(), 0);
  for (int i = 0; i < indicators.Size(); ++i) {
    const double scaled = indicators[i] / scale;
    weights[i] = scaled * scaled;
  }
  std::stable_sort(order.begin(), order.end(),
                   [&](int a, int b) { return weights[a] > weights[b]; });
  const double target = fraction * std::accumulate(weights.begin(), weights.end(), 0.);
  mfem::Array<int> marked;
  double selected = 0.;
  for (int i : order) {
    if (weights[i] == 0.)
      break;
    marked.Append(i);
    selected += weights[i];
    if (selected >= target)
      break;
  }
  solution.FESpace()->GetMesh()->GeneralRefinement(marked, 1, 1);
  detail::transfer(solution);
  return true;
}

// Merge complete sibling groups only when their root-sum-square estimate
// is below the supplied threshold. Both directions limit hanging levels to one.
inline bool coarsen(mfem::GridFunction &solution, double sibling_goal) {
  if (!std::isfinite(sibling_goal) || sibling_goal <= 0.)
    throw std::invalid_argument("Diffusion coarsening goal must be finite and positive");
  auto errors = estimate(solution);
  for (int i = 0; i < errors.Size(); ++i) {
    // One child at or above the goal already bars a parent from coarsening.
    const double relative = std::min<double>(errors[i], sibling_goal) / sibling_goal;
    errors[i] = relative * relative;
  }
  if (!solution.FESpace()->GetMesh()->DerefineByError(errors, 1., 1))
    return false;
  detail::transfer(solution);
  return true;
}

} // namespace diffusion_adaptivity
