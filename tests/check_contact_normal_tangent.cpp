// SPDX-License-Identifier: MIT
#include "contact_curved_penalty.hpp"

#include <iomanip>
#include <iostream>

namespace {
using contact_search::Position;
using Positions = std::vector<Position>;
using job_reader::SurfaceContact;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

template <std::size_t N>
bool same_active(const contact_search::NormalContactState<N> &a,
                 const contact_search::NormalContactState<N> &b) {
  if (a.active.size() != b.active.size())
    return false;
  const auto key = [](const contact_search::ContactSampleId &id) {
    return std::tie(id.interface, id.slave_face, id.master_face, id.quadrature);
  };
  for (std::size_t i = 0; i < a.active.size(); ++i)
    if (key(a.active[i].id) != key(b.active[i].id))
      return false;
  return true;
}

template <class Refresh, class Residual>
void directional(const char *label, const SurfaceContact &contact, const Positions &positions,
                 std::size_t first_slave, Refresh refresh, Residual residual) {
  const auto base = refresh(contact, positions);
  require(!base.active.empty(), "expected active contact");
  for (const auto &sample : base.active)
    require(sample.interior_projection, "directional check needs an interior master projection");
  double error[2]{};
  for (int moving = 0; moving < 3; ++moving) {
    Positions direction(positions.size());
    for (std::size_t i = 0; i < direction.size(); ++i) {
      if ((moving == 0 && i < first_slave) || (moving == 1 && i >= first_slave))
        continue;
      const double row = static_cast<double>(i + 1);
      direction[i] = {0.2 * std::sin(row), 0.3 * std::cos(row), 0.4 * std::sin(2 * row)};
    }
    const auto action = contact_search::apply_normal_contact_tangent(base, direction);
    int k = 0;
    for (const double step : {2e-4, 2e-5}) {
      auto plus = positions, minus = positions;
      for (std::size_t i = 0; i < direction.size(); ++i)
        for (int d = 0; d < 3; ++d) {
          plus[i][d] += step * direction[i][d];
          minus[i][d] -= step * direction[i][d];
        }
      require(same_active(base, refresh(contact, plus)) && same_active(base, refresh(contact, minus)),
              "directional difference crossed an active-set transition");
      const auto rp = residual(contact, plus), rm = residual(contact, minus);
      double error2 = 0, reference2 = 0;
      for (std::size_t i = 0; i < direction.size(); ++i)
        for (int d = 0; d < 3; ++d) {
          const double fd = (rp[i][d] - rm[i][d]) / (2 * step);
          const double diff = action[i][d] - fd;
          error2 += diff * diff;
          reference2 += fd * fd;
        }
      require(reference2 > 0, "empty directional derivative reference");
      const double relative = std::sqrt(error2 / reference2);
      require(std::isfinite(relative), "non-finite contact tangent directional error");
      error[k] = std::max(error[k], relative);
      ++k;
    }
  }
  std::cout << label << " active samples " << base.active.size() << ", relative errors at 2e-4 and 2e-5 "
            << error[0] << ' ' << error[1] << '\n';
  require(error[1] <= 1e-7 && error[1] <= std::max(1e-10, error[0] / 20),
          "contact tangent directional error did not converge within tolerance");

  auto open = positions;
  for (std::size_t i = first_slave; i < open.size(); ++i)
    open[i][2] += 0.2;
  require(!contact_search::broad_phase(contact, open).at(0).empty(), "open pose must stay in broad phase");
  const auto inactive = refresh(contact, open);
  require(inactive.active.empty(), "opening did not clear the active set");
  const auto zero = contact_search::apply_normal_contact_tangent(inactive, Positions(positions.size(), {1, 1, 1}));
  for (const auto &row : zero)
    require(row == Position{}, "open contact has nonzero tangent");
  require(same_active(base, refresh(contact, positions)), "reclosing did not recover active samples");
}

void linear() {
  const SurfaceContact contact{{{"slave", {{0, 0, {3, 4, 5}}}}, {"master", {{1, 0, {0, 1, 2}}}}},
                               {{"interface", 0, 1, 1800, 0.5}}};
  const Positions positions{{0, 0, 0.03}, {2, 0, 0}, {0, 2, 0.09},
                            {0.4, 0.4, -0.08}, {0.4, 0.8, -0.05}, {0.8, 0.4, -0.01}};
  directional("Tri3", contact, positions, 3, contact_search::refresh_linear_contact,
              contact_search::assemble_linear_penalty_residual);

  const Positions edge{{0, 0, 0}, {2, 0, 0}, {0, 2, 0},
                       {-0.125, 0.75, -0.05}, {0.25, 1.0, -0.05}, {0.25, 0.5, -0.05}};
  const auto transition = contact_search::refresh_linear_contact(contact, edge);
  require(transition.active.size() == 3 && !transition.active.front().interior_projection,
          "expected an active projection on the master edge");
  bool rejected = false;
  try {
    contact_search::apply_normal_contact_tangent(transition, Positions(edge.size(), {1, 0, 0}));
  } catch (const std::runtime_error &error) {
    rejected = std::string(error.what()).find("interior master projection") != std::string::npos;
  }
  require(rejected, "master edge transition must reject the smooth tangent");
}

Positions curved_positions(double shift) {
  Positions p{{1, 0, 0}, {1, 2, 0}, {0, 1, 0}, {2, 1, 0}, {1, 1, 0},
              {0.5, 1.5, 0}, {0.5, 0.5, 0}, {1.5, 0.5, 0}, {1.5, 1.5, 0},
              {shift, 0.9, 0}, {shift, 1.1, 0}, {shift + 0.2, 1, 0},
              {shift, 1, 0}, {shift + 0.1, 1.05, 0}, {shift + 0.1, 0.95, 0}};
  for (std::size_t i = 0; i < p.size(); ++i) {
    auto &[x, y, z] = p[i];
    z = 0.03 * x * x + 0.02 * x * y + (i < 9 ? 0.10 * y * y : 0.06 * y * y - 0.025);
  }
  return p;
}

void curved() {
  const SurfaceContact contact{
      {{"slave", {{0, 0, {9, 10, 11, 12, 13, 14}}}},
       {"master", {{1, 0, {0, 1, 2, 4, 5, 6}}, {2, 0, {1, 0, 3, 4, 7, 8}}}}},
      {{"interface", 0, 1, 2000, 0.3}}};
  const auto left = curved_positions(0.45), right = curved_positions(1.32);
  using contact_search::refresh_curved_contact;
  const auto a = refresh_curved_contact(contact, left), b = refresh_curved_contact(contact, right);
  require(!a.active.empty() && !b.active.empty(), "missing active samples before or after sliding");
  for (const auto &sample : a.active)
    require(sample.id.master_face == 0, "unexpected master facet before sliding");
  for (const auto &sample : b.active)
    require(sample.id.master_face == 1, "stale master facet after sliding");
  directional("Tri6 before sliding", contact, left, 9, refresh_curved_contact,
              contact_search::assemble_curved_penalty_residual);
  directional("Tri6 after sliding", contact, right, 9, refresh_curved_contact,
              contact_search::assemble_curved_penalty_residual);
}
} // namespace

int main() try {
  std::cout << std::setprecision(8);
  linear();
  curved();
  std::cout << "PASS normal-contact tangent and active-set refresh\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
