// SPDX-License-Identifier: MIT
#pragma once

#include "contact_linear_projection.hpp"

namespace contact_search {

struct ContactSampleId {
  std::size_t interface, slave_face, master_face, quadrature;
};

template <std::size_t N> struct ContactStencil {
  std::array<std::size_t, N> nodes;
  std::array<long double, N> shape, du, dv;
  detail::WidePosition tangent_u, tangent_v;
};

template <std::size_t N> struct NormalContactSample {
  ContactSampleId id;
  ContactStencil<N> slave, master;
  detail::WidePosition master_uu, master_uv, master_vv;
  long double gap, area_weight, penalty;
  bool interior_projection;
  long double gap_offset = 0;
  int edge = -1;
  detail::WidePosition edge_normal{};

  long double effective_gap() const { return gap + gap_offset; }
};

template <std::size_t N> struct NormalContactState {
  std::size_t node_count;
  std::vector<NormalContactSample<N>> active;
};

namespace detail {

template <std::size_t N, class Shape, class DU, class DV>
ContactStencil<N> contact_stencil(const job_reader::ContactFacet &facet,
                                  const std::vector<Position> &positions, const Shape &shape,
                                  const DU &du, const DV &dv) {
  ContactStencil<N> stencil{};
  const auto origin = wide(positions[facet.nodes[0]]);
  for (std::size_t a = 0; a < N; ++a) {
    const auto node = facet.nodes[a];
    stencil.nodes[a] = node;
    stencil.shape[a] = shape[a];
    stencil.du[a] = du[a];
    stencil.dv[a] = dv[a];
    const auto offset = difference(wide(positions[node]), origin);
    for (int d = 0; d < 3; ++d) {
      stencil.tangent_u[d] += du[a] * offset[d];
      stencil.tangent_v[d] += dv[a] * offset[d];
    }
  }
  return stencil;
}

inline std::vector<Position> checked_penalty_residual(const std::vector<WidePosition> &residual) {
  std::vector<Position> result(residual.size());
  for (std::size_t i = 0; i < result.size(); ++i)
    for (int d = 0; d < 3; ++d) {
      result[i][d] = static_cast<double>(residual[i][d]);
      if (!std::isfinite(result[i][d]))
        throw std::runtime_error("contact penalty residual exceeds the numeric range");
    }
  return result;
}

template <std::size_t N>
WidePosition contact_interpolate(const ContactStencil<N> &stencil, const std::array<long double, N> &shape,
                                 const std::vector<Position> &direction) {
  WidePosition result{};
  for (std::size_t a = 0; a < N; ++a)
    for (int d = 0; d < 3; ++d)
      result[d] += shape[a] * direction[stencil.nodes[a]][d];
  return result;
}

inline WidePosition area_action(const WidePosition &u, const WidePosition &v,
                                const WidePosition &du, const WidePosition &dv) {
  auto action = cross(du, v);
  const auto other = cross(u, dv);
  for (int d = 0; d < 3; ++d)
    action[d] += other[d];
  return action;
}

} // namespace detail

// Differentiate the residual at the configuration supplied to refresh. The
// active branch normally has an interior master projection. At a shared
// edge the surface search can request the one-sided derivative on its
// chosen facet, provided the projection lies in its normal footprint.
template <std::size_t N>
std::vector<Position> apply_normal_contact_tangent(const NormalContactState<N> &state,
                                                    const std::vector<Position> &direction,
                                                    bool use_selected_facet = false) {
  using namespace detail;
  if (direction.size() != state.node_count)
    throw std::runtime_error("contact tangent direction has the wrong node count");
  for (const auto &p : direction)
    wide(p);
  std::vector<WidePosition> result(state.node_count);
  for (const auto &sample : state.active) {
    if (!sample.interior_projection && !use_selected_facet)
      throw std::runtime_error("contact tangent requires an interior master projection");
    const auto &s = sample.slave, &m = sample.master;
    const auto relative = difference(contact_interpolate(s, s.shape, direction),
                                     contact_interpolate(m, m.shape, direction));
    auto mu = contact_interpolate(m, m.du, direction);
    auto mv = contact_interpolate(m, m.dv, direction);
    const auto master_area = cross(m.tangent_u, m.tangent_v);
    const auto master_scale = norm(master_area);
    auto normal = master_area;
    for (auto &x : normal)
      x /= master_scale;

    if (sample.edge >= 0)
      normal = sample.edge_normal;
    // Differentiate (x_slave - x_master) · x_master,i = 0.
    const auto gap = sample.gap;
    const auto h00 = dot(m.tangent_u, m.tangent_u) - gap * dot(normal, sample.master_uu);
    const auto h01 = dot(m.tangent_u, m.tangent_v) - gap * dot(normal, sample.master_uv);
    const auto h11 = dot(m.tangent_v, m.tangent_v) - gap * dot(normal, sample.master_vv);
    const auto determinant = h00 * h11 - h01 * h01;
    if (!(h00 > 0 && determinant > 0) || !std::isfinite(determinant))
      throw std::runtime_error("singular contact projection tangent");
    const auto rhs_u = dot(m.tangent_u, relative) + gap * dot(normal, mu);
    const auto rhs_v = dot(m.tangent_v, relative) + gap * dot(normal, mv);
    auto u = (h11 * rhs_u - h01 * rhs_v) / determinant;
    auto v = (h00 * rhs_v - h01 * rhs_u) / determinant;
    if (sample.edge >= 0) {
      // Restrict the projection Hessian to the one free edge coordinate.
      const int a = sample.edge == 1 ? 0 : 1;
      const int b = sample.edge == 2 ? 0 : -1;
      const auto dt = (a * rhs_u + b * rhs_v) / (a * a * h00 + 2 * a * b * h01 + b * b * h11);
      u = a * dt;
      v = b * dt;
    }
    for (int d = 0; d < 3; ++d) {
      mu[d] += u * sample.master_uu[d] + v * sample.master_uv[d];
      mv[d] += u * sample.master_uv[d] + v * sample.master_vv[d];
    }
    const auto master_action = area_action(m.tangent_u, m.tangent_v, mu, mv);
    const auto normal_component = dot(normal, master_action);
    const auto slave_area = cross(s.tangent_u, s.tangent_v);
    const auto slave_scale = norm(slave_area);
    const auto slave_action = area_action(s.tangent_u, s.tangent_v,
                                         contact_interpolate(s, s.du, direction),
                                         contact_interpolate(s, s.dv, direction));
    const auto gap_action = dot(normal, relative);
    const auto area_ratio = dot(slave_area, slave_action) / (slave_scale * slave_scale);
    const auto scale = sample.penalty * sample.area_weight;
    const auto effective_gap = sample.effective_gap();
    for (int d = 0; d < 3; ++d) {
      const auto normal_action = sample.edge >= 0
          ? (relative[d] - u * m.tangent_u[d] - v * m.tangent_v[d] - normal[d] * gap_action) / gap
          : (master_action[d] - normal[d] * normal_component) / master_scale;
      const auto force = scale * ((gap_action + effective_gap * area_ratio) * normal[d] +
                                  effective_gap * normal_action);
      for (std::size_t a = 0; a < N; ++a) {
        const auto shape_action = m.du[a] * u + m.dv[a] * v;
        result[s.nodes[a]][d] += s.shape[a] * force;
        result[m.nodes[a]][d] -= m.shape[a] * force + scale * effective_gap * normal[d] * shape_action;
      }
    }
  }
  return checked_penalty_residual(result);
}

} // namespace contact_search
