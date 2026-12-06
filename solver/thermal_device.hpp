// SPDX-License-Identifier: MIT
#pragma once

#include "thermal_tet10.hpp"
#include "thermal_tri6.hpp"

#include <general/forall.hpp>
#include <vector>

namespace thermal {

struct VolumeCell {
  std::array<int, 10> nodes;
  double conductivity_W_per_mm_K, heat_capacity_J_per_mm3_K;
};

struct BoundaryFace {
  std::array<int, 6> nodes;
  FaceBoundary boundary;
};

namespace detail {
struct ThermalVolumePoint {
  double shape[10], gradient[10][3], diffusion, capacity;
};

struct ThermalFacePoint {
  double shape[6], weight;
};

struct PackedBoundary {
  double flux, h, ambient, emissivity, surroundings;
};

inline int packed_size(std::size_t count, int slots) {
  if (count == 0 || count > static_cast<std::size_t>(std::numeric_limits<int>::max() / slots))
    throw std::invalid_argument("Invalid packed thermal operator size");
  return static_cast<int>(count) * slots;
}

template <std::size_t N>
std::array<tet10::Point, N> gather_geometry(const std::vector<tet10::Point> &points,
                                           const std::array<int, N> &ids, int *out) {
  std::array<tet10::Point, N> geometry;
  for (std::size_t i = 0; i < N; ++i) {
    if (ids[i] < 0 || static_cast<std::size_t>(ids[i]) >= points.size())
      throw std::invalid_argument("Thermal connectivity is outside the coordinate array");
    out[i] = ids[i];
    geometry[i] = points[ids[i]];
  }
  return geometry;
}
} // namespace detail

// Host-validated curved geometry. Quadrature contractions and shared-node
// assembly run on the active MFEM backend.
class ThermalVolumeDevice {
public:
  ThermalVolumeDevice(const std::vector<tet10::Point> &points, const std::vector<VolumeCell> &cells)
      : size_(detail::packed_size(points.size(), 1)),
        nq_(mfem::IntRules.Get(mfem::Geometry::TETRAHEDRON, 7).GetNPoints()),
        nodes_(detail::packed_size(cells.size(), 10)), quadrature_(detail::packed_size(cells.size(), nq_)) {
    auto *ids = nodes_.HostWrite();
    auto *packed = quadrature_.HostWrite();
    for (const auto &cell : cells) {
      const double k = cell.conductivity_W_per_mm_K, c = cell.heat_capacity_J_per_mm3_K;
      if (!(k > 0.) || !(c > 0.) || !std::isfinite(k) || !std::isfinite(c))
        throw std::invalid_argument("Invalid packed Tet10 thermal properties");
      const auto geometry = detail::gather_geometry(points, cell.nodes, ids);
      detail::integrate(geometry, [&](const auto &basis, const auto &jacobian, double det, double weight) {
        const auto gradients = tet10::detail::physical_gradients(basis.reference_gradients, jacobian, det);
        packed->diffusion = k * weight;
        packed->capacity = c * weight;
        if (!std::isfinite(packed->diffusion) || !std::isfinite(packed->capacity))
          throw std::runtime_error("Nonfinite packed thermal weights");
        for (int i = 0; i < 10; ++i) {
          packed->shape[i] = basis.values[i];
          for (int d = 0; d < 3; ++d) {
            if (!std::isfinite(gradients[i][d]))
              throw std::runtime_error("Nonfinite packed thermal gradients");
            packed->gradient[i][d] = gradients[i][d];
          }
        }
        ++packed;
      });
      ids += 10;
    }
  }

  void diffusion(const mfem::Vector &in, mfem::Vector &out) const { apply(in, out, true); }
  void capacity(const mfem::Vector &in, mfem::Vector &out) const { apply(in, out, false); }

  // The unified action can also be used by callers that select an operator
  // at runtime. Inputs are finite nodal temperatures or directions.
  void apply(const mfem::Vector &in, mfem::Vector &out, bool diffusion) const {
    if (in.Size() != size_ || out.Size() != size_ || &in == &out)
      throw std::invalid_argument("Thermal volume action requires matching distinct vectors");
    const auto *input = in.Read();
    auto *output = out.Write();
    if (input == output)
      throw std::invalid_argument("Thermal volume action has aliased buffers");
    const int nq = nq_;
    const auto *ids = nodes_.Read();
    const auto *quadrature = quadrature_.Read();
    mfem::forall(size_, [=] MFEM_HOST_DEVICE(int i) { output[i] = 0.; });
    mfem::forall(nodes_.Size() / 10, [=] MFEM_HOST_DEVICE(int e) {
      const auto *cell = ids + 10 * e;
      double local[10], action[10]{};
      for (int i = 0; i < 10; ++i)
        local[i] = input[cell[i]];
      for (int q = 0; q < nq; ++q) {
        const auto &point = quadrature[nq * e + q];
        if (diffusion) {
          double gradient[3]{};
          for (int i = 1; i < 10; ++i)
            for (int d = 0; d < 3; ++d)
              gradient[d] += point.gradient[i][d] * (local[i] - local[0]);
          for (int i = 0; i < 10; ++i) {
            double dot = 0.;
            for (int d = 0; d < 3; ++d)
              dot += point.gradient[i][d] * gradient[d];
            action[i] += point.diffusion * dot;
          }
        } else {
          double value = 0.;
          for (int i = 0; i < 10; ++i)
            value += point.shape[i] * local[i];
          for (int i = 0; i < 10; ++i)
            action[i] += point.capacity * point.shape[i] * value;
        }
      }
      for (int i = 0; i < 10; ++i)
        ::AtomicAdd(output[cell[i]], action[i]);
    });
  }

private:
  int size_, nq_;
  mfem::Array<int> nodes_;
  mfem::Array<detail::ThermalVolumePoint> quadrature_;
};

// Pass current coordinates to pack a deformed face. These actions hold
// that geometry fixed while differentiating the temperature.
class ThermalBoundaryDevice {
public:
  ThermalBoundaryDevice(const std::vector<tet10::Point> &points, const std::vector<BoundaryFace> &faces)
      : size_(detail::packed_size(points.size(), 1)), nq_(tri6::surface_rule().GetNPoints()),
        nodes_(detail::packed_size(faces.size(), 6)), quadrature_(detail::packed_size(faces.size(), nq_)),
        data_(detail::packed_size(faces.size(), 1)) {
    auto *ids = nodes_.HostWrite();
    auto *packed = quadrature_.HostWrite();
    auto *boundary = data_.HostWrite();
    const auto &rule = tri6::surface_rule();
    for (const auto &face : faces) {
      if (!detail::valid_boundary(face.boundary))
        throw std::invalid_argument("Invalid packed Tri6 thermal boundary data");
      const auto [flux, h, ambient, emissivity, surroundings] = face.boundary;
      *boundary++ = {flux, h, ambient, emissivity, surroundings};
      const auto geometry = detail::gather_geometry(points, face.nodes, ids);
      for (int q = 0; q < nq_; ++q) {
        const auto &p = rule.IntPoint(q);
        const auto surface = tri6::evaluate_surface(geometry, p.x, p.y);
        packed->weight = p.weight * surface.area_scale;
        if (!std::isfinite(packed->weight))
          throw std::runtime_error("Nonfinite packed thermal face area");
        std::copy(surface.shape.begin(), surface.shape.end(), packed->shape);
        ++packed;
      }
      ids += 6;
    }
  }

  void residual(const mfem::Vector &temperature, mfem::Vector &out) const { apply(temperature, out, nullptr); }
  void tangent(const mfem::Vector &temperature, const mfem::Vector &direction, mfem::Vector &out) const {
    apply(temperature, out, &direction);
  }

  void apply(const mfem::Vector &temperature, mfem::Vector &out, const mfem::Vector *direction) const {
    if (temperature.Size() != size_ || out.Size() != size_ || &temperature == &out ||
        (direction && (direction->Size() != size_ || direction == &out)))
      throw std::invalid_argument("Thermal boundary action requires matching distinct output");
    const auto *T = temperature.Read(), *dT = direction ? direction->Read() : nullptr;
    auto *output = out.Write();
    if (output == T || output == dT)
      throw std::invalid_argument("Thermal boundary action has aliased buffers");
    const auto *ids = nodes_.Read();
    const auto *quadrature = quadrature_.Read();
    const auto *boundary = data_.Read();
    const int nq = nq_, count = data_.Size();
    mfem::Array<int> status(count);
    auto *valid = status.Write();
    mfem::forall(size_, [=] MFEM_HOST_DEVICE(int i) { output[i] = 0.; });
    mfem::forall(count, [=] MFEM_HOST_DEVICE(int e) {
      valid[e] = 0;
      const auto *cell = ids + 6 * e;
      const auto &data = boundary[e];
      const FaceBoundary law{data.flux, data.h, data.ambient, data.emissivity, data.surroundings};
      double action[6]{};
      for (int q = 0; q < nq; ++q) {
        const auto &point = quadrature[nq * e + q];
        double value = 0., increment = 0.;
        for (int i = 0; i < 6; ++i) {
          value += point.shape[i] * T[cell[i]];
          if (dT)
            increment += point.shape[i] * dT[cell[i]];
        }
        if (!std::isfinite(value) || (law.emissivity > 0. && value < 0.))
          return;
        const auto flux = detail::boundary_flux(value, law);
        const double power = point.weight * (dT ? flux.derivative * increment : flux.outward);
        for (int i = 0; i < 6; ++i)
          action[i] += point.shape[i] * power;
      }
      for (int i = 0; i < 6; ++i)
        if (!std::isfinite(action[i]))
          return;
      for (int i = 0; i < 6; ++i)
        ::AtomicAdd(output[cell[i]], action[i]);
      valid[e] = 1;
    });
    const auto *accepted = status.HostRead();
    if (std::find(accepted, accepted + count, 0) != accepted + count)
      throw std::runtime_error("Invalid face temperature or output in thermal boundary action");
  }

private:
  int size_, nq_;
  mfem::Array<int> nodes_;
  mfem::Array<detail::ThermalFacePoint> quadrature_;
  mfem::Array<detail::PackedBoundary> data_;
};

} // namespace thermal
