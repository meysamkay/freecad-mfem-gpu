// SPDX-License-Identifier: MIT
#include "thermal_device.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <nlohmann/json.hpp>
#include <string_view>

namespace {
using namespace thermal;
using Points = std::vector<tet10::Point>;

void require(bool good, const char *message) {
  if (!good)
    throw std::runtime_error(message);
}

void verify_resident(const mfem::Vector &vector, bool cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda) {
    cudaPointerAttributes attributes{};
    require(cudaDeviceSynchronize() == cudaSuccess && vector.GetMemory().DeviceIsValid() &&
            cudaPointerGetAttributes(&attributes, vector.Read()) == cudaSuccess &&
            attributes.type == cudaMemoryTypeDevice, "Thermal action failed CUDA execution or residency");
  }
#else
  (void)vector;
  (void)cuda;
#endif
}

double parity(const mfem::Vector &actual, const mfem::Vector &expected) {
  const auto *a = actual.HostRead(), *b = expected.HostRead();
  double error = 0.;
  for (int i = 0; i < actual.Size(); ++i) {
    require(std::isfinite(a[i]) && std::isfinite(b[i]), "Nonfinite thermal action result");
    error = std::max(error, std::abs(a[i] - b[i]));
  }
  return error;
}

void check_volume(const Points &points, const std::vector<VolumeCell> &cells, const mfem::Vector &T, bool cuda) {
  const ThermalVolumeDevice op(points, cells);
  mfem::Vector expected_K(T.Size()), expected_C(T.Size()), actual(T.Size()), uniform(T.Size());
  expected_K = 0.;
  expected_C = 0.;
  auto *k = expected_K.HostWrite(), *c = expected_C.HostWrite();
  const auto *values = T.HostRead();
  for (const auto &cell : cells) {
    tet10::Nodes geometry;
    mfem::Vector local(10), y(10);
    for (int i = 0; i < 10; ++i) {
      geometry[i] = points.at(cell.nodes[i]);
      local[i] = values[cell.nodes[i]];
    }
    const auto assembled = conduction_capacity(geometry, cell.conductivity_W_per_mm_K, cell.heat_capacity_J_per_mm3_K);
    assembled.conduction_W_per_K.Mult(local, y);
    for (int i = 0; i < 10; ++i)
      k[cell.nodes[i]] += y[i];
    assembled.capacity_J_per_K.Mult(local, y);
    for (int i = 0; i < 10; ++i)
      c[cell.nodes[i]] += y[i];
  }
  op.diffusion(T, actual);
  verify_resident(T, cuda);
  verify_resident(actual, cuda);
  const double diffusion = parity(actual, expected_K);
  op.capacity(T, actual);
  verify_resident(actual, cuda);
  const double capacity = parity(actual, expected_C);
  uniform = 350.;
  op.diffusion(uniform, actual);
  verify_resident(actual, cuda);
  const double null_mode = actual.Normlinf();
  std::cout << "Curved Tet10 max diffusion difference " << diffusion << " W, capacity difference " << capacity
            << " J, uniform diffusion " << null_mode << " W\n";
  require(diffusion <= 1e-12 && capacity <= 1e-11 && null_mode <= 1e-14, "Curved thermal volume action differs from CPU");
}

void check_faces(const Points &reference, const std::vector<BoundaryFace> &faces,
                 const mfem::Vector &T, const mfem::Vector &dT, bool cuda) {
  auto moved = reference;
  for (auto &p : moved) {
    p[0] = 1.1 * p[0] + .07 * p[2];
    p[1] = 1.15 * p[1];
    p[2] *= .96;
  }
  moved[7][2] -= .075;
  const ThermalBoundaryDevice initial(reference, faces), deformed(moved, faces);
  mfem::Vector expected_r(T.Size()), expected_K(T.Size()), result(T.Size()), before(T.Size());
  expected_r = 0.;
  expected_K = 0.;
  auto *r = expected_r.HostWrite(), *k = expected_K.HostWrite();
  const auto *values = T.HostRead(), *direction = dT.HostRead();
  for (const auto &face : faces) {
    tri6::Nodes geometry;
    std::array<double, 6> nodal;
    mfem::Vector increment(6), y(6);
    for (int i = 0; i < 6; ++i) {
      const int node = face.nodes[i];
      geometry[i] = moved.at(node);
      nodal[i] = values[node];
      increment[i] = direction[node];
    }
    const auto terms = boundary_terms(geometry, nodal, face.boundary);
    terms.tangent_W_per_K.Mult(increment, y);
    for (int i = 0; i < 6; ++i) {
      r[face.nodes[i]] += terms.residual_W[i];
      k[face.nodes[i]] += y[i];
    }
  }
  initial.residual(T, before);
  deformed.residual(T, result);
  verify_resident(T, cuda);
  verify_resident(result, cuda);
  const double residual = parity(result, expected_r);
  const double changed = parity(before, result);
  deformed.tangent(T, dT, result);
  verify_resident(dT, cuda);
  verify_resident(result, cuda);
  const double tangent_error = parity(result, expected_K);
  std::cout << "Deformed Tri6 max residual difference " << residual << " W, tangent difference " << tangent_error
            << " W, motion changed residual by " << changed << " W\n";
  require(residual <= 1e-13 && tangent_error <= 1e-13 && changed > 1e-5,
          "Deformed thermal boundary action differs from CPU or missed the deformation");
  mfem::Vector invalid(T.Size());
  invalid = -1.;
  try {
    deformed.residual(invalid, result);
    throw std::logic_error("Thermal device action accepted a negative radiation temperature");
  } catch (const std::runtime_error &) {
  }
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 3 ? argv[1] : "";
  const bool cuda = backend == "cuda";
  require(backend == "cpu" || backend == "debug" || cuda, "usage: check_thermal_device cpu|debug|cuda curved_tet10_v2.json");
  if (cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << ", visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("Thermal check was built without CUDA");
#endif
  }
  mfem::Device device(argv[1]);
  require(!cuda || mfem::Device::Allows(mfem::Backend::CUDA), "Native CUDA backend inactive");
  require(backend != "debug" || mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "Debug backend inactive");
  device.Print();
  std::ifstream input(argv[2]);
  const auto fixture = nlohmann::json::parse(input);
  auto points = fixture.at("nodes").get<Points>();
  const VolumeCell first{fixture.at("elements")[0].at("nodes").get<std::array<int, 10>>(), .8, 3.2};
  const BoundaryFace flux{fixture.at("boundary_faces")[0].at("nodes").get<std::array<int, 6>>(), {.025}};
  require(points.size() == 10, "Thermal parity requires the ten-node curved fixture");
  // Add a second positive-orientation Tet10 sharing the curved interface.
  points.insert(points.end(), {{0, 0, -1}, {0, 0, -.5}, {0, .5, -.5}, {.5, 0, -.5}});
  const VolumeCell second{{0, 2, 1, 10, 5, 4, 11, 7, 12, 13}, 1.2, 4.5};
  const BoundaryFace exchange{{1, 2, 3, 7, 9, 8}, {0., .0003, 293., .76, 300.}};
  mfem::Vector state(points.size()), increment(points.size());
  for (int i = 0; i < state.Size(); ++i) {
    state[i] = 340 + 5 * i + 7 * std::cos(i + 1.);
    increment[i] = std::sin(i + 1.);
  }
  std::cout << std::setprecision(12);
  check_volume(points, {first, second}, state, cuda);
  check_faces(points, {flux, exchange}, state, increment, cuda);
  std::cout << "Stage backends: geometry_and_packing=cpu, diffusion=" << backend << ", capacity=" << backend
            << ", boundary_residual=" << backend << ", boundary_temperature_tangent=" << backend
            << ", validation=cpu\n"
            << "PASS " << backend << " curved thermal volume and deformed-face parity\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
