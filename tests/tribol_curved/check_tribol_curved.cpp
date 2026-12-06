// SPDX-License-Identifier: MIT
#include "axom/slic.hpp"
#include "mfem.hpp"
#include "tribol/interface/mfem_tribol.hpp"
#include "tribol/interface/tribol.hpp"

#include <mpi.h>

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
constexpr int lower_face = 2, upper_face = 3;
constexpr double initial_gap = 0.04, closed_shift = -0.06, side_penalty = 2000.0;
constexpr double between_bodies = 1.0 + initial_gap / 2;
using Force = std::array<double, 3>;

mfem::Mesh block(int divisions, bool upper) {
  auto mesh = mfem::Mesh::MakeCartesian3D(divisions, divisions, 1, mfem::Element::HEXAHEDRON);
  mfem::Array<int> vertices;
  for (int b = 0; b < mesh.GetNBE(); ++b) {
    mesh.GetBdrElementVertices(b, vertices);
    bool interface = true;
    for (const int v : vertices)
      interface &= mesh.GetVertex(v)[2] == (upper ? 0.0 : 1.0);
    mesh.GetBdrElement(b)->SetAttribute(interface ? (upper ? upper_face : lower_face) : 1);
  }
  if (upper)
    for (int v = 0; v < mesh.GetNV(); ++v)
      mesh.GetVertex(v)[2] += 1.0 + initial_gap;
  mesh.SetAttributes();
  return mesh;
}

double bow(double x, double y) {
  return 0.08 * (x - 0.5) * (x - 0.5) + 0.06 * (y - 0.5) * (y - 0.5);
}

struct Response {
  Force lower{}, upper{};
  double nodal_norm;
};

double magnitude(const Force &force) { return std::hypot(force[0], force[1], force[2]); }

double verify(int lor_factor) {
  auto lower = block(2, false), upper = block(3, true);
  mfem::Mesh *pieces[]{&lower, &upper};
  mfem::Mesh serial(pieces, 2);
  int lower_elements = 0, upper_elements = 0;
  for (int b = 0; b < serial.GetNBE(); ++b) {
    lower_elements += serial.GetBdrAttribute(b) == lower_face;
    upper_elements += serial.GetBdrAttribute(b) == upper_face;
  }
  if (lower_elements != 4 || upper_elements != 9)
    throw std::runtime_error("unexpected nonmatching interface element counts");
  // This one-rank mesh does not need METIS to partition its elements.
  mfem::Array<int> partition(serial.GetNE());
  partition = 0;
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial, partition.GetData());
  mesh.SetCurvature(2, false, 3, mfem::Ordering::byNODES);
  auto &coords = dynamic_cast<mfem::ParGridFunction &>(*mesh.GetNodes());
  auto &space = *coords.ParFESpace();
  const mfem::Vector reference(coords);
  mfem::ParGridFunction response(&space);

  const auto position = [&](double upper_shift) {
    for (int i = 0; i < space.GetNDofs(); ++i) {
      const auto x = reference(space.DofToVDof(i, 0)), y = reference(space.DofToVDof(i, 1));
      const int z_dof = space.DofToVDof(i, 2);
      const double z = reference(z_dof);
      coords(z_dof) = z + bow(x, y) + (z > between_bodies ? upper_shift : 0.0);
    }
    mesh.NodesUpdated();
  };
  position(0.0);
  constexpr int scheme = 0;
  tribol::registerMfemCouplingScheme(scheme, 0, 1, mesh, coords, {lower_face}, {upper_face},
                                    tribol::SURFACE_TO_SURFACE, tribol::NO_CASE,
                                    tribol::COMMON_PLANE, tribol::FRICTIONLESS, tribol::PENALTY,
                                    tribol::BINNING_BVH, tribol::ExecutionMode::Sequential);
  struct Finalize {
    ~Finalize() { tribol::finalize(); }
  } finalize;
  tribol::setMfemLORFactor(scheme, lor_factor);
  tribol::setMfemKinematicConstantPenalty(scheme, side_penalty, side_penalty);

  const auto measure = [&](int cycle, double shift) {
    position(shift);
    tribol::updateMfemParallelDecomposition();
    tribol::RealT dt = 0.001;
    if (tribol::update(cycle, cycle * dt, dt) != 0)
      throw std::runtime_error("Tribol contact update failed");
    response = 0.0;
    tribol::getMfemResponse(scheme, response);
    Response result{{}, {}, response.Norml2()};
    for (int i = 0; i < space.GetNDofs(); ++i) {
      auto &body = reference(space.DofToVDof(i, 2)) > between_bodies ? result.upper : result.lower;
      for (int d = 0; d < 3; ++d)
        body[d] += response(space.DofToVDof(i, d));
    }
    return result;
  };
  const auto print = [](const char *label, const Response &r) {
    std::cout << label << " lower force N [" << r.lower[0] << ", " << r.lower[1] << ", "
              << r.lower[2] << "], upper force N [" << r.upper[0] << ", " << r.upper[1] << ", "
              << r.upper[2] << "], nodal norm N " << r.nodal_norm << '\n';
  };
  const auto open = measure(0, 0.0);
  const auto closed = measure(1, closed_shift);
  const auto reopened = measure(2, 0.0);

  Force imbalance{};
  for (int d = 0; d < 3; ++d)
    imbalance[d] = closed.lower[d] + closed.upper[d];
  // The pinned CommonPlane implementation combines equal side stiffnesses in series.
  // This nominal check uses the vertical overlap and projected area of 1 mm².
  constexpr double nominal_force = -(initial_gap + closed_shift) * side_penalty / 2;
  const double force_error = std::abs(closed.upper[2] - nominal_force);
  const bool balanced_contact = open.nodal_norm <= 1e-10 && reopened.nodal_norm <= 1e-10 &&
                                closed.upper[2] > 0 && closed.lower[2] < 0 &&
                                magnitude(imbalance) <= 1e-9;
  std::cout << std::setprecision(12)
            << "1 MPI rank, order 2, 2x2 vs 3x3 interface, quadratic bow center-to-corner 0.035 mm, "
            << "LOR factor " << lor_factor << '\n';
  print("open", open);
  print("closed", closed);
  print("reopened", reopened);
  std::cout << "force imbalance N " << magnitude(imbalance)
            << ", difference from nominal 20 N " << force_error << '\n';
  if (!balanced_contact)
    throw std::runtime_error("opening, compressive response or force balance check failed");
  return force_error;
}
} // namespace

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  int ranks = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &ranks);
  int status = 1;
  {
    axom::slic::SimpleLogger logger;
    try {
      if (ranks != 1)
        throw std::runtime_error("this check requires one MPI rank and uses explicit partitioning");
      mfem::Device device("cpu");
      device.Print();
      const double default_error = verify(2);
      const double refined_error = verify(8);
      // The nominal force is a scale check. Low-order refinement changes the contact polygons.
      const bool pass = refined_error < default_error && refined_error <= 3.0;
      std::cout << (pass ? "PASS " : "FAIL ") << "curved nonmatching common-plane contact\n";
      status = pass ? 0 : 1;
    } catch (const std::exception &error) {
      std::cerr << error.what() << '\n';
    }
  }
  MPI_Finalize();
  return status;
}
