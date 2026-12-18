// SPDX-License-Identifier: MIT
#include <chrono>
#include <csignal>
#include <fstream>
#include <mfem.hpp>
#include <general/forall.hpp>
#include <nlohmann/json.hpp>
#include <optional>
#include <set>
#include "checkpoint.hpp"
#include "force_contact_start.hpp"
#include "increment_state.hpp"
#include "job_reader.hpp"
#include "linear_solver.hpp"
#include "load_steps.hpp"
#include "newton_cutback.hpp"
#include "tet4_surface_contact.hpp"
#include "tet10_cpu_solve.hpp"
#include "tet10_nonlinear_solve.hpp"
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
#include "tet10_contact_coulomb_cuda.cuh"
#include "tet10_contact_normal_cuda.cuh"
static constexpr bool tet10_cuda_normal_compiled = true;
#else
static constexpr bool tet10_cuda_normal_compiled = false;
#endif
using namespace mfem;
using json = nlohmann::json;
static volatile std::sig_atomic_t cancelled = 0.0;
static void interrupt(int) { cancelled = 1; }
static void require(bool ok, const std::string &s) {
  if (!ok)
    throw std::runtime_error(s);
}
#if defined(MFEM_USE_HIP) && (defined(__HIPCC__) || defined(__HIP__))
#define MFG_HIP_BASELINE 1
static void verify_hip_action(const Vector &result, const char *stage) {
  const std::string prefix = std::string("HIP ") + stage;
  require(hipGetLastError() == hipSuccess && hipDeviceSynchronize() == hipSuccess,
          prefix + " kernel execution failed");
  require(result.GetMemory().DeviceIsValid(), prefix + " has no current device result");
  hipPointerAttribute_t attributes{};
  require(hipPointerGetAttributes(&attributes, result.Read()) == hipSuccess &&
              attributes.type == hipMemoryTypeDevice,
          prefix + " result is not device resident");
}
#endif
static double number(const json &j) {
  require(j.is_number(), "Expected a number");
  double x = j.get<double>();
  require(std::isfinite(x), "Non-finite number");
  return x;
}
static int index(const json &j, int n) {
  require(j.is_number_integer(), "Expected integer index");
  int i = j.get<int>();
  require(i >= 0 && i < n, "Index out of range");
  return i;
}
MFEM_HOST_DEVICE inline double inverse(const double *f, double *b) {
  double d = f[0] * (f[4] * f[8] - f[5] * f[7]) - f[1] * (f[3] * f[8] - f[5] * f[6]) +
             f[2] * (f[3] * f[7] - f[4] * f[6]);
  double t = (d > 1e-12) ? 1 / d : 0;
  b[0] = (f[4] * f[8] - f[5] * f[7]) * t;
  b[1] = (f[2] * f[7] - f[1] * f[8]) * t;
  b[2] = (f[1] * f[5] - f[2] * f[4]) * t;
  b[3] = (f[5] * f[6] - f[3] * f[8]) * t;
  b[4] = (f[0] * f[8] - f[2] * f[6]) * t;
  b[5] = (f[2] * f[3] - f[0] * f[5]) * t;
  b[6] = (f[3] * f[7] - f[4] * f[6]) * t;
  b[7] = (f[1] * f[6] - f[0] * f[7]) * t;
  b[8] = (f[0] * f[4] - f[1] * f[3]) * t;
  return d;
}
#include "deformable_contact.hpp"

struct Solid : Operator {
  DeformableContact contact_pair;
  Tet4SurfaceContact surface_contact;
  int ne, nn;
  double mu, lam;
  Array<int> conn, fixed;
  Vector grad, vol, coords, force, bc, area;
  mutable Vector invF, q, det, stress;
  double normal[3] = {0, 0, 1}, offset = 0, penalty = 0.0;
  mutable Vector state;
  mutable bool tangent_applied = false;
  Solid(const json &j, const job_reader::Job &job, bool cuda)
      : Operator(3 * int(j.at("nodes").size())), surface_contact(job, cuda), ne(job.elements.size()),
        nn(j.at("nodes").size()), conn(4 * ne), fixed(height), grad(12 * ne), vol(ne),
        coords(height), force(height), bc(height), area(nn), invF(9 * ne), q(ne), det(ne),
        stress(9 * ne), state(height) {
    require(nn >= 4 && ne >= 1, "Mesh must contain tetrahedra");
    for (auto v : {&grad, &vol, &coords, &force, &bc, &area, &invF, &q, &det, &stress, &state})
      v->UseDevice(true);
    fixed = 0;
    force = 0.0;
    bc = 0.0;
    area = 0.0;
    // Host edits must invalidate the device copies after device initialization.
    force.HostReadWrite();
    bc.HostReadWrite();
    area.HostReadWrite();
    double E = number(j.at("material").at("young_modulus")),
           nu = number(j.at("material").at("poisson_ratio"));
    require(E > 0 && nu > -1 && nu < 0.49,
            "Require E>0 and -1<nu<0.49 (no incompressible formulation)");
    mu = E / (2 * (1 + nu));
    lam = E * nu / ((1 + nu) * (1 - 2 * nu));
    Mesh mesh(3, nn, ne, 0, 3);
    for (int n = 0; n < nn; n++) {
      require(j["nodes"][n].size() == 3, "Node must have three coordinates");
      double p[3];
      for (int c = 0; c < 3; c++)
        coords[3 * n + c] = p[c] = number(j["nodes"][n][c]);
      mesh.AddVertex(p);
    }
    for (int e = 0; e < ne; e++) {
      const auto &nodes = job.elements[e].nodes;
      require(nodes.size() == 4, "Only four-node tetrahedra supported");
      int ids[4];
      std::set<int> s;
      for (int a = 0; a < 4; a++) {
        ids[a] = conn[4 * e + a] = index(nodes[a], nn);
        s.insert(ids[a]);
      }
      require(s.size() == 4, "Repeated element node");
      mesh.AddTet(ids);
    }
    mesh.FinalizeTetMesh(1, 0, true);
    // MFEM handles reference-to-physical shape gradients and orientation.
    H1_FECollection fec(1, 3);
    FiniteElementSpace fes(&mesh, &fec);
    for (int e = 0; e < ne; e++) {
      Array<int> ids;
      mesh.GetElementVertices(e, ids);
      for (int a = 0; a < 4; a++)
        conn[4 * e + a] = ids[a];
      auto *tr = mesh.GetElementTransformation(e);
      tr->SetIntPoint(&Geometries.GetCenter(Geometry::TETRAHEDRON));
      vol[e] = tr->Weight() / 6;
      require(std::isfinite(vol[e]) && vol[e] > 1e-18, "Degenerate tetrahedron");
      DenseMatrix ds(4, 3);
      fes.GetFE(e)->CalcPhysDShape(*tr, ds);
      for (int a = 0; a < 4; a++)
        for (int c = 0; c < 3; c++)
          grad[12 * e + 3 * a + c] = ds(a, c);
    }
    std::set<int> used;
    for (const auto &b : j.at("dirichlet")) {
      int n = index(b.at("node"), nn), c = index(b.at("component"), 3), i = 3 * n + c;
      require(used.insert(i).second, "Duplicate prescribed DOF");
      fixed[i] = 1;
      bc[i] = number(b.at("value"));
    }
    require(used.size() >= 3,
            "Insufficient constraints: prescribe at least three DOFs and remove rigid modes");
    if (j.contains("loads"))
      for (const auto &b : j["loads"]) {
        int n = index(b.at("node"), nn), c = index(b.at("component"), 3);
        force[3 * n + c] += number(b.at("value"));
      }
    if (j.contains("contact") && !surface_contact.enabled() &&
        j["contact"].value("type", "") != "deformable_small_sliding") {
      auto c = j["contact"];
      require(c.value("type", "") == "rigid_plane", "Only rigid_plane contact supported");
      require(c.at("normal").size() == 3, "Plane normal needs three components");
      double len = 0;
      for (int i = 0; i < 3; i++) {
        normal[i] = number(c["normal"][i]);
        len += normal[i] * normal[i];
      }
      require(len > 0, "Zero plane normal");
      len = sqrt(len);
      for (double &v : normal)
        v /= len;
      offset = number(c.at("offset"));
      penalty = number(c.at("penalty"));
      require(penalty > 0, "Penalty must be positive");
      std::set<int> seen;
      for (auto a : c.at("nodes")) {
        int n = index(a.at("node"), nn);
        require(seen.insert(n).second, "Duplicate contact node");
        area[n] = number(a.at("area"));
        require(area[n] > 0, "Contact nodal area must be positive");
      }
    }
    contact_pair.init(j, coords, nn);
  }
  void cache(const Vector &u) const {
    surface_contact.invalidate();
    state = u;
    const auto U = u.Read(), G = grad.Read();
    const auto C = conn.Read();
    auto B = invF.Write(), Q = q.Write(), D = det.Write(), S = stress.Write();
    double m = mu, l = lam;
    forall(ne, [=] MFEM_HOST_DEVICE(int e) {
      double f[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, b[9];
      for (int a = 0; a < 4; a++)
        for (int i = 0; i < 3; i++)
          for (int k = 0; k < 3; k++)
            f[3 * i + k] += U[3 * C[4 * e + a] + i] * G[12 * e + 3 * a + k];
      double d = inverse(f, b);
      D[e] = d;
      double qq = l * log(d > 1e-12 ? d : 1e-12) - m;
      Q[e] = qq;
      for (int i = 0; i < 3; i++)
        for (int k = 0; k < 3; k++) {
          B[9 * e + 3 * i + k] = b[3 * i + k];
          S[9 * e + 3 * i + k] = m * f[3 * i + k] + qq * b[3 * k + i];
        }
    });
  }
  double minJ() const {
    const double *d = det.HostRead();
    double v = d[0];
    for (int e = 1; e < ne; e++)
      v = std::min(v, d[e]);
    return v;
  }
  void residual(Vector &r, double load, bool constrain = true) const {
    r = 0.0;
    auto R = r.ReadWrite();
    const auto C = conn.Read(), F = fixed.Read();
    const auto G = grad.Read(), V = vol.Read(), S = stress.Read(), L = force.Read(),
               U = state.Read(), X = coords.Read(), A = area.Read();
    double nx = normal[0], ny = normal[1], nz = normal[2], o = offset, k = penalty;
    forall(ne, [=] MFEM_HOST_DEVICE(int e) {
      for (int a = 0; a < 4; a++)
        for (int i = 0; i < 3; i++) {
          double v = 0;
          for (int j = 0; j < 3; j++)
            v += S[9 * e + 3 * i + j] * G[12 * e + 3 * a + j];
          AtomicAdd(R[3 * C[4 * e + a] + i], V[e] * v);
        }
    });
    forall(nn, [=] MFEM_HOST_DEVICE(int n) {
      double norm[3] = {nx, ny, nz};
      double gap = (X[3 * n] + U[3 * n]) * nx + (X[3 * n + 1] + U[3 * n + 1]) * ny +
                   (X[3 * n + 2] + U[3 * n + 2]) * nz - o;
      for (int i = 0; i < 3; i++) {
        int d = 3 * n + i;
        R[d] += k * A[n] * (gap < 0 ? gap : 0) * norm[i] - load * L[d];

      }
    });
    contact_pair.add(r, state, 0, fixed);
    surface_contact.residual(coords, state, r);
    R = r.ReadWrite();
    if (constrain) forall(height, [=] MFEM_HOST_DEVICE(int d) { if (F[d]) R[d] = 0; });
  }
  void Mult(const Vector &x, Vector &y) const override {
    tangent_applied = true;
    y = 0.0;
    auto Y = y.ReadWrite();
    const auto Z = x.Read(), G = grad.Read(), V = vol.Read(), B = invF.Read(), Q = q.Read(),
               U = state.Read(), X = coords.Read(), A = area.Read();
    const auto C = conn.Read(), F = fixed.Read();
    double m = mu, l = lam, nx = normal[0], ny = normal[1], nz = normal[2], o = offset, k = penalty;
    forall(ne, [=] MFEM_HOST_DEVICE(int e) {
      double h[9] = {}, p[9] = {};
      const double *b = B + 9 * e;
      for (int a = 0; a < 4; a++)
        for (int i = 0; i < 3; i++) {
          int d = 3 * C[4 * e + a] + i;
          double z = F[d] ? 0 : Z[d];
          for (int j = 0; j < 3; j++)
            h[3 * i + j] += z * G[12 * e + 3 * a + j];
        }
      double t = 0;
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          t += b[3 * j + i] * h[3 * i + j];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
          double s = 0;
          for (int a = 0; a < 3; a++)
            for (int c = 0; c < 3; c++)
              s += b[3 * a + i] * h[3 * c + a] * b[3 * j + c];
          p[3 * i + j] = m * h[3 * i + j] + l * t * b[3 * j + i] - Q[e] * s;
        }
      for (int a = 0; a < 4; a++)
        for (int i = 0; i < 3; i++) {
          double v = 0;
          for (int j = 0; j < 3; j++)
            v += p[3 * i + j] * G[12 * e + 3 * a + j];
          AtomicAdd(Y[3 * C[4 * e + a] + i], V[e] * v);
        }
    });
    forall(nn, [=] MFEM_HOST_DEVICE(int n) {
      double norm[3] = {nx, ny, nz}, dot = 0, gap = -o;
      for (int i = 0; i < 3; i++) {
        int d = 3 * n + i;
        gap += (X[d] + U[d]) * norm[i];
        dot += (F[d] ? 0 : Z[d]) * norm[i];
      }
      for (int i = 0; i < 3; i++) {
        int d = 3 * n + i;
        Y[d] += gap < 0 ? k * A[n] * dot * norm[i] : 0;

      }
    });
    contact_pair.add(y, state, 1, fixed, &x);
    surface_contact.tangent(coords, state, x, fixed, y);
    Y = y.ReadWrite();
    forall(height, [=] MFEM_HOST_DEVICE(int d) { if (F[d]) Y[d] = Z[d]; });
  }
  void diagonal(Vector &d) const {
    d = 0.0;
    auto D = d.ReadWrite();
    const auto C = conn.Read(), F = fixed.Read();
    const auto G = grad.Read(), V = vol.Read(), B = invF.Read(), Q = q.Read(), X = coords.Read(),
               U = state.Read(), A = area.Read();
    double m = mu, l = lam, nx = normal[0], ny = normal[1], nz = normal[2], o = offset, k = penalty;
    forall(ne, [=] MFEM_HOST_DEVICE(int e) {
      for (int a = 0; a < 4; a++) {
        const double *g = G + 12 * e + 3 * a;
        double gg = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
        for (int i = 0; i < 3; i++) {
          double z = 0;
          for (int j = 0; j < 3; j++)
            z += B[9 * e + 3 * j + i] * g[j];
          AtomicAdd(D[3 * C[4 * e + a] + i], V[e] * (m * gg + (l - Q[e]) * z * z));
        }
      }
    });
    forall(nn, [=] MFEM_HOST_DEVICE(int n) {
      double norm[3] = {nx, ny, nz}, gap = -o;
      for (int i = 0; i < 3; i++)
        gap += (X[3 * n + i] + U[3 * n + i]) * norm[i];
      for (int i = 0; i < 3; i++) {
        int a = 3 * n + i;
        D[a] += gap < 0 ? k * A[n] * norm[i] * norm[i] : 0;

      }
    });
    contact_pair.add(d, state, 2, fixed);
    D = d.ReadWrite();
    forall(height, [=] MFEM_HOST_DEVICE(int a) { D[a] = F[a] ? 1 : (D[a] > 1e-20 ? D[a] : 1); });
  }
  void prescribe(Vector &u, double t) const {
    auto U = u.ReadWrite();
    const auto F = fixed.Read();
    const auto B = bc.Read();
    forall(height, [=] MFEM_HOST_DEVICE(int i) {
      if (F[i])
        U[i] = t * B[i];
    });
  }
};
struct Jacobi : Solver {
  Vector d;
  Jacobi(Solid &s) : Solver(s.Height()), d(s.Height()) {
    d.UseDevice(true);
    s.diagonal(d);
  }
  void SetOperator(const Operator &) override {}
  void Mult(const Vector &x, Vector &y) const override {
    const auto X = x.Read(), D = d.Read();
    auto Y = y.Write();
    forall(height, [=] MFEM_HOST_DEVICE(int i) { Y[i] = X[i] / D[i]; });
  }
};
static void write_result(const std::string &output, const json &result) {
  std::ofstream result_file(output);
  result_file << result.dump(2) << '\n';
  result_file.flush();
  require(bool(result_file), "Cannot write result file: " + output);
}

int main(int argc, char **argv) {
  json out;
  std::string output;
  int result_schema = 1;
  auto start = std::chrono::steady_clock::now();
  try {
    if (argc == 2 && std::string(argv[1]) == "--capabilities") {
#ifdef MFEM_USE_CUDA
      constexpr bool cuda_compiled = true;
      int device_count = 0;
      const auto discovery = cudaGetDeviceCount(&device_count);
      auto cuda_devices = json::array();
      if (discovery == cudaSuccess)
        for (int device = 0; device < device_count; ++device) {
          cudaDeviceProp properties{};
          if (cudaGetDeviceProperties(&properties, device) == cudaSuccess)
            cuda_devices.push_back(properties.major * 10 + properties.minor);
        }
      const char *cuda_status = cudaGetErrorName(discovery);
#else
      constexpr bool cuda_compiled = false;
      const auto cuda_devices = json::array();
      const char *cuda_status = "not_compiled";
#endif
#ifdef MFG_HIP_BASELINE
      constexpr bool hip_compiled = true;
#else
      constexpr bool hip_compiled = false;
#endif
      const auto hybrid_cuda_compiled = [cuda_compiled](job_reader::ElementType type) {
        return cuda_compiled && !job_reader::requires_assembled_cpu(type);
      };
      std::cout << json{{"schema_version", 1},
                        {"mfem_version", MFEM_VERSION_STRING},
                        {"cpu", true},
                        {"cuda_compiled", cuda_compiled},
                        {"cuda_device_architectures", cuda_devices},
                        {"cuda_discovery", cuda_status},
                        {"hip_tet4_baseline_compiled", hip_compiled},
                        {"elements", "tet4"},
                        {"tet10_cpu", true},
                        {"hex8_cpu", true},
                        {"hex27_cpu", true},
                        {"wedge6_cpu", true},
                        {"pyramid5_cpu", true},
                        {"mixed_linear_cpu", true},
                        {"wedge6_cuda_compiled", hybrid_cuda_compiled(job_reader::ElementType::wedge6)},
                        {"pyramid5_cuda_compiled", hybrid_cuda_compiled(job_reader::ElementType::pyramid5)},
                        {"mixed_linear_cuda_compiled", hybrid_cuda_compiled(job_reader::ElementType::mixed)},
                        {"tet10_cuda_compiled", cuda_compiled},
                        {"hex8_cuda_compiled", cuda_compiled},
                        {"hex27_cuda_compiled", cuda_compiled},
                        {"material", "compressible_neo_hookean"},
                        {"contact", "frictionless_rigid_plane"},
                        {"contact_types", {"rigid_plane", "deformable_small_sliding"}},
                        {"tet4_surface_pairs_cpu", true},
                        {"tet10_nonlinear_neo_hookean_cpu", true},
                        {"tet10_nonlinear_neo_hookean_cuda_bulk_compiled", cuda_compiled},
                        {"tet10_curved_normal_cuda_compiled", tet10_cuda_normal_compiled},
                        {"tet10_curved_coulomb_cuda_compiled", tet10_cuda_normal_compiled},
                        {"tet10_curved_contact_cpu", true},
                        {"tet4_surface_pairs_cuda_coulomb_compiled", Tet4SurfaceContact::cuda_batch_compiled}}
                       .dump(2)
                << std::endl;
      return 0;
    }
    const bool check_restart = argc > 1 && std::string(argv[1]) == "--check-restart";
    require(check_restart ? argc == 4 : argc == 3 || argc == 5 || argc == 7,
            "Usage: mfem-solid job.json result.json [--checkpoint path] [--restart path] | "
            "--check-restart job.json checkpoint.json | --capabilities");
    const std::string input_path = check_restart ? argv[2] : argv[1];
    std::filesystem::path checkpoint_path, restart_path;
    if (!check_restart) {
      for (int i = 3; i < argc; i += 2) {
        const std::string option = argv[i];
        require(*argv[i + 1] != '\0', "Checkpoint and restart paths must be nonempty");
        if (option == "--checkpoint" && checkpoint_path.empty())
          checkpoint_path = argv[i + 1];
        else if (option == "--restart" && restart_path.empty())
          restart_path = argv[i + 1];
        else
          throw std::runtime_error("Unknown or repeated checkpoint option: " + option);
      }
      const auto canonical = [](const std::filesystem::path &path) {
        return std::filesystem::weakly_canonical(std::filesystem::absolute(path));
      };
      for (const auto &path : {checkpoint_path, restart_path}) {
        if (path.empty())
          continue;
        const auto target = canonical(path);
        require(target != canonical(input_path) && target != canonical(argv[2]),
                "Checkpoint or restart path must differ from the input and result paths");
      }
      output = argv[2];
    }
    std::ifstream f(input_path);
    require(bool(f), "Cannot open input job");
    json input;
    f >> input;
    if (input.contains("schema_version") && input.at("schema_version") == 2)
      result_schema = 2;
    const auto job = job_reader::read(std::move(input));
    const auto &j = job.input;
    std::string backend = j.value("device", "cpu");
    require(backend == "cpu" || backend == "cuda" || backend == "hip", "Device must be cpu, cuda or hip");
    const bool hip = backend == "hip";
    if (hip) {
#ifdef MFG_HIP_BASELINE
      require(job.element_type == job_reader::ElementType::tet4 && !job.surface_contact &&
                  checkpoint_path.empty() && restart_path.empty() && !check_restart &&
                  !j.contains("load_steps") && !j.value("solver", json::object()).contains("adaptive"),
              "HIP baseline supports fixed-step Tet4 with rigid-plane or small-sliding contact");
      int count = 0;
      const auto status = hipGetDeviceCount(&count);
      require(status == hipSuccess && count > 0,
              std::string("HIP requested but no usable HIP device/driver was found. ") +
                  hipGetErrorString(status) + ", visible devices=" + std::to_string(count));
#else
      throw std::runtime_error("This executable was built without HIP; use cpu or rebuild");
#endif
    }
    const bool nonlinear_tet10 = job_reader::nonlinear_neo_hookean(job);
    if (j.contains("thermal_expansion"))
      require(job.element_type == job_reader::ElementType::tet10 && !nonlinear_tet10 &&
                  backend == "cpu",
              "thermal_expansion requires a linear Tet10 CPU job");
    if (!checkpoint_path.empty() || !restart_path.empty() || check_restart)
      require(job.element_type == job_reader::ElementType::tet4 || nonlinear_tet10,
              "Checkpoints require the nonlinear Tet4 solver (schema_version 1)");
    if (check_restart) {
      const auto increments = load_steps::schedule(j, j.value("solver", json::object()));
      auto metadata = checkpoint::validate(argv[3], checkpoint::Fingerprint(j), increments);
      if (metadata.at("checkpoint_version") == checkpoint::snapshot_version) {
        if (nonlinear_tet10)
          tet10::neo_hookean::restart_values(job, metadata, increments);
        else {
          checkpoint::validate_state(metadata, 3 * j.at("nodes").size(), increments, j.contains("load_steps"));
          tet4_friction::restore_checkpoint(metadata, job.surface_contact);
        }
        metadata.erase("displacement");
        metadata.erase("history");
        metadata.erase("accepted_subincrements");
        metadata.erase("contact_friction");
      }
      metadata["status"] = "compatible";
      std::cout << metadata.dump(2) << std::endl;
      return 0;
    }
    if (job.element_type != job_reader::ElementType::tet4 && !nonlinear_tet10)
      require(!j.contains("load_steps"), "load_steps requires the nonlinear Tet4 solver (schema_version 1)");
    if (job_reader::requires_assembled_cpu(job.element_type))
      require(backend == "cpu", job_reader::cpu_only_hybrid_message);
#ifndef MFEM_USE_CUDA
    require(backend != "cuda", "This executable was built without CUDA; use cpu or rebuild");
#endif
    const bool cuda = backend == "cuda";
    if (cuda && job.surface_contact && job.element_type == job_reader::ElementType::tet4)
      require(Tet4SurfaceContact::cuda_batch_compiled, "Tet4 CUDA surface pairs require the CUDA batch build");
    if (cuda && nonlinear_tet10 && job.surface_contact) {
      require(tet10_cuda_normal_compiled, "Tet10 CUDA surface pairs require the CUDA normal contact build");
      tet10::curved_contact::validate_cuda_normal(*job.surface_contact);
    }
#ifdef MFEM_USE_CUDA
    if (cuda) {
      int count = 0;
      auto code = cudaGetDeviceCount(&count);
      require(code == cudaSuccess && count > 0,
              "CUDA requested but no usable CUDA device/driver was found");
    }
#endif
    Device device(backend.c_str());
    require(!cuda || Device::Allows(Backend::CUDA), "Native CUDA backend was not enabled");
    require(hip == Device::Allows(Backend::HIP), "MFEM HIP configuration differs from the requested backend");
    if (job.element_type != job_reader::ElementType::tet4) {
      signal(SIGTERM, interrupt);
      signal(SIGINT, interrupt);
      if (nonlinear_tet10) {
        std::unique_ptr<tet10::curved_contact::NormalAssembly> normal;
        std::unique_ptr<tet10::curved_contact::CoulombAssembly> coulomb;
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
        if (cuda && job.surface_contact)
          normal = std::make_unique<tet10::curved_contact::CudaNormalAssembly>(
              *job.surface_contact, tet10::dof_count(job) / 3);
        if (cuda && tet10::curved_contact::friction_enabled(job.surface_contact))
          coulomb = std::make_unique<tet10::curved_contact::CudaCoulombAssembly>();
#endif
        out = tet10::neo_hookean::solve_nonlinear(job, cancelled, checkpoint_path, restart_path,
                                                 cuda, normal.get(), coulomb.get());
      } else
        out = tet10::solve(job, cancelled, backend == "cuda", input_path);
      out["wall_seconds"] =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
      write_result(output, out);
      return 0;
    }
    device.Print();
    signal(SIGTERM, interrupt);
    signal(SIGINT, interrupt);
    Solid s(j, job, cuda);
    auto settings = j.value("solver", json::object());
    const auto method = linear_solve::parse_method(
        settings.value("linear_method", s.surface_contact.enabled() ? "gmres" : "cg"));
    require(!s.surface_contact.enabled() || method == linear_solve::Method::gmres,
            "surface_pairs contact requires solver.linear_method gmres");
    const bool use_jacobi = method == linear_solve::Method::cg;
    int maxit = settings.value("max_newton", 30),
        maxlin = settings.value("max_linear", 1000);
    double rtol = settings.value("relative_tolerance", 1e-8),
           atol = settings.value("absolute_tolerance", 1e-9);
    require(maxit > 0 && maxlin > 0 && rtol > 0 && rtol < 1 && atol > 0,
            "Invalid solver settings");
    struct CorrectionTolerances {
      double displacement_mm, work_N_mm;
    };
    std::optional<CorrectionTolerances> correction_tolerances;
    if (settings.contains("convergence")) {
      const auto &criteria = settings.at("convergence");
      require(criteria.is_object(), "solver.convergence must be an object");
      correction_tolerances = CorrectionTolerances{number(criteria.at("displacement_tolerance_mm")),
                                                   number(criteria.at("energy_tolerance_N_mm"))};
      require(correction_tolerances->displacement_mm > 0 && correction_tolerances->work_N_mm > 0,
              "Displacement and energy convergence tolerances must be positive");
    }
    const auto cutback_setting = settings.value("max_cutbacks", json(0));
    require(job_reader::is_nonnegative_integer(cutback_setting) &&
                cutback_setting.get<std::uint64_t>() <= std::numeric_limits<int>::max(),
            "solver.max_cutbacks must be a nonnegative integer in range");
    const int max_cutbacks = cutback_setting.get<int>();
    std::optional<nonlinear::IncrementBounds> bounds;
    if (settings.contains("adaptive")) {
      const auto &adaptive = settings.at("adaptive");
      require(adaptive.is_object(), "solver.adaptive must be an object");
      bounds = nonlinear::IncrementBounds{number(adaptive.at("min_increment")),
                                          number(adaptive.at("max_increment")),
                                          number(adaptive.at("growth_factor"))};
      require(bounds->minimum > 0 && bounds->minimum <= bounds->maximum && bounds->maximum <= 1 &&
                  bounds->growth >= 1,
              "solver.adaptive requires 0 < min_increment <= max_increment <= 1 and growth_factor >= 1");
    }
    const bool use_subincrements = max_cutbacks || bounds.has_value();
    std::vector<load_steps::Curve> curves;
    const auto schedule = load_steps::schedule(j, settings, use_subincrements ? &curves : nullptr);
    std::optional<checkpoint::Fingerprint> fingerprint;
    if (!checkpoint_path.empty() || !restart_path.empty())
      fingerprint.emplace(j);
    const int steps = static_cast<int>(schedule.size());
    const bool explicit_steps = j.contains("load_steps");
    nonlinear::IncrementState state(s.Height());
    Vector r(s.Height()), du(s.Height()), candidate(s.Height()), rr(s.Height());
    for (auto v : {&r, &du, &candidate, &rr})
      v->UseDevice(true);
    json hist = json::array();
    bool krylov_ran = false;
    if (!restart_path.empty()) {
      auto restored = checkpoint::validate(restart_path, *fingerprint, schedule);
      const auto values = checkpoint::validate_state(restored, s.Height(), schedule, explicit_steps);
      const double factor = restored.at("load_factor").get<double>();
      const auto *fixed = s.fixed.HostRead();
      const auto *bc = s.bc.HostRead();
      for (int i = 0; i < s.Height(); ++i)
        require(!fixed[i] || values[i] == factor * bc[i],
                "Checkpoint displacement does not satisfy prescribed DOFs");
      state.restore(restored.at("accepted_increments").get<int>(), factor, values);
      s.surface_contact.restore_checkpoint(restored);
      s.cache(state.displacement());
      require(s.minJ() > 1e-8, "Checkpoint displacement inverted an element");
      if (s.contact_pair.count)
        s.contact_pair.diagnostics(state.displacement(), s.coords);
      hist = std::move(restored.at("history"));
    }
    const auto *constrained = s.fixed.HostRead();
    const auto contact_start = force_contact::prepare(
        job, s.force, [&](int dof) { return constrained[dof] != 0; });
    while (state.accepted_increments() < steps) {
      const int step = state.accepted_increments() + 1;
      const auto &increment = schedule[step - 1];
      const double factor = increment.factor;
      const auto emit_increment = [&](const char *name, double fraction, double trial_factor,
                                      const std::exception *error = nullptr) {
        json event = {{"event", name}, {"step", step}, {"steps", steps},
                      {"step_fraction", fraction}, {"trial_load_factor", trial_factor},
                      {"accepted_increments", state.accepted_increments()},
                      {"accepted_load_factor", state.load_factor()}};
        if (error) {
          const auto *failure = dynamic_cast<const nonlinear::NewtonFailure *>(error);
          event["reason"] = failure ? nonlinear::name(failure->kind) : cancelled ? "cancelled" : "solve_failure";
          event["message"] = error->what();
        }
        std::cout << event.dump() << std::endl;
      };
      json increment_history = json::array();
      Tet4SurfaceContact::Increment contact_increment(s.surface_contact);
      state.advance(s, factor, [&](Vector &u) {
        using nonlinear::NewtonFailure;
        using nonlinear::NewtonFailureKind;
        const auto solve_attempt = [&](double fraction, double trial_factor) {
          require(std::isfinite(trial_factor), "Interpolated cutback factor is out of range");
          increment_history.clear();
          require(!cancelled, "Cancelled");
          s.prescribe(u, trial_factor);
          const auto seeds = contact_start.predict(trial_factor, u);
          s.cache(u);
          if (!(s.minJ() > 1e-8))
            throw NewtonFailure(NewtonFailureKind::geometry,
                                "Prescribed increment inverted an element; increase steps");
          s.residual(r, trial_factor);
          double initial = r.Norml2(), tol = atol + rtol * initial;
          const auto solve_correction = [&](double linear_absolute_tolerance) {
            std::optional<Jacobi> pre;
            auto solver = linear_solve::make_solver(method);
            force_contact::Correction correction_action(s, contact_start);
            solver->SetOperator(correction_action);
            if (use_jacobi)
              solver->SetPreconditioner(pre.emplace(s));
            constexpr double linear_relative_tolerance = 1e-9;
            solver->SetRelTol(linear_relative_tolerance);
            solver->SetAbsTol(linear_absolute_tolerance);
            solver->SetMaxIter(maxlin);
            solver->SetPrintLevel(-1);
            du = 0.0;
            r.Neg();
            solver->Mult(r, du);
            krylov_ran = true;
            r.Neg();
            bool converged = solver->GetConverged();
            if (converged && !use_jacobi) {
              // Check the true residual of A du = -r after the Krylov recurrence.
              correction_action.Mult(du, rr);
              rr += r;
              const double threshold =
                  std::max(linear_absolute_tolerance, linear_relative_tolerance * r.Norml2());
              converged = rr.Norml2() <= threshold;
            }
            if (!converged)
              throw NewtonFailure(NewtonFailureKind::linear_solve,
                                  "Linear solve failed; check rigid modes, mesh, penalty or use smaller increments" +
                                      contact_start.guidance());
          };
          bool done = false;
          for (int it = 0; it <= maxit; it++) {
            require(!cancelled, "Cancelled");
            double norm = r.Norml2();
            json h = {{"step", step},
                      {"steps", steps},
                      {"iteration", it},
                      {"residual_N", norm},
                      {"min_J", s.minJ()}};
            if (it == 0 && !seeds.empty())
              h["contact_predictor"] = seeds;
            if (explicit_steps) {
              h["load_step"] = increment.load_step;
              h["increment"] = increment.increment;
              h["step_fraction"] = fraction;
              h["load_factor"] = trial_factor;
            }
            const bool force_met = std::isfinite(norm) && norm <= tol;
            const bool check_correction = correction_tolerances && force_met;
            bool correction_met = true;
            if (correction_tolerances) {
              h["convergence"] = {{"force_met", force_met}, {"force_tolerance_N", tol}};
              if (check_correction) {
                if (norm == 0)
                  du = 0.0;
                else
                  solve_correction(0.0);
                const double displacement = du.Norml2();
                const double work = std::abs(r * du);
                if (!std::isfinite(displacement) || !std::isfinite(work))
                  throw NewtonFailure(NewtonFailureKind::residual, "Non-finite Newton correction or work");
                const bool displacement_met = displacement <= correction_tolerances->displacement_mm;
                const bool work_met = work <= correction_tolerances->work_N_mm;
                correction_met = displacement_met && work_met;
                auto &checks = h["convergence"];
                checks["displacement_mm"] = displacement;
                checks["displacement_met"] = displacement_met;
                checks["energy_N_mm"] = work;
                checks["energy_met"] = work_met;
              }
            }
            if (s.surface_contact.enabled() && force_met && correction_met)
              h["contact_interfaces"] = s.surface_contact.interfaces(s.coords, s.state);
            if (!use_subincrements)
              std::cout << h.dump() << std::endl;
            increment_history.push_back(std::move(h));
            if (!std::isfinite(norm))
              throw NewtonFailure(NewtonFailureKind::residual, "Non-finite residual");
            if (force_met && correction_met) {
              done = true;
              break;
            }
            if (it == maxit) {
              if (check_correction)
                throw NewtonFailure(NewtonFailureKind::iteration_limit,
                                    "Newton iteration limit reached; displacement or energy convergence failed");
              break;
            }
            if (!check_correction)
              solve_correction(1e-13);
            bool accepted = false;
            double alpha = 1;
            for (int ls = 0; ls < 24; ls++, alpha *= 0.5) {
              add(u, alpha, du, candidate);
              s.cache(candidate);
              if (s.minJ() <= 1e-8)
                continue;
              s.residual(rr, trial_factor);
              if (rr.Norml2() <= (1 - 1e-4 * alpha) * norm) {
                u = candidate;
                r = rr;
                accepted = true;
                break;
              }
            }
            if (!accepted)
              throw NewtonFailure(NewtonFailureKind::line_search,
                                  "Newton line search failed; reduce load increment or check constraints");
          }
          if (!done)
            throw NewtonFailure(NewtonFailureKind::iteration_limit,
                                "Newton iteration limit reached; results not accepted");
          if (s.contact_pair.count) s.contact_pair.diagnostics(u, s.coords);
          require(!cancelled, "Cancelled");
          s.surface_contact.accept_subincrement(s.coords, u);
        };
        const auto attempt = [&](double fraction) {
          const double trial_factor = fraction == increment.fraction
                                          ? factor
                                          : load_steps::factor_at(curves[increment.load_step - 1], fraction);
          try {
            solve_attempt(fraction, trial_factor);
          } catch (const std::exception &error) {
            emit_increment("increment_rejected", fraction, trial_factor, &error);
            throw;
          }
        };
        if (use_subincrements) {
          const double start = increment.increment == 1 ? 0.0 : schedule[step - 2].fraction;
          const auto report = [&](NewtonFailureKind kind, double from, double target, double retry) {
            if (s.surface_contact.enabled())
              s.cache(u);
            std::cout << "Newton cutback at increment " << step << " (" << nonlinear::name(kind)
                      << "): fraction " << from << " -> " << target << ", retry " << retry
                      << " (factor " << load_steps::factor_at(curves[increment.load_step - 1], retry)
                      << ")" << std::endl;
          };
          if (bounds) {
            const auto accepted = [&](double from, double target) {
              std::cout << "Adaptive subincrement at increment " << step << ": fraction "
                        << from << " -> " << target << ", size " << target - from << std::endl;
            };
            nonlinear::solve_bounded_interval(u, start, increment.fraction, max_cutbacks, *bounds,
                                              attempt, report, accepted);
          } else {
            nonlinear::solve_interval(u, start, increment.fraction, max_cutbacks, attempt, report);
          }
          for (const auto &event : increment_history)
            std::cout << event.dump() << std::endl;
        } else {
          attempt(increment.fraction);
        }
        if (cancelled) {
          const std::runtime_error error("Cancelled");
          emit_increment("increment_rejected", increment.fraction, factor, &error);
          throw error;
        }
      });
      contact_increment.accept();
      hist.insert(hist.end(), increment_history.begin(), increment_history.end());
      if (!checkpoint_path.empty()) {
        auto snapshot = fingerprint->metadata(state.accepted_increments(), state.load_factor());
        const auto *values = state.displacement().HostRead();
        snapshot["displacement"] = std::vector<mfem::real_t>(values, values + s.Height());
        snapshot["history"] = hist;
        if (s.surface_contact.friction_enabled())
          snapshot["contact_friction"] = s.surface_contact.checkpoint_state();
        checkpoint::write(checkpoint_path, snapshot);
      }
      emit_increment("increment_accepted", increment.fraction, factor);
    }
    const Vector &u = state.displacement();
    const double final_factor = state.load_factor();
    s.cache(u);
    s.residual(r, final_factor, false);
#ifdef MFG_HIP_BASELINE
    if (hip)
      verify_hip_action(r, "residual");
#endif
    const double *U = u.HostRead(), *R = r.HostRead(), *A = s.area.HostRead(),
                 *X = s.coords.HostRead();
    const int *F = s.fixed.HostRead();
    json disp = json::array(), reactions = json::array();
    double cf[3] = {}, rf[3] = {}, lf[3] = {}, penetration = 0;
    for (int n = 0; n < s.nn; n++) {
      disp.push_back({U[3 * n], U[3 * n + 1], U[3 * n + 2]});
      double gap = -s.offset;
      for (int c = 0; c < 3; c++)
        gap += (X[3 * n + c] + U[3 * n + c]) * s.normal[c];
      if (A[n] > 0) {
        penetration = std::max(penetration, std::max(0., -gap));
        for (int c = 0; c < 3; c++)
          cf[c] += -s.penalty * A[n] * std::min(0., gap) * s.normal[c];
      }
      for (int c = 0; c < 3; c++) {
        int i = 3 * n + c;
        lf[c] += final_factor * s.force[i];
        if (F[i]) {
          rf[c] += R[i];
          reactions.push_back({{"node", n}, {"component", c}, {"value", R[i]}});
        }
      }
    }
    out = {{"schema_version", 1},
           {"status", "converged"},
           {"units", "mm_N_MPa"},
           {"device", backend},
           {"nodes", s.nn},
           {"elements", s.ne},
           {"displacement", disp},
           {"reactions", reactions},
           {"support_reaction_N", {rf[0], rf[1], rf[2]}},
           {"contact_force_N", {cf[0], cf[1], cf[2]}},
           {"applied_force_N", {lf[0], lf[1], lf[2]}},
           {"max_penetration_mm", penetration},
           {"min_J", s.minJ()},
           {"history", hist}};
    if (s.contact_pair.count) {
      auto contact = s.contact_pair.diagnostics(u, s.coords);
      out["deformable_contact"] = contact;
      out["contact_force_N"] = contact["slave_force_N"];
      out["contact_master_force_N"] = contact["master_force_N"];
      out["max_penetration_mm"] = contact["max_penetration_mm"];
      out["contact_type"] = "deformable_small_sliding";
    }
    if (s.surface_contact.enabled()) {
      out["contact_type"] = "surface_pairs";
      const auto &interfaces = s.surface_contact.interfaces(s.coords, s.state);
      out["contact_interfaces"] = interfaces;
      for (const auto &entry : interfaces) {
        penetration = std::max(penetration, entry.at("max_penetration_mm").get<double>());
        for (int d = 0; d < 3; ++d)
          cf[d] += entry.at("slave_force_N")[d].get<double>();
      }
      out["max_penetration_mm"] = penetration;
      out["contact_force_N"] = {cf[0], cf[1], cf[2]};
      out["contact_master_force_N"] = {-cf[0], -cf[1], -cf[2]};
    }
    // Cauchy stress is postprocessed on CPU; equilibrium kernels remain on the selected device.
    json element_stress = json::array(), nodal_stress = json::array();
    std::vector<double> nodal(6 * s.nn, 0.0), weights(s.nn, 0.0);
    const double *P = s.stress.HostRead(), *G = s.grad.HostRead(), *V = s.vol.HostRead(),
                 *J = s.det.HostRead();
    const int *C = s.conn.HostRead();
    for (int e = 0; e < s.ne; e++) {
      double f[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, sig[9] = {};
      for (int a = 0; a < 4; a++)
        for (int i = 0; i < 3; i++)
          for (int k = 0; k < 3; k++)
            f[3 * i + k] += U[3 * C[4 * e + a] + i] * G[12 * e + 3 * a + k];
      for (int i = 0; i < 3; i++)
        for (int k = 0; k < 3; k++)
          for (int a = 0; a < 3; a++)
            sig[3 * i + k] += P[9 * e + 3 * i + a] * f[3 * k + a] / J[e];
      double six[6] = {sig[0], sig[4], sig[8], sig[1], sig[2], sig[5]};
      element_stress.push_back({six[0], six[1], six[2], six[3], six[4], six[5]});
      for (int a = 0; a < 4; a++) {
        int n = C[4 * e + a];
        weights[n] += V[e];
        for (int k = 0; k < 6; k++)
          nodal[6 * n + k] += V[e] * six[k];
      }
    }
    for (int n = 0; n < s.nn; n++) {
      require(weights[n] > 0, "Mesh contains unused nodes");
      json row = json::array();
      for (int k = 0; k < 6; k++)
        row.push_back(nodal[6 * n + k] / weights[n]);
      nodal_stress.push_back(row);
    }
    out["element_cauchy_stress_MPa"] = element_stress;
    out["nodal_cauchy_stress_MPa"] = nodal_stress;
#ifdef MFG_HIP_BASELINE
    if (hip) {
      int selected = 0;
      hipDeviceProp_t properties{};
      require(hipGetDevice(&selected) == hipSuccess &&
                  hipGetDeviceProperties(&properties, selected) == hipSuccess,
              "Could not read the selected HIP device");
      out["hip_baseline"] = {{"device_name", properties.name},
                             {"architecture", properties.gcnArchName},
                             {"residual_device_verified", true},
                             {"tangent_device_verified", false},
                             {"krylov_vectors", krylov_ran ? "hip" : "not_run"},
                             {"contact_action", s.penalty > 0. || s.contact_pair.count ? "hip" : "not_run"},
                             {"control_and_result_recovery", "cpu"}};
    }
#endif
    if (settings.value("verify_tangent", false)) {
      Vector v(s.Height()), kv(s.Height()), up(s.Height()), um(s.Height()), rp(s.Height()),
          rm(s.Height());
      for (auto a : {&v, &kv, &up, &um, &rp, &rm})
        a->UseDevice(true);
      for (int i = 0; i < s.Height(); i++)
        v[i] = F[i] ? 0 : sin(double(i + 1));
      s.Mult(v, kv);
#ifdef MFG_HIP_BASELINE
      if (hip) {
        verify_hip_action(kv, "tangent");
        out["hip_baseline"]["tangent_device_verified"] = true;
      }
#endif
      double eps = 1e-7;
      add(u, eps, v, up);
      add(u, -eps, v, um);
      s.cache(up);
      s.residual(rp, final_factor);
      s.cache(um);
      s.residual(rm, final_factor);
      rp -= rm;
      rp /= 2 * eps;
      rp -= kv;
      out["tangent_relative_error"] = rp.Norml2() / std::max(kv.Norml2(), 1e-20);
      s.cache(u);
    }
    if (s.surface_contact.enabled() && (cuda || s.surface_contact.friction_enabled())) {
      auto stages = s.surface_contact.stage_backends();
      stages["bulk_residual"] = backend;
      stages["bulk_tangent"] = s.tangent_applied ? backend : "not_run";
      stages["krylov_vectors"] = krylov_ran ? backend : "not_run";
      stages["krylov_control"] = krylov_ran ? "cpu" : "not_run";
      stages["newton_control"] = "cpu";
      out["stage_backends"] = std::move(stages);
      out["contact_cuda_batches"] = s.surface_contact.cuda_batches();
    }
    out["wall_seconds"] =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    write_result(output, out);
    return 0;
  } catch (const std::exception &e) {
    out = {
        {"schema_version", result_schema}, {"status", cancelled ? "cancelled" : "failed"}, {"error", e.what()}};
    if (!output.empty())
      std::ofstream(output) << out.dump(2) << '\n';
    std::cerr << out.dump() << std::endl;
    return 2;
  }
}
