// SPDX-License-Identifier: MIT
#include <chrono>
#include <csignal>
#include <fstream>
#include <mfem.hpp>
#include <general/forall.hpp>
#include <nlohmann/json.hpp>
#include <set>
using namespace mfem;
using json = nlohmann::json;
static volatile std::sig_atomic_t cancelled = 0.0;
static void interrupt(int) { cancelled = 1; }
static void require(bool ok, const std::string &s) {
  if (!ok)
    throw std::runtime_error(s);
}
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
struct Solid : Operator {
  int ne, nn;
  double mu, lam;
  Array<int> conn, fixed;
  Vector grad, vol, coords, force, bc, area;
  mutable Vector invF, q, det, stress;
  double normal[3] = {0, 0, 1}, offset = 0, penalty = 0.0;
  mutable Vector state;
  Solid(const json &j)
      : Operator(3 * int(j.at("nodes").size())), ne(j.at("elements").size()),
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
      require(j["elements"][e].size() == 4, "Only four-node tetrahedra supported");
      int ids[4];
      std::set<int> s;
      for (int a = 0; a < 4; a++) {
        ids[a] = conn[4 * e + a] = index(j["elements"][e][a], nn);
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
    if (j.contains("contact")) {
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
  }
  void cache(const Vector &u) const {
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
        if (constrain && F[d])
          R[d] = 0;
      }
    });
  }
  void Mult(const Vector &x, Vector &y) const override {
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
        if (F[d])
          Y[d] = Z[d];
      }
    });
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
        D[a] = F[a] ? 1 : (D[a] > 1e-20 ? D[a] : 1);
      }
    });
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
int main(int argc, char **argv) {
  json out;
  std::string output;
  auto start = std::chrono::steady_clock::now();
  try {
    if (argc == 2 && std::string(argv[1]) == "--capabilities") {
      std::cout << json{{"schema_version", 1},
                        {"mfem_version", MFEM_VERSION_STRING},
                        {"cpu", true},
                        {"cuda_compiled",
#ifdef MFEM_USE_CUDA
                         true
#else
                         false
#endif
                        },
                        {"elements", "tet4"},
                        {"material", "compressible_neo_hookean"},
                        {"contact", "frictionless_rigid_plane"}}
                       .dump(2)
                << std::endl;
      return 0;
    }
    require(argc == 3, "Usage: mfem-solid job.json result.json | --capabilities");
    output = argv[2];
    std::ifstream f(argv[1]);
    require(bool(f), "Cannot open input job");
    json j;
    f >> j;
    require(j.at("schema_version") == 1, "Unsupported schema_version");
    require(j.at("units") == "mm_N_MPa", "Units must be mm_N_MPa");
    std::string backend = j.value("device", "cpu");
    require(backend == "cpu" || backend == "cuda", "Device must be cpu or cuda");
#ifndef MFEM_USE_CUDA
    require(backend != "cuda", "This executable was built without CUDA; use cpu or rebuild");
#endif
#ifdef MFEM_USE_CUDA
    if (backend == "cuda") {
      int count = 0;
      auto code = cudaGetDeviceCount(&count);
      require(code == cudaSuccess && count > 0,
              "CUDA requested but no usable CUDA device/driver was found");
    }
#endif
    Device device(backend.c_str());
    device.Print();
    signal(SIGTERM, interrupt);
    signal(SIGINT, interrupt);
    Solid s(j);
    auto settings = j.value("solver", json::object());
    int steps = settings.value("steps", 10), maxit = settings.value("max_newton", 30),
        maxlin = settings.value("max_linear", 1000);
    double rtol = settings.value("relative_tolerance", 1e-8),
           atol = settings.value("absolute_tolerance", 1e-9);
    require(steps > 0 && steps <= 10000 && maxit > 0 && maxlin > 0 && rtol > 0 && rtol < 1 &&
                atol > 0,
            "Invalid solver settings");
    Vector u(s.Height()), r(s.Height()), du(s.Height()), trial(s.Height()), rr(s.Height());
    for (auto v : {&u, &r, &du, &trial, &rr})
      v->UseDevice(true);
    u = 0.0;
    json hist = json::array();
    for (int step = 1; step <= steps; step++) {
      double t = double(step) / steps;
      s.prescribe(u, t);
      s.cache(u);
      require(s.minJ() > 1e-8, "Prescribed increment inverted an element; increase steps");
      s.residual(r, t);
      double initial = r.Norml2(), tol = atol + rtol * initial;
      bool done = false;
      for (int it = 0; it <= maxit; it++) {
        require(!cancelled, "Cancelled");
        double norm = r.Norml2();
        json h = {{"step", step},
                  {"steps", steps},
                  {"iteration", it},
                  {"residual_N", norm},
                  {"min_J", s.minJ()}};
        hist.push_back(h);
        std::cout << h.dump() << std::endl;
        require(std::isfinite(norm), "Non-finite residual");
        if (norm <= tol) {
          done = true;
          break;
        }
        if (it == maxit)
          break;
        Jacobi pre(s);
        CGSolver cg;
        cg.SetOperator(s);
        cg.SetPreconditioner(pre);
        cg.SetRelTol(1e-9);
        cg.SetAbsTol(1e-13);
        cg.SetMaxIter(maxlin);
        cg.SetPrintLevel(-1);
        du = 0.0;
        r.Neg();
        cg.Mult(r, du);
        r.Neg();
        require(cg.GetConverged(),
                "Linear solve failed; check rigid modes, mesh, penalty or use smaller increments");
        bool accepted = false;
        double alpha = 1;
        for (int ls = 0; ls < 24; ls++, alpha *= 0.5) {
          add(u, alpha, du, trial);
          s.cache(trial);
          if (s.minJ() <= 1e-8)
            continue;
          s.residual(rr, t);
          if (rr.Norml2() <= (1 - 1e-4 * alpha) * norm) {
            u = trial;
            r = rr;
            accepted = true;
            break;
          }
        }
        require(accepted, "Newton line search failed; reduce load increment or check constraints");
      }
      require(done, "Newton iteration limit reached; results not accepted");
    }
    s.cache(u);
    s.residual(r, 1, false);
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
        lf[c] += s.force[i];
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
    if (settings.value("verify_tangent", false)) {
      Vector v(s.Height()), kv(s.Height()), up(s.Height()), um(s.Height()), rp(s.Height()),
          rm(s.Height());
      for (auto a : {&v, &kv, &up, &um, &rp, &rm})
        a->UseDevice(true);
      for (int i = 0; i < s.Height(); i++)
        v[i] = F[i] ? 0 : sin(double(i + 1));
      s.Mult(v, kv);
      double eps = 1e-7;
      add(u, eps, v, up);
      add(u, -eps, v, um);
      s.cache(up);
      s.residual(rp, 1);
      s.cache(um);
      s.residual(rm, 1);
      rp -= rm;
      rp /= 2 * eps;
      rp -= kv;
      out["tangent_relative_error"] = rp.Norml2() / std::max(kv.Norml2(), 1e-20);
      s.cache(u);
    }
    out["wall_seconds"] =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::ofstream result_file(output);
    result_file << out.dump(2) << '\n';
    result_file.flush();
    require(bool(result_file), "Cannot write result file: " + output);
    return 0;
  } catch (const std::exception &e) {
    out = {
        {"schema_version", 1}, {"status", cancelled ? "cancelled" : "failed"}, {"error", e.what()}};
    if (!output.empty())
      std::ofstream(output) << out.dump(2) << '\n';
    std::cerr << out.dump() << std::endl;
    return 2;
  }
}
