// SPDX-License-Identifier: MIT
#include "contact_curved_penalty.hpp"
#include "contact_normal_cuda.cuh"

#include <iomanip>
#include <iostream>

namespace {
namespace gpu = contact_search::device;
using Positions = std::vector<contact_search::Position>;
using Dofs = std::array<double, 2>;

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

void cuda_check(cudaError_t status, const char *operation) {
  if (status != cudaSuccess)
    throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

template <class T> struct Buffer {
  T *data = nullptr;
  explicit Buffer(std::size_t size) { cuda_check(cudaMalloc(&data, size * sizeof(T)), "allocate"); }
  Buffer(const Buffer &) = delete;
  Buffer &operator=(const Buffer &) = delete;
  ~Buffer() { cudaFree(data); }
  void upload(const std::vector<T> &v) {
    cuda_check(cudaMemcpy(data, v.data(), v.size() * sizeof(T), cudaMemcpyHostToDevice), "upload");
  }
  void download(T *v, std::size_t n) const {
    cuda_check(cudaMemcpy(v, data, n * sizeof(T), cudaMemcpyDeviceToHost), "download");
  }
  void clear(std::size_t size) { cuda_check(cudaMemset(data, 0, size * sizeof(T)), "clear"); }
};

std::vector<gpu::Point> pack(const Positions &positions) {
  std::vector<gpu::Point> result;
  for (const auto &p : positions)
    result.push_back({{p[0], p[1], p[2]}});
  return result;
}

Positions unpack(const std::vector<gpu::Point> &positions) {
  Positions result;
  for (const auto &p : positions)
    result.push_back({p.xyz[0], p.xyz[1], p.xyz[2]});
  return result;
}

struct Fixture {
  job_reader::SurfaceContact contact{
      {{"slave", {{0, 0, {9, 10, 11, 12, 13, 14}}}},
       {"master", {{1, 0, {0, 1, 2, 4, 5, 6}}, {2, 0, {1, 0, 3, 4, 7, 8}}}}},
      {{"interface", 0, 1, 2000, 0.3}}};
  std::vector<gpu::Facet> faces{
      {{9, 10, 11, 12, 13, 14}, 6}, {{0, 1, 2, 4, 5, 6}, 6}, {{1, 0, 3, 4, 7, 8}, 6}};
  gpu::Interface pair{0, 1, 1, 2, contact.pairs[0].search_distance_mm};
  std::vector<gpu::ContactRulePoint> rule;

  Fixture() {
    const auto &quadrature = tri6::surface_rule();
    for (int i = 0; i < quadrature.GetNPoints(); ++i) {
      const auto &p = quadrature.IntPoint(i);
      rule.push_back({{p.x, p.y}, p.weight});
    }
  }

  Positions geometry(double shift, double offset) const {
    Positions p{{1, 0, 0}, {1, 2, 0}, {0, 1, 0}, {2, 1, 0}, {1, 1, 0},
                {0.5, 1.5, 0}, {0.5, 0.5, 0}, {1.5, 0.5, 0}, {1.5, 1.5, 0},
                {shift, 0.9, 0}, {shift, 1.1, 0}, {shift + 0.2, 1, 0},
                {shift, 1, 0}, {shift + 0.1, 1.05, 0}, {shift + 0.1, 0.95, 0}};
    for (std::size_t i = 0; i < p.size(); ++i) {
      auto &[x, y, z] = p[i];
      z = 0.03 * x * x + 0.02 * x * y + (i < 9 ? 0.10 * y * y : 0.06 * y * y + offset);
    }
    return p;
  }

  gpu::NormalContactBatch batch(const gpu::Point *positions, std::size_t size,
                                const gpu::Facet *facets, const gpu::ContactRulePoint *points) const {
    return {positions, static_cast<gpu::Index>(size), facets, static_cast<gpu::Index>(faces.size()),
            pair, 0, points, static_cast<gpu::Index>(rule.size()), contact.pairs[0].penalty_N_per_mm3};
  }
};

struct Eval {
  std::vector<gpu::Index> active;
  Positions residual;
  std::vector<Positions> action;
};

Eval cpu_eval(const Fixture &f, const Positions &positions, const std::vector<Positions> &directions) {
  using namespace contact_search;
  const auto state = refresh_curved_contact(f.contact, positions);
  Eval eval{std::vector<gpu::Index>(f.rule.size(), gpu::inactive_master),
            assemble_curved_penalty_residual(f.contact, positions), {}};
  for (const auto &sample : state.active)
    eval.active[sample.id.quadrature] = sample.id.master_face;
  for (const auto &direction : directions)
    eval.action.push_back(apply_normal_contact_tangent(state, direction));
  return eval;
}

Eval device_eval(const Fixture &f, const Positions &positions, const std::vector<Positions> &directions,
                 bool cuda) {
  const auto points = pack(positions);
  std::vector<gpu::ActiveContact> samples(f.rule.size());
  Eval eval;
  eval.action.reserve(directions.size());
  if (cuda) {
    const auto size = points.size();
    Buffer<gpu::Point> x(size), direction(size), output(size);
    Buffer<gpu::Facet> faces(f.faces.size());
    Buffer<gpu::ContactRulePoint> rule(f.rule.size());
    Buffer<gpu::Bounds> bounds(f.faces.size());
    Buffer<gpu::ActiveContact> active(samples.size());
    Buffer<gpu::Count> required(1);
    Buffer<int> error(1);
    const gpu::Count capacity = static_cast<gpu::Count>(f.pair.slave_count) * f.pair.master_count;
    Buffer<gpu::Candidate> candidates(capacity);
    x.upload(points);
    faces.upload(f.faces);
    rule.upload(f.rule);
    error.clear(1);
    const auto batch = f.batch(x.data, size, faces.data, rule.data);
    cuda_check(gpu::generate(x.data, faces.data, batch.facet_count, {f.pair}, bounds.data,
                            candidates.data, capacity, required.data), "device candidate generation");
    cuda_check(gpu::refresh_normal_contact(batch, candidates.data, capacity, required.data,
                                          active.data, error.data), "device active-set refresh");
    const auto apply = [&](const gpu::Point *vector) {
      output.clear(size);
      cuda_check(gpu::apply_normal_contact(batch, active.data, vector, output.data, error.data), "device contact action");
      std::vector<gpu::Point> result(size);
      output.download(result.data(), size);
      return unpack(result);
    };
    eval.residual = apply(nullptr);
    for (const auto &vector : directions) {
      direction.upload(pack(vector));
      eval.action.push_back(apply(direction.data));
    }
    active.download(samples.data(), samples.size());
    int status = 0;
    error.download(&status, 1);
    require(status == 0, "device projection or smooth tangent failed");
  } else {
    const auto batch = f.batch(points.data(), points.size(), f.faces.data(), f.rule.data());
    std::vector<gpu::Candidate> candidates;
    for (gpu::Index m = 0; m < f.pair.master_count; ++m)
      if (gpu::detail::overlaps(gpu::detail::facet_bounds(points.data(), f.faces[0]),
                                gpu::detail::facet_bounds(points.data(), f.faces[1 + m]), f.pair.padding))
        candidates.push_back({0, 0, m});
    for (gpu::Index i = 0; i < samples.size(); ++i)
      require(gpu::normal_detail::select(batch, 0, i, candidates.data(), candidates.size(), samples[i]),
              "host execution of device selection failed");
    const auto apply = [&](const gpu::Point *vector) {
      Positions result(points.size());
      for (gpu::Index i = 0; i < samples.size(); ++i) {
        if (samples[i].master == gpu::inactive_master)
          continue;
        const auto &s = f.faces[0], &m = f.faces[1 + samples[i].master];
        gpu::normal_detail::Contribution values;
        require(gpu::normal_detail::evaluate(batch, s, m, i, samples[i], vector, values),
                "host execution of device contact action failed");
        for (int a = 0; a < 6; ++a)
          for (int d = 0; d < 3; ++d) {
            result[s.nodes[a]][d] += values.slave[a].xyz[d];
            result[m.nodes[a]][d] += values.master[a].xyz[d];
          }
      }
      return result;
    };
    eval.residual = apply(nullptr);
    for (const auto &direction : directions)
      eval.action.push_back(apply(pack(direction).data()));
  }
  for (const auto &sample : samples)
    eval.active.push_back(sample.master);
  return eval;
}

double relative(const Positions &a, const Positions &b) {
  double error = 0, reference = 0;
  for (std::size_t i = 0; i < a.size(); ++i)
    for (int d = 0; d < 3; ++d) {
      const double diff = a[i][d] - b[i][d];
      error += diff * diff;
      reference += b[i][d] * b[i][d];
    }
  return std::sqrt(error / std::max(1.0, reference));
}

void compare(const char *label, const Eval &actual, const Eval &cpu, unsigned expected_faces) {
  require(actual.active == cpu.active, "active sample or master facet mismatch");
  unsigned faces = 0;
  std::size_t active = 0;
  for (const auto row : actual.active)
    if (row != gpu::inactive_master) {
      require(row < 2, "unexpected master row");
      faces |= 1u << row;
      ++active;
    }
  require(faces == expected_faces && active == (faces == 0 ? 0 : actual.active.size()),
          "fixture did not exercise its expected master facets");
  const double force = relative(actual.residual, cpu.residual);
  double action = 0;
  for (std::size_t i = 0; i < cpu.action.size(); ++i) {
    const double error = relative(actual.action[i], cpu.action[i]);
    require(error <= 1e-9, "tangent parity failed");
    action = std::max(action, error);
  }
  require(force <= 1e-9, "force parity failed");
  if (faces != 0)
    require(relative(cpu.residual, Positions(cpu.residual.size())) > 0.1, "closed fixture has no force");
  std::cout << label << " active samples " << active
            << ", force error " << force << ", tangent error " << action << '\n';
}

double generalized(const Positions &force, const Positions &mode) {
  double result = 0;
  for (std::size_t i = 0; i < force.size(); ++i)
    result += force[i][2] * mode[i][2];
  return result;
}

Positions displaced(const Positions &base, const std::vector<Positions> &modes, const Dofs &u) {
  auto positions = base;
  for (std::size_t i = 0; i < base.size(); ++i)
    positions[i][2] += u[0] * modes[0][i][2] + u[1] * modes[1][i][2];
  return positions;
}

struct Solve { Dofs u; int updates; Eval final; };

template <class Evaluate>
Solve solve(const Positions &base, const std::vector<Positions> &modes, const Dofs &springs,
            const Dofs &load, const Evaluate &evaluate) {
  Dofs u{};
  for (int i = 0; i < 12; ++i) {
    auto state = evaluate(displaced(base, modes, u), modes);
    const double r0 = springs[0] * u[0] + generalized(state.residual, modes[0]) - load[0];
    const double r1 = springs[1] * u[1] + generalized(state.residual, modes[1]) - load[1];
    if (std::hypot(r0, r1) <= 1e-10)
      return {u, i, std::move(state)};
    const double a = springs[0] + generalized(state.action[0], modes[0]);
    const double b = generalized(state.action[1], modes[0]);
    const double c = generalized(state.action[0], modes[1]);
    const double d = springs[1] + generalized(state.action[1], modes[1]);
    const double det = a * d - b * c;
    require(std::isfinite(det) && det != 0, "singular supported contact tangent");
    u[0] += (b * r1 - d * r0) / det;
    u[1] += (c * r0 - a * r1) / det;
  }
  throw std::runtime_error("supported contact solve did not converge");
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2 || (std::string(argv[1]) != "cuda" && std::string(argv[1]) != "host"))
    throw std::runtime_error("usage: check_contact_normal_cuda cuda|host");
  const bool cuda = std::string(argv[1]) == "cuda";
  if (cuda) {
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << " (" << cudaGetErrorString(status)
                << "), visible devices=" << count << '\n';
      return 2;
    }
    cudaDeviceProp device{};
    cuda_check(cudaGetDeviceProperties(&device, 0), "get CUDA device properties");
    std::cout << "CUDA backend " << device.name << '\n';
  }
  std::cout << std::setprecision(9);
  const Fixture f;
  const auto base = f.geometry(1.32, 0.10);
  std::vector<Positions> modes(2, Positions(base.size()));
  for (std::size_t i = 0; i < base.size(); ++i)
    modes[i < 9 ? 0 : 1][i][2] = 0.9 + 0.1 * base[i][1];
  const auto cpu = [&](const Positions &x, const std::vector<Positions> &d) { return cpu_eval(f, x, d); };
  const auto device = [&](const Positions &x, const std::vector<Positions> &d) { return device_eval(f, x, d, cuda); };
  auto directions = modes;
  Positions mixed(base.size());
  for (std::size_t i = 0; i < mixed.size(); ++i) {
    const double row = static_cast<double>(i + 1);
    mixed[i] = {0.2 * std::sin(row), 0.3 * std::cos(row), 0.4 * std::sin(2 * row)};
  }
  directions.push_back(std::move(mixed));
  const auto verify = [&](const char *label, const Positions &x, unsigned faces) {
    compare(label, device(x, directions), cpu(x, directions), faces);
  };
  verify("open", base, 0);
  verify("left", f.geometry(0.45, -0.025), 1);
  verify("straddling seam", f.geometry(0.91, -0.025), 3);
  verify("right", f.geometry(1.32, -0.025), 2);

  const Dofs springs{100, 120}, exact{0.01, -0.10};
  const auto target = cpu(displaced(base, modes, exact), {});
  const Dofs load{springs[0] * exact[0] + generalized(target.residual, modes[0]),
                  springs[1] * exact[1] + generalized(target.residual, modes[1])};
  const auto reference = solve(base, modes, springs, load, cpu);
  const auto actual = solve(base, modes, springs, load, device);
  compare("supported solve", actual.final, reference.final, 2);
  const double solution_error = std::hypot(actual.u[0] - reference.u[0], actual.u[1] - reference.u[1]);
  require(solution_error <= 1e-10 && std::hypot(actual.u[0] - exact[0], actual.u[1] - exact[1]) <= 1e-10,
          "supported solve displacement mismatch");
  std::cout << "Newton updates CPU " << reference.updates << ", tested " << actual.updates
            << ", displacement error " << solution_error << " mm, solution " << actual.u[0] << ' ' << actual.u[1]
            << " mm\nPASS " << (cuda ? "CUDA" : "host") << " curved normal contact parity\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
