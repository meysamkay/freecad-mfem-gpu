// SPDX-License-Identifier: MIT
#include "contact_linear_projection.hpp"
#include "contact_projection_cuda.cuh"
#include "contact_tri6.hpp"

#include <fstream>
#include <iostream>

namespace {
namespace gpu = contact_search::device;
using Point = contact_search::Position;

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
  void upload(const std::vector<T> &values) {
    cuda_check(cudaMemcpy(data, values.data(), values.size() * sizeof(T), cudaMemcpyHostToDevice), "upload");
  }
};

gpu::Point pack(const Point &p) { return {{p[0], p[1], p[2]}}; }

Point rigid(const Point &p) {
  return {5.25 + 0.6 * p[0] - 0.8 * p[2], -3.0 + p[1], 2.5 + 0.8 * p[0] + 0.6 * p[2]};
}

struct Cases {
  std::vector<gpu::Point> positions;
  std::vector<gpu::Facet> facets;
  std::vector<gpu::ProjectionQuery> queries;
  std::vector<gpu::Projection> expected;

  template <std::size_t N>
  gpu::Index add(const std::array<Point, N> &nodes) {
    gpu::Facet facet{};
    facet.count = N;
    for (std::size_t i = 0; i < N; ++i) {
      facet.nodes[i] = positions.size();
      positions.push_back(pack(nodes[i]));
    }
    facets.push_back(facet);
    return facets.size() - 1;
  }

  template <std::size_t N, std::size_t Q>
  void compare(const std::array<Point, N> &nodes, const Point (&points)[Q]) {
    for (int pose = 0; pose < 3; ++pose) {
      auto face = nodes;
      if (pose == 1)
        std::transform(nodes.begin(), nodes.end(), face.begin(), rigid);
      if (pose == 2) {
        std::swap(face[1], face[2]);
        if constexpr (N == 6)
          std::swap(face[3], face[5]);
      }
      const auto facet = add(face);
      for (const auto &point : points) {
        const auto query = pose == 1 ? rigid(point) : point;
        queries.push_back({facet, pack(query)});
        if constexpr (N == 3) {
          const auto p = contact_search::closest_point_linear(face, query);
          expected.push_back({gpu::ProjectionStatus::ok, {p.barycentric[1], p.barycentric[2]},
                              pack(p.point), pack(p.normal), p.gap_mm, p.distance_mm});
        } else {
          const auto p = contact_search::closest_point_curved(face, query);
          expected.push_back({gpu::ProjectionStatus::ok, {p.surface.uv[0], p.surface.uv[1]},
                              pack(p.surface.point), pack(p.surface.normal), p.gap_mm, p.distance_mm});
        }
      }
    }
  }
};

std::vector<gpu::Projection> run(const Cases &cases, bool cuda) {
  std::vector<gpu::Projection> result(cases.queries.size());
  if (cuda) {
    Buffer<gpu::Point> positions(cases.positions.size());
    Buffer<gpu::Facet> facets(cases.facets.size());
    Buffer<gpu::ProjectionQuery> queries(cases.queries.size());
    Buffer<gpu::Projection> output(result.size());
    positions.upload(cases.positions);
    facets.upload(cases.facets);
    queries.upload(cases.queries);
    cuda_check(gpu::project(positions.data, cases.positions.size(), facets.data, cases.facets.size(),
                            queries.data, cases.queries.size(), output.data), "launch projection");
    cuda_check(cudaMemcpy(result.data(), output.data, result.size() * sizeof(gpu::Projection),
                          cudaMemcpyDeviceToHost), "download projections");
  } else {
    for (std::size_t i = 0; i < result.size(); ++i)
      result[i] = gpu::project_one(cases.positions.data(), cases.positions.size(), cases.facets.data(),
                                   cases.facets.size(), cases.queries[i]);
  }
  return result;
}

void check(const Cases &cases, const std::vector<gpu::Projection> &result,
           std::size_t begin, std::size_t end, const char *label) {
  std::array<double, 5> maxima{};
  for (std::size_t i = begin; i < end; ++i) {
    const auto &a = result[i], &b = cases.expected[i];
    if (a.status != b.status)
      throw std::runtime_error("projection status differs at query " + std::to_string(i));
    if (b.status != gpu::ProjectionStatus::ok)
      continue;
    const auto error = [](const gpu::Point &x, const gpu::Point &y) {
      return std::hypot(x.xyz[0] - y.xyz[0], x.xyz[1] - y.xyz[1], x.xyz[2] - y.xyz[2]);
    };
    const double errors[] = {std::abs(a.gap_mm - b.gap_mm), error(a.normal, b.normal),
                             std::hypot(a.uv.u - b.uv.u, a.uv.v - b.uv.v),
                             error(a.point, b.point), std::abs(a.distance_mm - b.distance_mm)};
    for (std::size_t j = 0; j < maxima.size(); ++j) {
      if (!(errors[j] <= 1e-10))
        throw std::runtime_error("projection tolerance exceeded at query " + std::to_string(i) +
                                 ", metric " + std::to_string(j));
      maxima[j] = std::max(maxima[j], errors[j]);
    }
  }
  std::cout << label << ' ' << end - begin << " queries, max errors (gap, normal, uv, point, distance)";
  for (double error : maxima)
    std::cout << ' ' << error;
  std::cout << '\n';
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 3 || (std::string(argv[2]) != "cuda" && std::string(argv[2]) != "host"))
    throw std::runtime_error("usage: check_contact_projection_cuda curved_tet10_v2.json cuda|host");
  const bool cuda = std::string(argv[2]) == "cuda";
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
  std::ifstream input(argv[1]);
  const auto job = job_reader::read(input);
  const auto rows = job.boundary_faces.at(0).at("nodes").get<job_reader::Tri6>();
  tri6::Nodes nodes;
  for (int i = 0; i < 6; ++i)
    nodes[i] = job.input.at("nodes").at(rows[i]).get<Point>();
  Cases cases;
  const std::array<Point, 3> linear{{{0, 0, 0}, {2, 0, 0}, {0, 2, 0}}};
  const Point linear_queries[] = {{0.5, 0.75, 0.125}, {1.25, 1.25, -0.5},
                                  {1, -0.5, 0.25}, {-1, -0.5, -0.25}};
  const Point curved_queries[] = {{0.49, 0.23, -0.18}, {0.1, 0.38, 0.04}, {0.3, 0.002, -0.02},
                                  {0.72, 0.42, -0.21}, {-0.1, -0.15, -0.025}};
  cases.compare(linear, linear_queries);
  const auto linear_end = cases.queries.size();
  cases.compare(nodes, curved_queries);
  const auto curved_end = cases.queries.size();
  const std::array<Point, 3> collinear{{{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}};
  const auto bad = cases.add(collinear);
  cases.queries.push_back({bad, {{0, 0, 1}}});
  cases.expected.push_back({gpu::ProjectionStatus::degenerate});
  cases.queries.push_back({bad + 1, {{0, 0, 1}}});
  cases.expected.push_back({gpu::ProjectionStatus::invalid_input});

  const auto result = run(cases, cuda);
  check(cases, result, 0, linear_end, "Tri3");
  check(cases, result, linear_end, curved_end, "Tri6");
  check(cases, result, curved_end, cases.queries.size(), "invalid and degenerate");
  std::cout << "PASS " << (cuda ? "CUDA" : "host") << " narrow-phase projection\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
