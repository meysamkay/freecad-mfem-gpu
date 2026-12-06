// SPDX-License-Identifier: MIT
#include "contact_broad_phase.hpp"

#include <cuda_runtime.h>

#include <fstream>
#include <iostream>
#include <string>

namespace {
using contact_search::Position;
using job_reader::SurfaceContact;

struct Point { double xyz[3]; };
struct Facet { std::size_t nodes[6]; int count; };
struct Bounds { Point lower, upper; };
struct Query { std::size_t slave, master; double padding; };

__host__ __device__ Bounds facet_bounds(const Point *positions, const Facet &facet) {
  Bounds box{positions[facet.nodes[0]], positions[facet.nodes[0]]};
  for (int a = 1; a < facet.count; ++a)
    for (int d = 0; d < 3; ++d) {
      double x = positions[facet.nodes[a]].xyz[d];
      if (a >= 3) {
        const int edge = a - 3;
        x += (x - positions[facet.nodes[edge]].xyz[d]) / 2 +
             (x - positions[facet.nodes[(edge + 1) % 3]].xyz[d]) / 2;
      }
      box.lower.xyz[d] = fmin(box.lower.xyz[d], x);
      box.upper.xyz[d] = fmax(box.upper.xyz[d], x);
    }
  return box;
}

__host__ __device__ bool overlaps(const Bounds *boxes, const Query &query) {
  const auto &slave = boxes[query.slave], &master = boxes[query.master];
  for (int d = 0; d < 3; ++d)
    if (slave.lower.xyz[d] - query.padding > master.upper.xyz[d] ||
        master.lower.xyz[d] > slave.upper.xyz[d] + query.padding)
      return false;
  return true;
}

__global__ void make_bounds(const Point *positions, const Facet *facets, Bounds *boxes,
                            std::size_t count) {
  const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < count)
    boxes[i] = facet_bounds(positions, facets[i]);
}

__global__ void test_queries(const Bounds *boxes, const Query *queries, unsigned char *hits,
                             std::size_t count) {
  const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < count)
    hits[i] = overlaps(boxes, queries[i]);
}

void require_cuda(cudaError_t status, const char *operation) {
  if (status != cudaSuccess)
    throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

template <class T> struct DeviceBuffer {
  T *data = nullptr;
  DeviceBuffer() = default;
  DeviceBuffer(const DeviceBuffer &) = delete;
  DeviceBuffer &operator=(const DeviceBuffer &) = delete;
  ~DeviceBuffer() { if (data) cudaFree(data); }
  void allocate(std::size_t count) {
    require_cuda(cudaMalloc(&data, count * sizeof(T)), "allocate candidate buffer");
    cudaPointerAttributes attributes{};
    require_cuda(cudaPointerGetAttributes(&attributes, data), "inspect candidate buffer");
    if (attributes.type != cudaMemoryTypeDevice)
      throw std::runtime_error("candidate buffer is not device memory");
  }
  void upload(const std::vector<T> &host) {
    require_cuda(cudaMemcpy(data, host.data(), host.size() * sizeof(T), cudaMemcpyHostToDevice),
                 "upload candidate input");
  }
};

void verify(const SurfaceContact &contact, const std::vector<Position> &reference, bool cuda) {
  // This fixture supplies one explicit query per interface. Search and compaction
  // over arbitrary facet sets belong to the subsequent broad-phase task.
  std::vector<Facet> facets;
  for (const auto &surface : contact.surfaces) {
    if (surface.facets.size() != 1)
      throw std::runtime_error("prototype requires one facet per surface");
    const auto &nodes = surface.facets.front().nodes;
    if (nodes.size() != 3 && nodes.size() != 6)
      throw std::runtime_error("prototype requires Tri3 or Tri6 facets");
    Facet facet{};
    facet.count = static_cast<int>(nodes.size());
    std::copy(nodes.begin(), nodes.end(), facet.nodes);
    facets.push_back(facet);
  }
  std::vector<Query> queries;
  for (const auto &pair : contact.pairs)
    queries.push_back({pair.slave, pair.master, pair.search_distance_mm});
  if (queries.size() != 2 || facets.at(queries[0].master).count != 6)
    throw std::runtime_error("expected two interfaces and a Tri6 lower face");

  DeviceBuffer<Point> device_positions;
  DeviceBuffer<Facet> device_facets;
  DeviceBuffer<Query> device_queries;
  DeviceBuffer<Bounds> device_boxes;
  DeviceBuffer<unsigned char> device_hits;
  if (cuda) {
    device_positions.allocate(reference.size());
    device_facets.allocate(facets.size());
    device_queries.allocate(queries.size());
    device_boxes.allocate(facets.size());
    device_hits.allocate(queries.size());
    device_facets.upload(facets);
    device_queries.upload(queries);
    std::cout << "positions, facets, queries, intermediate bounds and hits verified as device memory\n";
  }

  const auto check = [&](const char *label, const std::vector<Position> &positions,
                         bool expected_lower) {
    const auto cpu = contact_search::broad_phase(contact, positions);
    if ((!cpu[0].empty()) != expected_lower || cpu[1].empty())
      throw std::runtime_error("CPU fixture did not exercise the expected candidates");
    std::vector<Point> points;
    for (const auto &p : positions)
      points.push_back({{p[0], p[1], p[2]}});
    std::vector<unsigned char> hits(queries.size());
    if (cuda) {
      device_positions.upload(points);
      constexpr unsigned block = 128;
      make_bounds<<<(facets.size() + block - 1) / block, block>>>(
          device_positions.data, device_facets.data, device_boxes.data, facets.size());
      require_cuda(cudaGetLastError(), "launch contact bounds");
      test_queries<<<(queries.size() + block - 1) / block, block>>>(
          device_boxes.data, device_queries.data, device_hits.data, queries.size());
      require_cuda(cudaGetLastError(), "launch contact queries");
      require_cuda(cudaMemcpy(hits.data(), device_hits.data, hits.size(), cudaMemcpyDeviceToHost),
                   "read candidate flags");
    } else {
      std::vector<Bounds> boxes;
      for (const auto &facet : facets)
        boxes.push_back(facet_bounds(points.data(), facet));
      for (std::size_t i = 0; i < queries.size(); ++i)
        hits[i] = overlaps(boxes.data(), queries[i]);
    }
    std::cout << label << " candidate flags";
    for (std::size_t i = 0; i < hits.size(); ++i) {
      if ((hits[i] != 0) != !cpu[i].empty())
        throw std::runtime_error("candidate flags disagree with CPU broad phase");
      std::cout << ' ' << static_cast<int>(hits[i]);
    }
    std::cout << '\n';
  };
  check("reference", reference, true);
  auto moved = reference;
  const auto &lower = facets.at(queries[0].master);
  for (int a = 0; a < lower.count; ++a)
    moved.at(lower.nodes[a])[2] -= 0.25;
  check("separated", moved, false);
  // The control point reaches beyond the midside sample and retains the pair.
  moved.at(lower.nodes[3])[2] += 0.125;
  check("curved protrusion", moved, true);
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 3 || (std::string(argv[2]) != "cuda" && std::string(argv[2]) != "host"))
    throw std::runtime_error("usage: check_contact_candidate_cuda multi_pair_contact_v2.json cuda|host");
  const bool cuda = std::string(argv[2]) == "cuda";
  if (cuda) {
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << "cudaGetDeviceCount: " << cudaGetErrorName(status) << " ("
                << cudaGetErrorString(status) << "), visible devices=" << count << '\n';
      return 2;
    }
    require_cuda(cudaSetDevice(0), "select CUDA device");
    cudaDeviceProp device{};
    require_cuda(cudaGetDeviceProperties(&device, 0), "read CUDA device properties");
    std::cout << "CUDA backend " << device.name << '\n';
  } else {
    std::cout << "host execution of prototype math\n";
  }
  std::ifstream file(argv[1]);
  const auto job = job_reader::read(job_reader::json::parse(file));
  verify(job.surface_contact.value(), job.input.at("nodes").get<std::vector<Position>>(), cuda);
  std::cout << "PASS " << (cuda ? "CUDA" : "host") << " candidate prototype\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
