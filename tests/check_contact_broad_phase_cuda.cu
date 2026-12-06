// SPDX-License-Identifier: MIT
#include "contact_broad_phase.hpp"
#include "contact_broad_phase_cuda.cuh"

#include <fstream>
#include <iostream>

namespace {
namespace gpu = contact_search::device;
using contact_search::Position;
using job_reader::SurfaceContact;
using Key = std::tuple<gpu::Index, gpu::Index, gpu::Index>;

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
  explicit Buffer(std::size_t count) { cuda_check(cudaMalloc(&data, count * sizeof(T)), "allocate"); }
  Buffer(const Buffer &) = delete;
  Buffer &operator=(const Buffer &) = delete;
  ~Buffer() { cudaFree(data); }
  void upload(const std::vector<T> &values) {
    cuda_check(cudaMemcpy(data, values.data(), values.size() * sizeof(T), cudaMemcpyHostToDevice), "upload");
  }
  void download(T *target, std::size_t count) const {
    cuda_check(cudaMemcpy(target, data, count * sizeof(T), cudaMemcpyDeviceToHost), "download");
  }
};

Key key(const gpu::Candidate &candidate) {
  return {candidate.interface, candidate.slave, candidate.master};
}

void compare(const char *label, const SurfaceContact &contact, const std::vector<Position> &positions,
             bool cuda, bool uncertain = false) {
  const auto reference = contact_search::broad_phase(contact, positions);
  std::vector<Key> expected;
  for (gpu::Index i = 0; i < reference.size(); ++i)
    for (const auto &entry : reference[i])
      expected.emplace_back(i, entry.first, entry.second);
  if (uncertain) {
    require(expected.empty(), "CPU must exclude the one-ULP separation");
    expected.emplace_back(0, 0, 0);
  }

  std::vector<gpu::Point> points;
  for (const auto &p : positions)
    points.push_back({{p[0], p[1], p[2]}});
  std::vector<gpu::Facet> facets;
  std::vector<gpu::Index> offsets;
  for (const auto &surface : contact.surfaces) {
    offsets.push_back(facets.size());
    for (const auto &face : surface.facets) {
      gpu::Facet facet{};
      facet.count = static_cast<int>(face.nodes.size());
      std::copy(face.nodes.begin(), face.nodes.end(), facet.nodes);
      facets.push_back(facet);
    }
  }
  offsets.push_back(facets.size());
  std::vector<gpu::Interface> interfaces;
  for (const auto &pair : contact.pairs)
    interfaces.push_back({offsets[pair.slave], offsets[pair.slave + 1] - offsets[pair.slave],
                          offsets[pair.master], offsets[pair.master + 1] - offsets[pair.master],
                          pair.search_distance_mm});

  const auto check_output = [&](auto run) {
    for (const std::size_t capacity : {std::size_t{0}, expected.size() / 2, expected.size()}) {
      constexpr gpu::Candidate guard{~0u, ~0u, ~0u};
      std::vector<gpu::Candidate> output(capacity + 1, guard);
      const gpu::Count count = run(output, capacity);
      require(count == expected.size(), "incorrect required candidate count");
      require(key(output.back()) == key(guard), "write beyond candidate capacity");
      std::vector<Key> found;
      for (std::size_t i = 0; i < capacity; ++i)
        found.push_back(key(output[i]));
      std::sort(found.begin(), found.end());
      require(std::adjacent_find(found.begin(), found.end()) == found.end(), "duplicate candidate");
      require(std::includes(expected.begin(), expected.end(), found.begin(), found.end()),
              "unexpected candidate");
      if (count <= capacity)
        require(found == expected, "candidate set differs from reference");
    }
  };
  if (cuda) {
    Buffer<gpu::Point> device_points(points.size());
    Buffer<gpu::Facet> device_facets(facets.size());
    Buffer<gpu::Bounds> device_bounds(facets.size());
    Buffer<gpu::Count> required(1);
    device_points.upload(points);
    device_facets.upload(facets);
    check_output([&](auto &output, std::size_t capacity) {
      Buffer<gpu::Candidate> device_output(output.size());
      device_output.upload(output);
      cuda_check(gpu::generate(device_points.data, device_facets.data, facets.size(), interfaces,
                              device_bounds.data, device_output.data, capacity, required.data), "generate");
      gpu::Count count = 0;
      required.download(&count, 1);
      device_output.download(output.data(), output.size());
      return count;
    });
  } else {
    std::vector<gpu::Bounds> boxes;
    for (const auto &facet : facets)
      boxes.push_back(gpu::detail::facet_bounds(points.data(), facet));
    check_output([&](auto &output, std::size_t capacity) {
      gpu::Count count = 0;
      for (gpu::Index i = 0; i < interfaces.size(); ++i) {
        const auto &pair = interfaces[i];
        for (gpu::Index s = 0; s < pair.slave_count; ++s)
          for (gpu::Index m = 0; m < pair.master_count; ++m)
            if (gpu::detail::overlaps(boxes[pair.slave_begin + s], boxes[pair.master_begin + m], pair.padding)) {
              if (count < capacity)
                output[count] = {i, s, m};
              ++count;
            }
      }
      return count;
    });
  }
  std::cout << label << " required=" << expected.size()
            << " checked capacities 0," << expected.size() / 2 << ',' << expected.size() << '\n';
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 3 || (std::string(argv[2]) != "cuda" && std::string(argv[2]) != "host"))
    throw std::runtime_error("usage: check_contact_broad_phase_cuda multi_pair_contact_v2.json cuda|host");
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
  std::ifstream file(argv[1]);
  const auto job = job_reader::read(job_reader::json::parse(file));
  const auto &base = job.surface_contact.value();
  const auto nodes = job.input.at("nodes").get<std::vector<Position>>();
  auto contact = base;
  for (auto &surface : contact.surfaces)
    surface.facets.clear();
  std::vector<Position> tiled, dense;
  for (int tile = 0; tile < 20; ++tile) {
    for (std::size_t s = 0; s < base.surfaces.size(); ++s)
      for (auto facet : base.surfaces[s].facets) {
        for (auto &node : facet.nodes)
          node += tiled.size();
        contact.surfaces[s].facets.push_back(std::move(facet));
      }
    for (auto p : nodes) {
      dense.push_back(p);
      p[1] += 2.5 * tile;
      tiled.push_back(p);
    }
  }
  compare("tiled interfaces", contact, tiled, cuda);
  auto moved = tiled;
  const auto &lower = base.surfaces[base.pairs.front().master].facets.front();
  for (const auto node : lower.nodes)
    moved[node][1] += 2.5;
  compare("relative surface motion", contact, moved, cuda);
  for (auto &p : tiled) {
    const double x = p[0], y = p[1];
    p[0] = 0.8 * x - 0.6 * y + 7.25;
    p[1] = 0.6 * x + 0.8 * y - 12.5;
  }
  compare("rotated and translated", contact, tiled, cuda);
  compare("dense interfaces", contact, dense, cuda);

  SurfaceContact probe{{{"slave", {{0, 0, {0, 1, 2}}}}, {"master", {{1, 0, {3, 4, 5}}}}},
                       {{"probe", 0, 1, 1.0, 0.25}}};
  std::vector<Position> points{{0, 0, 0}, {1, 0, 0}, {0, 1, 0},
                               {1.25, 0, 0}, {2.25, 0, 0}, {1.25, 1, 0}};
  compare("exact padding boundary", probe, points, cuda);
  points[3][0] = points[5][0] = std::nextafter(1.25, 2.0);
  compare("conservative one-ULP boundary", probe, points, cuda, true);
  points[3][0] = points[5][0] = 1.375;
  compare("beyond padding", probe, points, cuda);
  probe.pairs[0].search_distance_mm = 0.0;
  probe.surfaces[0].facets[0].nodes = {0, 1, 2, 6, 7, 8};
  points = {{0, 0, 0}, {1, 0, 1}, {0, 1, 0},
            {0.75, 0, 1.125}, {0.875, 0, 1.125}, {0.75, 0.125, 1.125},
            {0.5, 0, 1}, {0.5, 0.5, 0.5}, {0, 0.5, 0}};
  compare("curved protrusion", probe, points, cuda);
  std::cout << "PASS " << (cuda ? "CUDA" : "host") << " broad-phase sets and overflow\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
