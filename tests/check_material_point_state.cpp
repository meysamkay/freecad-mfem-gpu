// SPDX-License-Identifier: MIT
#include "increment_state.hpp"
#include "material_point_state.hpp"

#include <general/forall.hpp>
#include <iostream>
#include <string_view>

namespace {
using material_state::State;
using mfem::real_t;
using json = State::json;
constexpr int elements = 4, components = 7;
const std::vector<int> point_counts{2, 0, 1, 2};

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

struct CacheProbe {
  real_t value = 0;
  void cache(const mfem::Vector &u) { value = u.HostRead()[0]; }
};

void update(State &state, State::Trial &trial, real_t amount, bool cuda) {
  const auto old = state.accepted();
  const auto next = trial.edit();
  require(old.values != next.values, "accepted and trial values alias");
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
  if (cuda) {
    for (const void *pointer : {static_cast<const void *>(old.element_offsets),
                                static_cast<const void *>(old.values), static_cast<const void *>(next.values)}) {
      cudaPointerAttributes attributes{};
      require(cudaPointerGetAttributes(&attributes, pointer) == cudaSuccess &&
                  attributes.type == cudaMemoryTypeDevice,
              "material layout or values are not resident on CUDA");
    }
  }
#else
  (void)cuda;
#endif
  mfem::forall(elements, [=] MFEM_HOST_DEVICE(int e) {
    for (int q = 0; q < old.points(e); ++q)
      for (int c = 0; c < old.components; ++c)
        next.point(e, q)[c] = old.point(e, q)[c] + amount * (100 * e + 10 * q + c + 1);
  });
}

void check_packing(const json &snapshot, double scale) {
  require(snapshot.at("element_point_offsets") == json::array({0, 2, 2, 3, 5}), "wrong quadrature offsets");
  require(snapshot.at("components") == components, "wrong state component count");
  const auto &values = snapshot.at("accepted");
  require(values.size() == 35, "wrong packed state size");
  int i = 0;
  for (int e = 0; e < elements; ++e)
    for (int q = 0; q < point_counts[e]; ++q)
      for (int c = 0; c < components; ++c)
        require(values[i++] == scale * (100 * e + 10 * q + c + 1), "wrong packed state value");
}

struct Rejected {};

void verify(bool cuda) {
  State state(point_counts, components);
  nonlinear::IncrementState increment(1);
  CacheProbe cache;
  const auto advance = [&](double factor, const auto &solve) {
    state.advance([&](State::Trial &trial) {
      increment.advance(cache, factor, [&](mfem::Vector &u) {
        u.HostWrite()[0] = factor;
        cache.cache(u);
        solve(trial);
      });
    });
  };

  check_packing(state.serialize(), 0);
  advance(0.5, [&](auto &trial) { update(state, trial, 0.5, cuda); });
  const auto accepted = state.serialize();
  check_packing(accepted, 0.5);
  try {
    advance(1, [&](auto &trial) {
      update(state, trial, 200, cuda);
      require(trial.edit(false).point(3, 1)[6] == 200.5 * 317, "rejected trial did not write its own buffer");
      require(state.serialize() == accepted, "trial write changed the serialized committed state");
      throw Rejected{};
    });
    throw std::runtime_error("expected rejection");
  } catch (const Rejected &) {
  }
  require(state.serialize().dump() == accepted.dump(), "rejected increment changed material state");
  require(increment.accepted_increments() == 1 && increment.load_factor() == 0.5 &&
              increment.displacement().HostRead()[0] == 0.5 && cache.value == 0.5,
          "rejected increment changed displacement, load or cache");

  State restarted(point_counts, components);
  restarted.restore(json::parse(accepted.dump()));
  const auto retry = [&](State &target, State::Trial &trial) {
    // Newton may write a trial candidate before discarding it. A reset restores
    // every component to its accepted value.
    trial.edit(false).point(3, 1)[6] = -99;
    trial.reset();
    require(trial.edit(false).point(3, 1)[6] == 158.5, "reset did not restore the accepted trial seed");
    update(target, trial, 0.25, cuda);
  };
  advance(0.75, [&](auto &trial) { retry(state, trial); });
  restarted.advance([&](auto &trial) { retry(restarted, trial); });
  const auto final = state.serialize();
  check_packing(final, 0.75);
  require(final.dump() == restarted.serialize().dump(), "restart did not reproduce the committed state");
  require(increment.accepted_increments() == 2 && increment.load_factor() == 0.75, "retry failed to commit");

  auto invalid = final;
  invalid["element_point_offsets"][2] = 1;
  for (const auto &bad : {invalid, json{{"version", 1}, {"components", components},
                                        {"element_point_offsets", final.at("element_point_offsets")},
                                        {"accepted", json::array()}}}) {
    try {
      restarted.restore(bad);
      throw std::logic_error("expected layout mismatch");
    } catch (const std::runtime_error &) {
      require(restarted.serialize() == final, "invalid restore changed committed state");
    }
  }
  invalid = final;
  invalid["accepted"].back() = std::numeric_limits<real_t>::infinity();
  try {
    restarted.restore(invalid);
    throw std::logic_error("expected non-finite state rejection");
  } catch (const std::runtime_error &) {
    require(restarted.serialize() == final, "invalid restore changed committed state");
  }
  State empty({}, components);
  empty.advance([](auto &) {});
  require(empty.serialize()["accepted"].empty(), "empty state allocated values");
  std::cout << "Accepted payload " << final.dump() << '\n';
}
} // namespace

int main(int argc, char **argv) try {
  const std::string_view backend = argc == 2 ? argv[1] : "";
  require(backend == "cpu" || backend == "debug" || backend == "cuda", "usage: check_material_point_state cpu|debug|cuda");
  const bool cuda = backend == "cuda";
  if (cuda) {
#if defined(MFEM_USE_CUDA) && defined(__CUDACC__)
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0) {
      std::cerr << cudaGetErrorName(status) << ", visible devices=" << count << '\n';
      return 2;
    }
#else
    throw std::runtime_error("test was built without CUDA");
#endif
  }
  mfem::Device device(argv[1]);
  if (cuda)
    require(mfem::Device::Allows(mfem::Backend::CUDA), "native CUDA backend inactive");
  if (backend == "debug")
    require(mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE), "debug device backend inactive");
  device.Print();
  verify(cuda);
  std::cout << "PASS " << backend << " material point serialization and rejected increment rollback\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
