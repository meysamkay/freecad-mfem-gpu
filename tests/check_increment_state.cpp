// SPDX-License-Identifier: MIT
#include "increment_state.hpp"

#include <array>
#include <cstring>
#include <iostream>
#include <stdexcept>

namespace {

using Values = std::array<mfem::real_t, 3>;

struct CacheProbe {
  Values cached{};
  void prescribe(mfem::Vector &u, double factor) { u.HostReadWrite()[0] = factor; }
  void cache(const mfem::Vector &u) { std::copy_n(u.HostRead(), cached.size(), cached.begin()); }
};

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

void check_state(const nonlinear::IncrementState &state, const CacheProbe &op,
                 const Values &reference, int increments, double factor) {
  require(state.accepted_increments() == increments, "accepted increment count changed");
  require(state.load_factor() == factor, "accepted factor changed");
  require(std::memcmp(state.displacement().HostRead(), reference.data(), sizeof(reference)) == 0,
          "committed displacement changed");
  require(std::memcmp(op.cached.data(), reference.data(), sizeof(reference)) == 0,
          "operator cache did not roll back");
}

void reject(nonlinear::IncrementState &state, CacheProbe &op, double factor,
            const Values &committed, const char *error) {
  try {
    state.advance(op, factor, [&](mfem::Vector &u) {
      op.prescribe(u, factor);
      require(u.HostRead()[0] == factor && u.HostRead()[1] == committed[1],
              "increment did not start from the committed displacement");
      require(state.displacement().HostRead()[0] == committed[0],
              "prescribed trial overwrote the committed displacement");
      u.HostReadWrite()[1] = 999.0;
      op.cache(u);
      require(op.cached[1] == 999.0, "test did not alter the trial cache");
      throw std::runtime_error(error);
    });
    throw std::runtime_error("expected increment rejection");
  } catch (const std::runtime_error &failure) {
    require(std::strcmp(failure.what(), error) == 0, failure.what());
  }
}

} // namespace

int main() {
  const mfem::Device device("cpu");
  nonlinear::IncrementState state(3);
  CacheProbe op;
  const Values initial{};
  reject(state, op, 1.0, initial, "inverted trial");
  check_state(state, op, initial, 0, 0.0);

  const Values accepted{0.5, 0.25, -0.125};
  state.advance(op, accepted[0], [&](mfem::Vector &u) {
    std::copy(accepted.begin(), accepted.end(), u.HostWrite());
    op.cache(u);
  });
  check_state(state, op, accepted, 1, 0.5);
  reject(state, op, 1.0, accepted, "Newton trial rejected");
  check_state(state, op, accepted, 1, 0.5);
  reject(state, op, -1.0, accepted, "Cancelled");
  check_state(state, op, accepted, 1, 0.5);

  const Values resumed{0.75, 0.25, -0.125};
  state.advance(op, resumed[0], [&](mfem::Vector &u) {
    op.prescribe(u, resumed[0]);
    op.cache(u);
    require(std::memcmp(u.HostRead(), resumed.data(), sizeof(resumed)) == 0,
            "following attempt did not start from the last accepted displacement");
  });
  check_state(state, op, resumed, 2, 0.75);
  std::cout
      << "PASS increment rejection restores committed displacement, load factor, count and cache\n";
}
