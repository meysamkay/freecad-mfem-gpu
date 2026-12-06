// SPDX-License-Identifier: MIT
#include "thermoelastic.hpp"

#include <fstream>
#include <iostream>

int main(int argc, char **argv) {
  try {
    if (argc != 2)
      throw std::runtime_error("Expected one curved Tet10 fixture");
    std::ifstream source(argv[1]);
    const auto job = job_reader::read(source);
    const int n = job.input.at("nodes").size();
    const thermoelastic::Blocks blocks(job, 0.0002, 0.013, 0.021, 300., 0.25);
    thermoelastic::State state(n), old(n), load(n), direction(n);
    for (int i = 0; i < 3 * n; ++i) {
      state.u[i] = 0.001 * std::sin(0.9 * i);
      old.u[i] = 0.0001 * std::cos(0.8 * i);
      load.u[i] = std::sin(0.7 * i);
      direction.u[i] = 0.004 * std::cos(0.6 * i);
    }
    for (int i = 0; i < n; ++i) {
      state.theta[i] = 4. * std::sin(0.2 * i);
      old.theta[i] = 2. * std::cos(0.3 * i);
      load.theta[i] = 0.01 * std::cos(i);
      direction.theta[i] = std::sin(0.4 * (i + 1));
    }
    constexpr double step = 1e-4;
    auto matrix = blocks.tangent();
    matrix.Finalize();
    double errors[2]{}, couplings[2]{};
    for (int block = 0; block < 2; ++block) {
      thermoelastic::State v(n);
      if (block == 0)
        v.u = direction.u;
      else
        v.theta = direction.theta;
      auto plus = state, minus = state;
      plus.u.Add(step, v.u);
      plus.theta.Add(step, v.theta);
      minus.u.Add(-step, v.u);
      minus.theta.Add(-step, v.theta);
      auto difference = blocks.residual(plus, old, load, false);
      const auto other = blocks.residual(minus, old, load, false);
      difference.u -= other.u;
      difference.theta -= other.theta;
      mfem::Vector packed(4 * n), tangent(4 * n);
      std::copy_n(v.u.GetData(), 3 * n, packed.GetData());
      std::copy_n(v.theta.GetData(), n, packed.GetData() + 3 * n);
      matrix.Mult(packed, tangent);
      for (int i = 0; i < 4 * n; ++i) {
        const auto &field = i < 3 * n ? difference.u : difference.theta;
        const double fd = field[i < 3 * n ? i : i - 3 * n] / (2. * step);
        errors[block] = std::max(errors[block], std::abs(fd - tangent[i]));
        if ((i < 3 * n) == (block == 1))
          couplings[block] = std::max(couplings[block], std::abs(tangent[i]));
      }
    }
    if (!(std::max(errors[0], errors[1]) < 1e-8 && std::min(couplings[0], couplings[1]) > 1e-6))
      throw std::runtime_error("Curved coupled tangent or cross-block check failed");
    std::cout << "PASS curved Tet10 displacement/temperature directional errors " << errors[0]
              << "/" << errors[1] << "; nonzero cross actions " << couplings[0] << "/"
              << couplings[1] << '\n';
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
