// SPDX-License-Identifier: MIT
#pragma once

#include "contact_friction_cuda.cuh"

#include <mfem.hpp>

namespace contact_search::device {

class CoulombBatch {
public:
  CoulombBatch() = default;
  CoulombBatch(const CoulombBatch &) = delete;
  CoulombBatch &operator=(const CoulombBatch &) = delete;
  ~CoulombBatch() {
    committed_.Delete();
    trial_.Delete();
  }

  struct Results {
    const FrictionHistory *history;
    const FrictionEvaluation *forces;
  };

  // Pack in the same order as the host samples. Committed and trial buffers
  // are distinct. The nonlinear solver owns all promotions of the trial state.
  template <typename Pack>
  Results run(std::size_t count, const Pack &pack) {
    if (count > std::size_t(std::numeric_limits<int>::max()))
      throw std::runtime_error("CUDA Coulomb batch exceeds the supported size");
    const int size = static_cast<int>(count);
    inputs_.SetSize(size);
    for (auto *history : {&committed_, &trial_})
      if (size > history->Capacity()) {
        history->Delete();
        history->New(size);
      }
    output_.SetSize(size);
    auto *inputs = inputs_.HostWrite();
    auto *committed = mfem::HostWrite(committed_, size);
    for (int i = 0; i < size; ++i)
      pack(i, inputs[i], committed[i]);
    status_.HostWrite()[0] = 0;
    auto code = evaluate_friction_batch(inputs_.Read(), mfem::Read(committed_, size), mfem::Write(trial_, size),
                                                   output_.Write(), size, status_.ReadWrite());
    if (code == cudaSuccess)
      code = cudaStreamSynchronize(nullptr);
    if (code != cudaSuccess)
      throw std::runtime_error(std::string("CUDA Coulomb batch failed: ") + cudaGetErrorString(code));
    if (status_.HostRead()[0] != 0)
      throw std::runtime_error("CUDA Coulomb batch contains an invalid sample");
    return {mfem::HostRead(trial_, size), output_.HostRead()};
  }

private:
  mfem::Array<FrictionInput> inputs_;
  mfem::Memory<FrictionHistory> committed_, trial_;
  mfem::Array<FrictionEvaluation> output_;
  mfem::Array<int> status_{1};
};
} // namespace contact_search::device
