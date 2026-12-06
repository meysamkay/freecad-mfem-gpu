// SPDX-License-Identifier: MIT
#pragma once

#include <memory>
#include <mfem.hpp>
#include <stdexcept>
#include <string_view>

namespace linear_solve {

enum class Method { cg, minres, gmres };

inline Method parse_method(std::string_view name) {
  if (name == "cg")
    return Method::cg;
  if (name == "minres")
    return Method::minres;
  if (name == "gmres")
    return Method::gmres;
  throw std::runtime_error("solver.linear_method must be cg, minres or gmres");
}

// The caller selects the method from the constrained tangent's symmetry and definiteness.
inline std::unique_ptr<mfem::IterativeSolver> make_solver(Method method) {
  switch (method) {
  case Method::cg:
    return std::make_unique<mfem::CGSolver>();
  case Method::minres:
    return std::make_unique<mfem::MINRESSolver>();
  case Method::gmres:
    return std::make_unique<mfem::GMRESSolver>();
  }
  throw std::runtime_error("unsupported linear solver method");
}

} // namespace linear_solve
