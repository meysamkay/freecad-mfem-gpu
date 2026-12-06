# Architecture and numerical formulation

The add-on executes a separate C++ MFEM program through Qt QProcess. FreeCAD's
Python and OCCT ABI are independent of the solver compiler, CUDA and MFEM ABI.
The JSON job/result contract is versioned. Each GUI solve creates a unique
run directory containing its job, log, and accepted result or explicit failure.
The solver never edits a FreeCAD document. Results are imported on the GUI thread.

## Finite elements and material

MFEM 4.8 constructs and orients the tetrahedral mesh, H1 finite-element space,
and physical shape gradients. Displacements use three interleaved components
per vertex. Four-node tetrahedra have constant deformation gradient, so one
constant evaluation per element exactly integrates the homogeneous material
energy. This is a custom device operator, not an assertion that MFEM's stock
HyperelasticNLFIntegrator supports GPU partial assembly.

Compressible neo-Hookean energy per reference volume:

    W(F) = mu/2 (F:F - 3) - mu ln(J) + lambda/2 ln(J)^2
    J = det(F), F = I + grad(u)
    P = mu F + (lambda ln(J) - mu) F^{-T}

The residual is the volume integral of P grad(N), minus applied nodal loads,
plus contact forces. The matrix-free tangent is the analytic derivative of P:

    dP = mu H + lambda tr(F^{-1} H) F^{-T}
         - (lambda ln(J) - mu) F^{-T} H^T F^{-T}

All element residual, tangent and diagonal-preconditioner calculations use
MFEM `forall`, `Vector` memory management and `AtomicAdd`. CUDA builds compile
these kernels with nvcc. MFEM CG and vector operations use the selected device.
A diagonal (Jacobi) preconditioner is recomputed for each Newton iteration.
The tangent is tested independently against centered finite differences.

The load and prescribed displacement ramp linearly through fixed increments.
Newton iterations use a residual-decrease backtracking line search. Nonpositive
J trials are rejected; prescribed increments that invert a tet fail explicitly.
There is no automatic load-step cutback, arc-length method or indefinite linear
solver. CG is appropriate for the stable, constrained cases validated here;
loss of positive definiteness/rigid modes may fail. No unconverged result is
reported as accepted. Failure currently returns an error without restart data.

## Contact

Rigid-support mode uses one fixed infinite plane. Its normalized normal n points
into the admissible half-space `n dot x >= offset`. Candidate exterior face nodes
are chosen explicitly. Analytic node-to-plane gap evaluation is the entire search:

    g_i = n dot (X_i + u_i) - offset
    E_contact = 1/2 sum_i k A_i min(g_i,0)^2

A_i is one third of each incident selected reference triangle area. The residual
adds `k A_i min(g_i,0) n`; the active tangent adds `k A_i n n^T` when g_i<0.
Plane projection, active-set tests and contact tangent execute in device kernels.
The output contact force is the force of the plane on the solid, opposite to the
contact residual. Support reactions are constrained components of the complete
residual. Thus support + contact + applied forces should balance globally.
Penalty has units N/mm^3, force N, coordinates mm, and material stress MPa.
Finite penetration is inherent: refine mesh and sweep penalty, checking reaction
and penetration. This is a nodal penalty method, not mortar, complementarity-exact
contact. Friction, curved rigid surfaces, self-contact and
moving planes are unsupported.

Deformable mode adds a four-node contact stencil: a slave node and the three
nodes of its projected reference master triangle. With fixed barycentric weights,
`g = g0 + n dot (u_slave - sum(w_a*u_master_a))`. The energy has the same penalty
form; its derivatives apply equal/opposite normal forces and a symmetric tangent
to both bodies. `solver/deformable_contact.hpp` supplies CPU/CUDA assembly and
checks at each converged step. The contact operator is assembled before
Dirichlet elimination, including master/slave cross-coupling in tangent products.
The master reaction is internal and cancels the slave reaction in global balance.

The exporter constructs reference projections on planar parallel exterior faces;
the C++ solver checks exterior master triangles and disconnected components.
There is no sliding search or normal update. One pair, one homogeneous material,
small sliding (10% of triangle altitude) and rotations up to 5° are supported.
See [Deformable contact](DEFORMABLE_CONTACT.md) for assumptions and validation.

## Host work and output

JSON I/O, mesh/gradient preprocessing, convergence decisions, line search logic,
min-J reductions read back to the CPU, and stress/result postprocessing run on CPU.
Residual/tangent/diagonal/contact/iterative vector operations run on CUDA when
selected. Each min-J check synchronizes with the host. No claim of an entirely
GPU-resident application is made.

Element Cauchy stress is `sigma = P F^T/J`. Nodal stress is a reference-volume
weighted average of incident element stresses; it is a visualization quantity
and can smooth discontinuities. FreeCAD computes von Mises and principal stresses
from these nodal tensors. Strain output, plasticity, thermal fields and multiple
materials are not implemented. P1 tetrahedra can lock near incompressibility;
Poisson ratios >=0.49 are rejected, and even values below this can be inaccurate.

## Upstream API decisions and provenance (checked 2026-11-11)

- [MFEM GPU support](https://mfem.org/gpu-support/): `forall`, explicit memory
  access intent and backend selection. Source pinned to MFEM v4.8 commit
  `a01719101027383954b69af1777dc828bf795d62`; BSD-3-Clause.
- [MFEM assembly support](https://mfem.org/howto/assembly_levels/) and
  [performance](https://mfem.org/performance/): device support is integrator-specific.
  We use an explicitly implemented P1 nonlinear operator, avoiding unsupported
  assumptions about high-order stock hyperelastic GPU assembly.
- [MFEM nonlinear examples](https://mfem.org/examples/): ex10/ex19 establish
  available nonlinear mechanics approaches, not this implementation's GPU claims.
- [FreeCAD ObjectsFem factories](https://github.com/FreeCAD/FreeCAD/blob/main/src/Mod/Fem/ObjectsFem.py),
  installed FreeCAD 1.1.4 `ObjectsFem.py`, `femresult/resulttools.py`, and
  `femobjects/result_mechanical.py`: verified factories, displacement/stress fields,
  result statistics and mesh coloring/deformation methods. FreeCAD LGPL-2.1-or-later.
- [Tribol](https://github.com/LLNL/Tribol) (MIT), and the
  [MFEM contact miniapp](https://github.com/mfem/mfem/blob/master/miniapps/contact/contact.cpp)
  provide a real path to body-to-body contact. Tribol introduces substantial
  integration/dependency and formulation work; it is assessed, not linked here.
  No Tribol/mortar capability is claimed for this release.
- nlohmann/json v3.12.0 single header, MIT, SHA256 pinned in scripts/json.sha256.
- NVIDIA CUDA 12.8.1 redistributable manifest; components SHA256 verified against
  NVIDIA's manifest. NVIDIA proprietary license terms apply to those dependencies.
- Conda-forge GCC 13.4 toolchain (GCC GPL-3 with runtime exception), exact package
  URLs in scripts/compiler-linux-64.lock. The system GCC 16 remains unchanged.

## Layout

- solver/main.cpp: MFEM operator, input validation, Newton driver and output.
- addon/mfem_freecad: document objects, bridge, Qt panels and example.
- scripts: isolated dependency/bootstrap and build tooling.
- tests: analytic mechanics, CPU/CUDA comparisons, FreeCAD persistence and GUI.
- results: real run evidence, ignored by git to avoid large generated artifacts.
