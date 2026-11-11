# Delivery status

## Implemented and verified

- Real separately executed MFEM 4.8 C++ solver and versioned JSON contract.
- CPU-only and CUDA builds using project-local dependencies.
- P1 tetrahedral compressible neo-Hookean finite-strain equilibrium.
- Incremental Newton, line search, matrix-free analytic tangent, CG/Jacobi.
- MFEM CUDA residual, tangent, preconditioner, contact and vector kernels.
- Frictionless infinite rigid-plane contact with area-weighted nodal penalty.
- Material, displacement, dead surface load, contact and solver task-panel settings.
- Native fixed-constraint and single FEM material import; explicit unsupported-input errors.
- QProcess progress/logs/cancellation; unique retained run directories.
- Displacement, element/nodal Cauchy stress, nodal von Mises/principal visualization.
- CPU/GPU analytic benchmarks, tangent checks, measured timing, failure tests.
- FreeCAD document persistence, CAD face export, native GUI solve and cancellation.

## Known limitations / future work

- No deformable-body contact, self-contact, friction, mortar, curved/moving planes.
  Tribol is a verified candidate, not an implemented dependency.
- One homogeneous material; no plasticity, dynamics or mixed incompressible formulation.
- Linear tetrahedra only. No mesh generator bundled; use FreeCAD/Gmsh.
- Fixed load increments; no automatic cutback, restart or arc-length continuation.
- CG/Jacobi is modest and can fail for ill-conditioned/indefinite systems.
  Preconditioning and nonlinear robustness need work for larger difficult models.
- Native pressure/force/displacement constraints beyond fixed constraints are
  explicitly rejected; use the add-on's face-based boundary commands.
- Initial local bounds checks do not replace complete topology/quality validation.
- Only Arch Linux/FreeCAD 1.1.4/RTX 3060 CUDA tested. HIP, Windows, macOS untested.
- Package is source + reproducible scripts; CUDA binaries require this local
  dependency layout. No public distribution or global add-on install performed.
- Experimental engineering software, not production-qualified. Mesh/penalty
  convergence, broader mechanics validation and human usability testing remain.

## Entry points

Read README.md; run LaunchMFEM.FCMacro for a working example. Numerical evidence
and precise timing limitations are in docs/VALIDATION.md. The full original
mandate remains in PROJECT_BRIEF.md. PLAN.md records completed milestones.
