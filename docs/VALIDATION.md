# Validation report — 2026-11-11

All reported results below were produced on this machine by the implemented
solver, not by a mock/reference solver. Raw jobs, output and logs remain in
`results/validation`, `results/benchmark`, `results/freecad-test`, and GUI run folders.
Compact numerical evidence is also retained in [validation-summary.json](validation-summary.json)
and [benchmark-summary.json](benchmark-summary.json).

## Numerical tests

The analytic benchmarks use a 1 mm cube, E=1000 MPa, nu=0.3, 27 nodes and 48
linear tetrahedra, five equal load increments, force residual relative tolerance
1e-8 and absolute tolerance 1e-9 N. Independent analytic solutions use scalar
bisection in Python, not solver-internal routines.

| Test | CPU result | CUDA result | Acceptance |
|---|---:|---:|---|
| Affine finite-strain patch max error (mm) | 5.51780843239e-14 | 5.52058398995e-14 | <1e-8 mm |
| 20% tension max displacement error (mm) | 1.90680804479e-14 | 1.90680804479e-14 | <1e-7 mm |
| Tension reaction (N) | 174.929147396 | 174.929147396 | analytic 174.9291473962411 |
| Contact penetration (mm) | 0.0010744947236 | 0.0010744947236 | analytic 0.001074494723602358 |
| Contact global force imbalance (N) | 9.03810359887e-12 | 7.61701812735e-12 | <1e-6 N |
| Rigid rotation max stress (MPa) | 5.10029442636e-13 | 4.96620754497e-13 | <1e-6 MPa |

Additional passing checks:

- Small-strain uniaxial limit (1e-6 strain): reaction matches E*strain within 2e-5 relative.
- Force-controlled finite-strain tension: prescribed dead load recovers the analytic stretch.
- Consistent tangent versus centered finite differences: relative errors below 1e-7,
  including active contact. Recorded errors are around 1e-10 to 1e-11.
- Penalty sweep 1e4, 1e5, 1e6 N/mm³: penetration decreases from approximately
  0.00972906 to 0.00107449 to 0.000108593 mm on both devices.
- Positive Jacobians throughout accepted solutions. Analytic Cauchy stress verified.
- Rejected schema version, backend, out-of-range connectivity, invalid Poisson ratio,
  and deliberately exhausted Newton iteration budget; failures return explicit errors.
- A real CUDA process was cancelled at a Newton iteration boundary and returned
  status `cancelled` without accepted displacement.

## Measured CPU/CUDA performance

Hardware: AMD Ryzen 5 8600G (6 cores/12 threads), NVIDIA RTX 3060 12 GB,
NVIDIA driver 615.78.08. MFEM 4.8, CUDA 12.8.93, isolated GCC 13.4, double
precision, serial CPU backend. This compares **single-thread CPU** and CUDA using
the same executable, operator and solver settings. It is not a comparison against
an optimized multithreaded solver. Both run on a desktop with other applications.

Tension at 20% prescribed stretch, five increments, Jacobi-preconditioned CG,
rtol=1e-8, atol=1e-9 N. Each entry is the median of two fresh-process runs.
Timing includes device startup, JSON reading, mesh setup, solve and stress
postprocessing; excludes result JSON serialization. No warmed timing or tuning
was substituted for these observations.

| Tetrahedra | Nodes / DOFs | CPU (s) | CUDA (s) | CPU/CUDA ratio |
|---:|---:|---:|---:|---:|
| 384 | 125 / 375 | 0.01609 | 0.17792 | 0.09 |
| 10,368 | 2,197 / 6,591 | 1.59782 | 0.46381 | 3.45 |
| 82,944 | 15,625 / 46,875 | 29.44174 | 2.53629 | 11.61 |

Small meshes are slower on CUDA. The largest measured case is about 11.6 times
faster than this serial CPU baseline; broader speedup claims are not justified.
The maximum displacement differences for all three benchmark sizes are retained
in the JSON evidence (well below the required 1e-7 mm). MFEM reports `cuda,cpu`
and CUDA memory for GPU runs; the element/contact kernels are compiled with nvcc
and execute through MFEM's CUDA backend. CPU/GPU parity tests caught and led to
fixing an actual memory synchronization defect before acceptance.

## FreeCAD integration

Verified against FreeCAD 1.1.4 (revision 45040), Python 3.14.8, Qt 6:

- Native FEM mesh export, real solver execution, result import, save/reopen,
  and restored solver/boundary properties for tension and contact.
- CAD face lookup on a Part box, native fixed constraint export, area-weighted
  surface forces, and rejection of unsupported boundary types.
- Native FreeCAD application loads `InitGui.py`, activates the MFEM workbench,
  runs the task panel's QProcess with CUDA, reaches 100% progress, imports
  displacement/stress, and saves the document and rendered viewport.
- The actual GUI cancel action stops an ongoing CUDA job; report confirms
  `Cancelled. No result imported.` and an empty accepted-result path.
- Rendered output was inspected; reversed example tetrahedra that caused holes
  in FreeCAD visualization were corrected to positive orientation.

![Verified deformed mesh colored by displacement](example-result.png)

The initial offscreen Qt/Python harness had no usable OpenGL context; a separate
embedded-Python GUI harness completed but crashed during Qt teardown. These are
recorded in results/gui-*.log and are **not** counted as clean GUI passes. Native
FreeCAD launches with an isolated project-local configuration and XCB software
rendering completed cleanly, including CUDA solver execution. No desktop/system
configuration was changed. Native test evidence: results/native-gui-report.json,
results/native-cancel-report.json and results/native-gui.FCStd. Human mouse-driven
usability testing was not performed; GUI tests invoked actual panels and signals.

## Limits of validation

The analytic tests cover homogeneous finite strain, objectivity, contact penalty,
reaction balance and consistent derivatives, not arbitrary industrial assemblies.
No mesh-convergence study of bending/stress concentrations, general large sliding,
indefinite buckling, nearly incompressible response, or certification is claimed.
The rigid-plane method is experimental. General contact and friction remain future
work. See ARCHITECTURE.md for mathematical and execution limits.

## Two deformable bodies — 2026-11-19

`bash scripts/test.sh cuda` passes the existing CPU/CUDA mechanics, cancellation,
FreeCAD bridge and rigid-contact tests plus the new `tests/deformable_contact.py`.
The two-body suite verifies a uniaxial neo-Hookean reference solution,
equal/opposite interface forces, deformation of both bodies, contact opening,
nonmatching meshes, translated/rotated reference configurations, frictionless
small tangential slip, invalid weights/self-contact and excessive-slip rejection.
The analytic force is 10.027207789602 N; CPU/CUDA results agree to better than
10⁻⁹ N, with directional tangent relative errors below 3 × 10⁻¹¹.

`examples/DeformableContact.FCMacro` was run through FreeCAD MCP, using native
Gmsh and FEM boundary objects and the same combined mesh for MFEM and CCX.
Both converged; contact force differs by 0.2274%. The lower interface moves
approximately −0.009995 mm in both solvers. This is a small-strain cross-check
of differing material/contact formulations, not a convergence study.

The new GUI mode was accepted, saved, reopened and exported successfully.
A real solve from `SolverPanel` then automatically opened the native result
viewer, hid both undeformed CAD bodies and showed the combined result mesh.
Reports, example document and screenshots are in
`results/deformable-contact-example/`; see [the formulation and limits](DEFORMABLE_CONTACT.md).

## Contact face editor and automatic results — 2026-11-18

`tests/contact_faces.py` checks face-derived planes, moved and rotated supports,
saved references, curved/self-contact rejection, rejection of a meshed rigid
master, and the single-plane restriction. The existing CPU and CUDA numerical
regressions, cancellation, native constraints and FreeCAD export checks pass.

`tests/contact_gui.FCMacro` was executed through FreeCAD MCP in the live GUI.
It checks viewport and dropdown selection, Cancel preserving objects and
visibility, invalid support rejection before committing, an editable contact
after save/reopen, and a real CUDA contact solve automatically opening native
result controls with displacement selected. The source body and original mesh
are hidden and the rigid support remains visible. Evidence is saved in
`results/contact-gui-test/report.json` and `auto-results.png`.

## Native constraint continuation — 2026-11-14

`bash scripts/test.sh` passed after completing native constant translational
 displacement and surface force export. `tests/native_constraints.py` runs a
real CPU solve with native displacement constraints, checks mesh discovery,
force direction normalization and total component forces, suppression, and
rejection of zero directions, custom amplitudes, spatial formulas and flow
coupling. The CPU mechanics suite and FreeCAD save/reopen and CAD face tests
also passed. CUDA and GUI tests were not rerun for this bridge-only change.


Native solver menu registration was verified in a separate FreeCAD GUI process:
MFEM appears beside the built-in solvers, targets the active analysis in a
multi-analysis document, and supports standard edit/job control. The test
process disabled the broken system VTK optional NumPy override registration
(`KeyError: float32`); this is a test accommodation, not a system fix.
The CPU and headless FreeCAD regression suite also passed.
