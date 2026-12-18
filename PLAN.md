# Implementation plan

## Resume checkpoint for force-controlled contact · 2026-12-18

Reproduced the reported 0.202039 GMRES residual on the original 3,160-node
Tet10 job. The native force exported as −10 N along Z. The open 0.01 mm
gap left the punch with no stiffness against that force. The new shared
Tet4 and Tet10 starting estimate translates the loaded solid into contact
on eligible planar pairs. It leaves the reference geometry, force, supports,
GMRES limit and tolerances unchanged. For a completely free punch under
balanced normal loading the Newton correction can limit the two tangential
translations and spin. The full physical residual must still converge.

Both CPU and CUDA checkout binaries are rebuilt. The installed workbench
points to this checkout. The separate CPU and SM86 CUDA package is in
`dist/fem-force-6knHHR/MFEM-Solid-0.1.0-cuda`. It uses the original
portable examples. Preserve the user's customized documents and backups
in `examples`. The original NativeContact.FCStd checksum still matches.

The evidence directory is `results/force-contact-XiJQgB`. Its
`verify-XJ40bd` subdirectory contains the four reopened, solved copies
named `NativeForceContact-{guided,free}-{cpu,cuda}.FCStd`, a GUI report
and `force-balance.csv` with the eight accepted increments.
The exported jobs match the failed inputs. Both increments converged, with
5 N and 10 N axial contact force, a final 10 N support reaction, 0.0309000025 mm
maximum travel and 0.001 mm penetration. Peak GMRES counts were 292/280
for guided CPU/CUDA and 376/333 for free CPU/CUDA. The packaged binaries
also solved all four jobs and restored displacement and history exactly
from checkpoints.

The core CUDA checks, CPU and CUDA FEM model suite, packaged FreeCAD
registration and CalculiX comparison passed. The force regression in
`tests/check_force_contact.py` also checks a loaded master along X,
reversed loading, disjoint faces, excessive separation and an unsupported
side load. See section 7 of `docs/USER_GUIDE.md` for guide placement.
Prefer physical X/Y guides with Z free for vertical compression.
Completely unguided frictionless bodies can still fail on nonmatching
meshes. The solver rejects unresolved force imbalance. If extending this
case, use `smallfree-cpu.json` and `zerofree-cpu.json` in the evidence
directory and retain the original force balance checks.

## Resume checkpoint for CUDA Tet10 convergence · 2026-12-17

Reproduced the two original CUDA GMRES failures on the 3,160-node and
16,261-node two-block meshes. The matrix-free path had no preconditioner.
Both inputs now converge in the installed FreeCAD Job Control using the
original two increments, original tolerances and 1,000-iteration limit.
The maximum GMRES counts were 293 and 482. The per-side contact force
was about 9.567397 N in both. Maximum CPU to CUDA displacement differences
were below 1e-14 mm on these inputs. The 16,261-node document in examples
was customized by the user. Keep it and the original backup unchanged.

The device operator evaluates its deformed diagonal and distributes its
quadrature work across threads. GMRES applies a degree-four Chebyshev
preconditioner to the constrained bulk, keeping the contact contribution
in the full operator. The solver records linear iteration counts, responds
to cancellation during GMRES and reports the residual if the limit is hit.
The bridge imports the FreeCAD contact module only when exporting a model.

Both checkout executables were rebuilt. The CPU and SM86 CUDA bundle is
under `dist/fem-cuda-contact-zTtfKz` with the original portable examples.
The exact input copies, CPU references, cancellation, contact and GUI
checks are in `results/tet10-cuda-gmres-pAKbUe`. The two solved documents
are in its `verify-lhnJA1` directory. The GUI verified that their exported
jobs match the failed originals before and after saving and reopening.
Run `MFEM_TEST_NETGEN=1 MFEM_TEST_REFINED=1 bash scripts/test_fem_models.sh cpu cuda`
to include the larger Gmsh case. The command-line checks are in
`bash scripts/test.sh cuda`. No automatic restart was created.


## Resume checkpoint for built-in contact · 2026-12-17

The working tree includes the native FEM workbench integration below and the
new contact changes. Nothing has been committed. The active FreeCAD add-on
points to this checkout. Restart FreeCAD after changing the Python code.
Leave the user's existing NativeCantilever document and backup alone.

Open [NativeContact.FCStd](examples/NativeContact.FCStd) in FEM. Double-click
Solver MFEM and use Check model, Run Solver and Contact results. The example
contains a real Fem::ConstraintContact, second-order Gmsh mesh, stock material,
fixed base, imposed displacement and saved results. See the
[contact guide](docs/USER_GUIDE.md#7-native-contact) for the supported law,
zero-gap meshing and limitations.

Tet10 now automatically selects the nonlinear solver for active stock contact.
CPU and CUDA support multiple Tri6 facets per side and multiple interfaces,
including friction histories keyed by interface, slave facet and quadrature
point. A shared-edge projection closes gaps between adjacent normal footprints.
CUDA keeps contact search and projection on the host. The example, tests,
documentation and solver changes are local. Binary bundles are under
`dist/fem-contact-viqXuo`.

Verification in `results/contact-verify/` includes the model suite
(`MFEM_TEST_NETGEN=1 bash scripts/test_fem_models.sh cpu cuda`, 32 passes),
FreeCAD 1.1.4 CPU and packaged CUDA workbench and reopen tests
(`guicpu.log` and `guicudapkg.log`), CPU friction reversal and restart,
and CPU/CUDA independent multi-pair results. The original
difficult Gmsh job (`gui.job.json`) converged on both devices after the seam
fix. The original Netgen job in
`results/native-contact-lvashdgk/run-03efc01aef22/job.json` converged with
14,200 active points, 9.56736 N and two steps (`densecone.json`). Earlier
failed runs and a stopped superseded cutback run predate that fix.

If continuing, check `git status --short` first. A useful follow-up is
a dedicated small deterministic crease regression, followed by broader
validation on highly curved sliding surfaces. No restart task was scheduled.

## Resume checkpoint for native FEM integration · 2026-12-16

Native FEM integration is implemented and tested in the working tree on
`main` at base `05b3bb0`. The edits and new files are local and uncommitted.
Start a later session by checking `git status --short` and this checkpoint.
Read [the guide](docs/USER_GUIDE.md) for the current workflow and known limits.
The older milestones below describe the original solver.

- In FreeCAD 1.1.4 use **FEM → Solve → Solver MFEM**. The local user module
  `~/.local/share/FreeCAD/v1-1/Mod/MFEM` links to this checkout's `addon`.
  Restart FreeCAD to reload the Python add-on. No user preference changes
  or source tree patches to FreeCAD are needed.
- Open `examples/NativeCantilever.FCStd`. Double-click **Solver MFEM**
  for Job Control or select it and choose **Solve → Run Solver**.
  The example contains native objects and a solved result. Expected
  support reaction in N is (−8, 0, 0.00314).
- Both local solver builds are current. Fresh CPU and CUDA packages are in
  `dist/fem-integration-bTHa5j/`. Each contains the example, icon and runtime.
  All 128 entries in the adjacent `SHA256SUMS` verified. These development
  packages differ from the historical frozen candidate.
- The test profiles in `results/fem-workbench-3jxmcM` (checkout),
  `results/fem-workbench-CcZxLZ` (CPU package) and
  `results/fem-workbench-nYdxW6` (CUDA package) passed menu/toolbar,
  active analysis, empty model, Job Control, standard Run Solver, cancel,
  result preferences, save/reopen and bundled example checks.
  CalculiX and MFEM used the same quadratic model. Maximum displacement
  difference in the checkout check was 5.17e-11 mm across 621 nodes.
- All 21 checks in `results/native-checkout-models.log` passed, including
  first- and second-order meshes, Gmsh, Netgen, imported meshes, native
  contact, pressure, gravity, edge and point forces, nonlinear restart,
  failure handling and cancellation. The existing CPU/CUDA suite passed
  in `results/native-suite-ktJXlG/numerics.log`. A separate 417-node curved
  Tet10 import preserved displacement and stress exactly on reopen. The
  bundled example also ran headlessly without changing the source FCStd.

### Recheck after further changes

Run from the checkout. The GUI tests use isolated profiles. Gmsh is available
at `../.tools/gmsh/bin/gmsh` on this host. For a rebuild, local CMake is in
`deps/build-tools/usr/bin` and its libraries are in `deps/build-tools/usr/lib`.

```sh
bash scripts/test.sh cuda
MFEM_TEST_NETGEN=1 bash scripts/test_fem_models.sh cpu cuda
bash scripts/test_native_fem.sh
bash scripts/test_native_fem.sh dist/fem-integration-bTHa5j/MFEM-Solid-0.1.0-cpu
MFEM_TEST_DEVICE=cuda bash scripts/test_native_fem.sh dist/fem-integration-bTHa5j/MFEM-Solid-0.1.0-cuda
```

### Scope for follow-up

No failing checks are pending. FreeCAD's built-in default-solver preference
for **New Analysis** still lists its original solvers. The installed add-on
extends the Solve menu and toolbar. If further integration is requested,
check upstream support for registering third-party defaults before changing
that behavior. Other limits are in [STATUS.md](STATUS.md). No automatic
next-session task has been scheduled.

## Original implementation plan

1. Discover hardware, FreeCAD APIs and upstream MFEM/contact support; pin dependencies.
2. Build isolated MFEM and a separate native solver with a versioned JSON contract.
3. Implement first-order tetrahedral finite-strain compressible neo-Hookean mechanics, incremental Newton solves, matrix-free tangent, and frictionless rigid-plane penalty contact. Use MFEM device kernels for element residual/tangent and iterative algebra; CPU fallback.
4. Integrate FreeCAD FEM mesh export, material/constraint settings, asynchronous process execution, logs/cancel and displacement visualization in a task panel.
5. Validate analytic homogeneous deformation, nonlinear equilibrium, contact reactions/penetration, malformed jobs and CPU/GPU agreement. Exercise FreeCAD end to end.
6. Deliver reproducible build, examples, API/user documentation and honest capability/status report.

## Initial discovery
- NVIDIA RTX 3060 12 GB, driver 615.78.08; AMD integrated graphics also present.
- FreeCAD and C++/CMake installed. CUDA compiler not on PATH; investigate isolated toolkit.
- Prefer external executable to avoid FreeCAD Python/C++ ABI coupling.
- Scope first release to linear tetrahedral meshes and frictionless rigid plane. General deformable contact and friction are later milestones; assess Tribol upstream.

## Progress
- [x] Read mandate and inspect initial hardware.
- [x] Dependencies and verified architecture
- [x] Native solver
- [x] FreeCAD workflow
- [x] Numerical and GPU validation
- [x] Documentation and delivery

## Completed delivery (2026-11-11)

Implemented the planned initial nonlinear/rigid-plane scope, not just scaffolding.
MFEM 4.8 is pinned; CPU and CUDA binaries built and numerical tests passed.
Actual RTX 3060 benchmark: 82,944 tets, 46,875 DOFs, CPU 29.44 s versus CUDA 2.54 s
(two-run medians, serial CPU baseline). Native FreeCAD GUI solve/cancel and rendered
results passed, as did save/reopen and CAD-face export. Full evidence and remaining
scope are in docs/VALIDATION.md and STATUS.md. General body-to-body contact, friction,
automatic cutback and broader production validation remain subsequent milestones.
