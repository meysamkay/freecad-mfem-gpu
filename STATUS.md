# Delivery status

## Native FEM integration

The current checkout adds **Solve → Solver MFEM** beside Elmer in the
FreeCAD FEM workbench. The standard **Solver Job Control** and **Run Solver**
commands use the selected MFEM solver. The [user guide](docs/USER_GUIDE.md)
covers the built-in mesh, material, support, load, contact and result objects,
including analysis modes and limitations by element type.

Validated in FreeCAD 1.1.4 on Linux with Python 3.14 and Qt 6. The local
CUDA build uses an RTX 3060 (SM86). These are development tests, with
no production qualification or verification of other platforms.

- [GUI regression](scripts/test_native_fem.sh) starts a clean profile with
  the add-on, checks menu and toolbar registration after workbench switches,
  creates a solver in the active analysis alongside CalculiX, and exercises
  both solve paths, native results and reopening a saved FCStd.
- [CalculiX comparison](tests/check_native_ccx.py) uses the same second-order
  mesh, material, fixed support, force, pressure and gravity. The maximum
  nodal displacement difference was below 1e-9 mm on the test beam.
- [Native load checks](tests/check_native_workflow.py) cover CPU and CUDA
  Gmsh meshes, import from a plain FemMesh, linear hybrid solid pressure and
  self-weight, native contact force, and invalid model diagnostics.
- [Nonlinear Tet10 checks](tests/check_tet10_nonlinear_cli.py) verify load
  scaling, affine response, cutbacks and exact checkpoint restart.
- [Panel lifecycle tests](tests/check_solver_panel_lifecycle.py) exercise
  failed launches, cancellation, stale model detection and result retention.

FreeCAD integration uses the [workbench manipulation API](https://github.com/FreeCAD/FreeCAD/pull/10933).
The tested FreeCAD 1.1 installation also needed a VTK import guard. On
FreeCAD 1.1.4 with Python 3.14 a standalone viewer test reproduced a crash
during document close. For MFEM results on this combination the add-on
keeps the Python viewer wrapper alive through Qt widget destruction.
See the [FreeCAD viewer destructor](https://github.com/FreeCAD/FreeCAD/blob/1.1.4/src/Gui/View3DInventorViewer.cpp#L769-L772).

The [candidate capability matrix](docs/CANDIDATE_CAPABILITIES.md) documents
the earlier frozen package. The original implementation below records that
earlier scope. Follow the current user guide for new models.

## Initial implementation and validation

- Real separately executed MFEM 4.8 C++ solver and versioned JSON contract.
- CPU-only and CUDA builds using project-local dependencies.
- P1 tetrahedral compressible neo-Hookean finite-strain equilibrium.
- Incremental Newton, line search, matrix-free analytic tangent, CG/Jacobi.
- MFEM CUDA residual, tangent, preconditioner, contact and vector kernels.
- Frictionless infinite rigid-plane contact with area-weighted nodal penalty.
- Planar small-sliding contact between two deformable bodies, with equal/opposite
  GPU contact forces, analytic tangent and an editable FreeCAD face-pair selector.
- Material, displacement, dead surface load, contact and solver task-panel settings.
- Native fixed/constant displacement/surface force and single FEM material import; explicit unsupported-input errors.
- QProcess progress/logs/cancellation; unique retained run directories.
- Displacement, element/nodal Cauchy stress, nodal von Mises/principal visualization.
- CPU/GPU analytic benchmarks, tangent checks, measured timing, failure tests.
- FreeCAD document persistence, CAD face export, native GUI solve and cancellation.

## Current limits

- Static solid mechanics. No beam or shell formulation, plasticity, dynamics,
  or thermal coupling in this workflow. Load directions and pressures use
  the reference configuration.
- Tet4 uses one homogeneous material. Second-order tetrahedra and linear
  bricks, wedges and pyramids accept region assignments. Higher-order
  bricks are outside the FreeCAD bridge.
- Native contact requires a linear penalty, no adjustment and separate
  meshed surfaces. Tet4 and Tet10 support multiple native pairs on CPU
  and CUDA. Active FEM Contact automatically enables nonlinear Tet10
  with multi-facet Tri6 surfaces. Search and projection run on the host.
  The FEM GUI restricts explicit nonlinear Tet10 without native contact
  and mixed linear meshes to CPU.
- FreeCAD's New Analysis default-solver preference remains unchanged.
  Select Solver MFEM from the Solve menu after activating the analysis.
- Check model validates inputs and checks rigid modes for solids without
  contact. It does not establish mesh convergence, contact stability or the
  physical suitability of the selected constitutive law.

For numerical evidence and timing limitations see [validation](docs/VALIDATION.md).
The original mandate is in [PROJECT_BRIEF.md](PROJECT_BRIEF.md).
