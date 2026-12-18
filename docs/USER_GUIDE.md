# Using MFEM in the FreeCAD FEM workbench

## 1. Install and find the solver

Close FreeCAD. Install **one** copy in the `Mod` folder of your active
profile. To locate the profile in the FreeCAD Python console, use
`App.getUserAppDataDir()`. On the tested Linux system the module folder
is `~/.local/share/FreeCAD/v1-1/Mod`.

- For a checkout, [build the solver](../README.md#build-reproducibly),
  then link `addon` as `Mod/MFEM`. Keep the checkout and build folders
  together so automatic executable selection can find them.
- For a binary package built from this source, copy the entire
  `MFEM-Solid-…` directory into `Mod`. Preserve its `runtime` folder.
  The CUDA package includes the CPU runtime. The frozen candidate predates
  this workflow. Rebuild both the add-on and runtime together when updating.

To make a new package from completed builds, choose an empty output directory.
Run one of these commands from the checkout.

```sh
bash scripts/package_binary.sh dist/native build-cpu
bash scripts/package_binary.sh dist/native build-cpu build-cuda
```

Start FreeCAD and select **FEM**. Use **Model → New Analysis** or activate
an existing analysis by double-clicking it. Choose **Solve → Solver MFEM**
or its blue M toolbar button. The command adds **SolverMFEM** to the active
analysis and selects it. Keep CalculiX or Elmer if you want to compare
solvers. Select the solver you want to run in the model tree.

![FreeCAD Solve menu with Solver MFEM selected below Elmer](images/mfem-solve-menu.png)

The separate **MFEM Solid** workbench is optional. Its **Nonlinear example**
uses the original solver material fields. New solvers created in FEM expect
a standard solid material.

To try a complete model right away, open
[examples/NativeCantilever.FCStd](../examples/NativeCantilever.FCStd).
Double-click **Solver MFEM**, then **Check model** and **Solve**. The file
already contains the quadratic mesh and combined loads from section 6.
Save a copy before experimenting with different settings.

## 2. Prepare a mesh

Select the solid and use the normal FEM **Mesh** commands for Gmsh or
Netgen. Generate a volume mesh and check that it appears under the analysis.
If the analysis has one active input mesh, MFEM finds it even if you added
the solver first. With multiple meshes, select one before creating the
solver or choose it in the **Mesh** field in Job Control.

| Mesh | Analysis setting | Device | Material assignment |
| --- | --- | --- | --- |
| Tet4 | Default, finite-strain neo-Hookean | CPU or CUDA | One homogeneous solid material |
| Tet10 | Default without contact, linear elastic | CPU or CUDA | One material or solid regions |
| Tet10 | Default with FEM Contact, nonlinear neo-Hookean | CPU or CUDA | One material or solid regions |
| Tet10 | Nonlinear Tet10, neo-Hookean | CPU | One material or solid regions |
| Hex8 | Default, linear elastic | CPU or CUDA | One material or solid regions |
| Wedge6, Pyramid5 and mixtures with Hex8 | Default, linear elastic | CPU | One material or solid regions |

The choice of element order changes the default constitutive model.
For a small-strain comparison with a linear solver, use **second-order**
tetrahedra and **Default**. For a first-order finite-strain example, use
Tet4. Shells, beams, Hex20 and Hex27 are outside this FreeCAD workflow.
Regenerate the mesh after changing the geometry.

## 3. Add the material and loads

Use **Model → Materials → Solid Material**. Enter a positive Young's modulus
with units and a Poisson ratio greater than −1 and below 0.5 (below 0.49
for Tet4). Supply a positive density for self-weight. For a homogeneous
part, leave the material references empty. With multiple materials, assign
complete non-overlapping solids. At most one unassigned material can cover
the remaining regions. Standard cards supply elastic properties and density.
Selecting a card does not enable plasticity or thermal coupling.

Use **Model → Mechanical Boundary Conditions and Loads** to constrain and
load the model. Alternatively, double-click the solver, choose
**Add FEM object…**, finish FreeCAD's editor and return to the solver.
The panel summarizes the objects in the analysis. Suppressed objects are
excluded from the solve.

| Native FEM object | Effect |
| --- | --- |
| Fixed | Locks all translations on the selected faces, edges or vertices. |
| Displacement | Prescribes the selected X, Y and Z translations, including nonzero values. Leave unconstrained directions and rotations free. |
| Force | Applies one **total** force in the resolved FreeCAD direction, including reversal. Choose vertices, edges or exterior faces. Use separate objects for different kinds of selection. |
| Pressure | Applies pressure to exterior faces. Positive pressure acts inward. Use **Reversed** to pull outward. |
| Self-weight | Applies gravity to the whole mesh using the material density, direction and acceleration. |
| Contact | Uses a linear penalty on two meshed sides. See the contact limits below. |

Forces are shared equally among selected vertices, or distributed by
reference length or area with the element shape functions. Pressure and
gravity use the undeformed mesh. The loads scale with the nonlinear load
factor. Follower pressure, spatial displacement formulas, rotational DOFs,
custom amplitudes and flow coupling are unsupported. The exporter converts
FreeCAD quantities to mm, N and MPa.

## 4. Check and solve

Double-click **SolverMFEM** or select it and choose **Solve → Solver Job
Control**. Check the mesh counts, material, restraints and loads. Start
with **CPU**. **CUDA** requires a compatible NVIDIA GPU and a CUDA build.
The packaged GPU runtime targets SM86.

![Solver Job Control for the supplied cantilever model](images/mfem-job-control.png)

- **Check model** validates the exported model without launching a solver.
  Resolve missing inputs, stale references and conflicting displacements.
  Every free solid needs enough restraint to prevent rigid translation
  and rotation. Contact models require a separate stability assessment.
- **Solve** starts a job and shows progress. **Cancel solve** stops it.
  Leave the model unchanged until the run finishes. An unsuccessful or
  cancelled run preserves the last accepted result.
- **Solve → Run Solver** runs the selected solver directly with the stored
  settings. The native progress dialog also supports cancellation.

Under **Advanced settings**, leave **Solver executable** empty for automatic
selection. An explicit executable overrides the selected runtime. The
**Working directory** defaults to FreeCAD's FEM preference. Choose a
persistent directory if you want to keep the raw files after closing the
document. Each solve gets its own `run-*` directory with `job.json`,
`solver.log` and, when available, `result.json`. The folder button opens
the current run. Default nonlinear settings are 10 increments and 30 Newton
iterations per increment. Nonlinear Tet10 also offers adaptive increments,
cutbacks and subincrement history.

## 5. Inspect and save results

MFEM adds a native mechanical result to the analysis. Its display mesh
belongs to that result, so reruns continue to use the original input mesh.
The result stores nodal displacement and the solver diagnostics. Tet4 and
Tet10 also provide averaged stresses, von Mises stress and principal
stresses. The linear brick, wedge and pyramid path provides displacement.

Use **View result** or double-click the result to change the contour or
deformation scale. Panel solves open the result by default. Uncheck
**Open results after solving** to stay in Job Control. **Inspect data…**
shows nodal values, support reactions and available solver history and
offers CSV export. Save the document as `.FCStd` to preserve the result.

MFEM follows the FEM preference to keep results on rerun. With it off,
a successful solve replaces this solver's previous unshared results.
Other solvers' results and externally referenced objects are retained.

## 6. First model and expected reaction

1. Create a 10 × 2 × 2 mm box along X and a FEM analysis.
2. Choose **Solve → Solver MFEM**. Mesh the box with Gmsh, using
   second-order elements and a maximum element size of 1 mm.
3. Assign steel with a Young's modulus of 210 GPa, Poisson ratio 0.3 and
   density 7850 kg/m³.
4. Fix the end at X = 0. Apply a 10 N force pointing along +X on the other end.
5. Double-click the MFEM solver, leave **Default** and **CPU** selected,
   click **Check model**, then **Solve**. The axial reaction should be −10 N.
6. Add inward pressure of 0.5 MPa to the same 4 mm² end and self-weight of
   10 m/s² along −Z. Select the solver and choose **Solve → Run Solver**.
   Expect −8 N along X and +0.00314 N along Z. The
   [GUI regression](../tests/native_registration.FCMacro) uses this model.

## 7. Native contact

### Try the example

Open [NativeContact.FCStd](../examples/NativeContact.FCStd). Double-click
**Solver MFEM**, click **Check model** and run the analysis. The mesh and
results are embedded. **Contact results…** lists the active points,
maximum pressure, penetration and forces on both bodies by increment.
The top block moves down 0.03 mm across a 0.01 mm gap. At full displacement
the forces on the two 1 mm² faces should be approximately +9.57 N and
−9.57 N along Z. Their sum is approximately zero.

### Set up a model in FEM

1. Keep the bodies as separate solids in one compound. Mesh the compound
   with Gmsh or Netgen. Choose first- or second-order tetrahedra. For
   touching faces turn off **Coherence Mesh** in Gmsh or **Glue** in
   Netgen and remesh. Both faces need independent mesh nodes.
2. Add the solid material, supports and loads or prescribed displacement.
   Hide the mesh to select CAD faces. Provide supports for each body's
   possible rigid motions. For compression across a gap, follow the
   force-controlled example below.
3. Open **Solver MFEM → Add FEM object… → Contact…**. This opens the
   built-in FEM editor. Select the slave face or faces and click **Add**
   in the slave list. Select one opposing face and click **Add** in the
   master list. Use the finer surface as slave when practical. Add another
   Contact object for each additional interface.
4. Choose **Linear** surface behavior, a positive slope and zero adjustment.
   Leave thermal contact off. The slope is pressure per penetration.
   1 MPa/mm equals 1 GPa/m in FreeCAD. For Coulomb friction, enable
   friction, set a nonnegative coefficient and a positive stick slope.
   The slope of 10,000 MPa/mm in the example applies to its test material
   and dimensions. Check penetration and sensitivity to stiffness for
   your model.
5. Reopen Job Control and leave **Analysis** at **Default**. With an active
   Contact constraint Tet10 automatically uses finite-strain elasticity
   and all six nodes of each triangular contact face. Check the displayed
   facet counts. **Advanced settings** provides load steps and nonlinear
   increment controls. Try smaller increments if a large step fails.
   Suppressing all native contacts restores the default linear Tet10
   analysis. An explicit nonlinear selection remains in effect.

The solver searches the deformed surfaces using one facet diameter of
padding per interface. This does not change the initial gap. CUDA uses
host search and projection with device assembly for Tet10 contact.
The native interface supports deformable pairs on Tet4 and Tet10.
Self-contact, welded interfaces, hard or exponential behavior, thermal
contact, adjustment and contact on brick, wedge or pyramid elements are
outside this workflow. Keep the optional legacy rigid-plane and
small-sliding definitions in separate analyses.

### Compress the blocks with a force

In a copy of the two-block example, keep the base fixed and leave the
built-in **Contact**, material and mesh in place.

1. Remove the prescribed top displacement. On the punch's X-facing side
   (`Face2`), add **Displacement** with only X fixed at zero. Leave Y and Z
   free. On the Y-facing side (`Face3`), use a second **Displacement** with
   only Y fixed at zero. These guides prevent sliding and rotation while
   allowing the punch to move vertically.
2. Add a built-in **Force** of 10 N on the top (`Face6`). Check the
   arrows and use **Reverse direction** if needed to point down toward
   the base. Leave Z free on the punch.
3. In **Solver MFEM**, keep two load steps and run on CPU or CUDA. Check
   that the axial contact force reaches 5 N and then 10 N. At full load
   the support reaction is +10 N along Z. The top travels about 0.03090 mm,
   including the 0.01 mm gap, compression of both blocks and about 0.001 mm
   of penalty penetration.

An open gap provides no stiffness against a force. For one opposing pair
of overlapping, parallel planar faces within search distance, MFEM can
start the first iteration with the loaded body just in contact. This
requires a supported opposing body, free travel along the normal and
zero prescribed movements. Job Control reports the initial gap when it
uses this estimate. The model geometry, supports and force stay unchanged.

A centered normal force on a completely free, frictionless punch can
still leave sideways position and rotation undetermined. MFEM limits
these motions during corrections and checks force balance on every free
degree of freedom. With nonmatching meshes, off-center forces or lateral
loads, supply the physical guides needed for equilibrium. For curved or
competing interfaces, provide restraints or use prescribed motion to
establish contact.

## 8. Optional rigid-plane contact

1. Create the deformable body and a separate rigid support. Mesh **only the
   deformable body** for MFEM.
2. Choose **MFEM Solid → Contact between faces**, or **Advanced settings → Add MFEM contact…**
   in Job Control. No preselection is required.
3. Select body faces in the view and click **Use selected face(s)**. Use Ctrl
   to select several. For hidden faces, use the object/face dropdowns and
   **Add as body face**.
4. Select a flat support face and click **Use selected face**, or use the
   dropdowns and **Use as rigid face**.
5. Check the displayed initial gap, set **Contact stiffness**, and press OK.

The normal and offset are derived from the support face; no manual Z offset is
needed. Moving or rotating the CAD support before a new solve updates the plane
at export. The support remains stationary during each solve. Double-click the
contact object to edit the pair. Cancel leaves the model unchanged. Existing
plane-only examples remain supported through the advanced **Use existing solver
plane** option.

In this mode, the support face defines one **infinite rigid plane** per analysis.
It uses the add-on's MFEM contact object. The supplied rigid-plane job can also
be run headlessly from the package directory:

```bash
runtime/cpu/bin/mfem-solid examples/contact.json /path/to/writable/contact-result.json
```

The supplied JSON selects CPU. The [candidate capability matrix](CANDIDATE_CAPABILITIES.md)
links the CPU and CUDA installed-example checks and lists separate curved and
frictional procedures.

Contact stiffness is the pressure per unit penetration, in N/mm³ (equivalent to
MPa/mm, the CCX Linear contact Slope units). It is shared by the analysis.
Higher values reduce penetration but can make convergence harder. Check mesh
and penalty sensitivity for your problem.

After a successful solve, the latest result is coloured automatically, old
meshes and the covering CAD body are hidden, and FreeCAD's native result panel
opens on displacement magnitude with deformation scale 1. Use its controls to
switch to stress or change the scale. Disable **Open results after solving** to keep the solver log visible; **View result** opens the result panel
later. Failed or cancelled solves do not open new results.

## 9. Two deformable bodies

In **Contact between faces**, choose **Deformable bodies (small sliding)**.
Mesh both separate solids together in a Part Compound, assign one common
material and select their opposing planar faces. Both bodies then deform and
exchange equal/opposite contact forces. Do not use the rigid-support workflow's
body-only mesh. This planar mode requires planar, parallel faces,
small sliding and a single pair. See [the two-body guide and runnable example](DEFORMABLE_CONTACT.md)
for limits, setup and CCX comparison results.

## Migrate a checkout document

1. Make a copy of the original `.FCStd` and keep any external `run-*` result
   directories you want to retain.
2. Open the copy in the package profile. Clear **Solver executable** if it
   points to an old checkout build, and select the intended packaged backend.
3. A single unambiguous legacy result remains selectable. Rerun and save the
   copy to store the new accepted result link and embed its solver history.
   For an old document whose history lives in external JSON, keep that file
   accessible if you want to inspect the old history before rerunning.

The [legacy migration check](../results/w42d3-t5l17M/migration.log) opens a
pre-package document, reruns its version 1 rigid-plane model on the bundled CPU
solver, compares displacement and forces, then saves and reopens the new link
and history.

## Troubleshooting

| Symptom | Action |
| --- | --- |
| Solver MFEM missing | Check that the active profile contains one copy of the updated add-on with `InitGui.py` at its top level. Restart FreeCAD. |
| Solver command disabled | Close the current task dialog and activate a FEM analysis in the current document. |
| Run Solver disabled | Select **SolverMFEM** in the tree. |
| No volume mesh | Generate a 3D mesh in the active analysis. Check for suppressed meshes. |
| Missing or conflicting boundary nodes | Remesh, reselect the changed geometry and check for overlapping prescriptions. |
| Executable missing | Clear the override in Advanced settings and install the matching runtime. For a checkout, verify the build completed. |
| CUDA error | Check the device and runtime. Choose CPU explicitly to run on the processor. |
| Tet10 GMRES correction failed | Check that **Solver executable** points to the updated solver or clear it to use the installed build. If no points are active, check force direction, face overlap, gap and supports. For a sliding punch, see [force-controlled compression](#compress-the-blocks-with-a-force). |
| Newton or linear solve failure | Check constraints, units, mesh quality and loads. For nonlinear solves try smaller load increments. Review the run log. |
| Results visible after a failed run | The displayed result is the last accepted one. Check the solver's Last Result path and the latest run log. |
