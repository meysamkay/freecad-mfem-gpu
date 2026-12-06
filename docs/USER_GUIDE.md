# Using MFEM in FreeCAD

## 1. Install the package and run the supplied example

1. Verify the [frozen candidate checksums](../results/w42d1-9GorHv/candidate.sha256) from the repository root with `sha256sum -c results/w42d1-9GorHv/candidate.sha256`.
2. Close FreeCAD and copy the entire `MFEM-Solid-0.1.0-cpu` or
   `MFEM-Solid-0.1.0-cuda` directory from `results/w42d1-9GorHv/packages`
   into the active FreeCAD user profile's `Mod` directory. Install one variant
   per profile. Keep the package's internal layout intact.
3. Start FreeCAD 1.1.4 and choose the **MFEM Solid** workbench. Run
   **Nonlinear example**, select `cpu` or supported `cuda`, and leave
   **Solver executable** empty to use the packaged runtime. Click **Solve**.
4. Save the document as `.FCStd` and reopen it to inspect the accepted result.

The qualified package is Linux x86-64, with CUDA tested on an RTX 3060 (SM86).
The CUDA variant also includes the CPU runtime. See the tested procedures and
host/device split in the [candidate capability matrix](CANDIDATE_CAPABILITIES.md).

On a profile with a working native FEM workbench, you can also activate an
analysis and use **Solve → MFEM** to insert a solver. The stock FEM startup
issue under **Troubleshooting** affects that path on the candidate test system.

## 2. Generate a volume mesh

1. Select the solid geometry.
2. Use FreeCAD's normal **Gmsh** or **Netgen** mesh command.
3. Choose **first-order / linear elements**. For Gmsh, set `ElementOrder` to
   `1`; for Netgen, disable second-order elements.
4. Generate the mesh and ensure its mesh object belongs to your analysis.

MFEM reads the standard FreeCAD FEM mesh. Use four-node volume tetrahedra for
this tutorial. If FreeCAD cannot find Gmsh, open **Preferences → FEM → Gmsh**
and select the installed Gmsh executable. Other element and solver combinations
are listed in the [candidate capability matrix](CANDIDATE_CAPABILITIES.md).

If the analysis has one mesh, MFEM can discover it automatically. If it has
several, choose the intended one in the solver's **Volume mesh** field.

## 3. Assign the material

Add a standard FEM solid material to the analysis and set its **Young's modulus**
and **Poisson's ratio**. Use one homogeneous material for the whole mesh.

A native material takes precedence over the material fields in the MFEM panel.
If no native material is present, MFEM uses those panel fields instead.

MFEM currently interprets these parameters using a compressible neo-Hookean
finite-strain elastic model. Selecting a material card does not enable its
plasticity, thermal, or other advanced properties. Young's modulus must be
positive, and Poisson's ratio must be greater than −1 and less than 0.49.

## 4. Apply built-in boundary conditions

Select the relevant CAD faces and use FreeCAD's standard FEM constraint commands.
Keep the constraints in the same analysis as the solver and mesh.

| Built-in condition | How MFEM uses it |
| --- | --- |
| Fixed | Sets X, Y, and Z displacements to zero on the selected faces. |
| Displacement | Applies each constrained translation; components marked free remain free. Constant nonzero values are supported. |
| Force | Applies the specified total force in its direction, distributed over selected exterior faces by their reference areas. |
| Suppressed constraint | Skipped during export. |

Use face selections. Vertex and edge references are not supported by this bridge.
For a force, the entered magnitude is the **total force**, not pressure or force
per node. Its direction must be nonzero. Force direction is fixed during the
solve; it does not follow the deformed face.

Provide enough restraint to remove rigid translation and rotation. Avoid
conflicting displacement values on shared nodes. On a prescribed-displacement
face, leave transverse components free if you want lateral contraction.

This Tet4 tutorial uses the listed native constraints. The exporter reports
unsupported objects and stale face references during preflight. See the
[candidate matrix](CANDIDATE_CAPABILITIES.md) for other load and contact procedures.

## 5. Configure and run

Double-click `SolverMFEM`, or select it and choose **Solve / settings** in MFEM Solid.

| Panel setting | What to choose |
| --- | --- |
| Volume mesh | The generated mesh in this analysis. |
| Compute device | `cpu` for an initial small test; `cuda` for the tested SM86 configuration. |
| Solver executable | Leave empty for package lookup. An explicit path overrides the package selection. |
| Load increments | Start with the default 10. Loads and prescribed displacements are applied incrementally. |
| Newton iteration limit | Start with the default 30 per increment. |
| Relative force tolerance | Start with the default `1e-8`. |
| Run output folder | Default for the package: `MFEM/results` under FreeCAD’s user data directory. |

The CUDA executable also supports CPU execution. The CPU-only executable cannot
run a CUDA job. Small models can be faster on CPU because GPU startup has overhead.

Leave plane/contact fields at their defaults for a model without MFEM contact
faces; they do not create contact by themselves.

Click **Solve inside the MFEM panel**. The generic FEM **Run Solver** command
is not integrated with this add-on. Watch the panel log and progress bar.
Use **Cancel solve** to stop a run; cancelled runs do not import accepted results.
Do not change the mesh or model while a solve is running.

Success is reported as:

> Converged. Displacement and averaged Cauchy stress imported.

## 6. Inspect and save results

After convergence, MFEM adds a result mesh and mechanical result object to the
analysis. The original mesh is hidden and the result is initially displayed
with displacement colors and deformation scale 1.

Use FreeCAD's result controls to inspect displacement, averaged Cauchy stress,
von Mises stress, and principal stresses, or to adjust the deformation scale.
Stress is averaged at nodes; assess mesh refinement before relying on local peaks.

Save the FreeCAD document (`.FCStd`) to retain the model and imported results.
Each solve also creates a unique `run-*` directory containing:

- `job.json`: exported mesh, material, constraints and solver settings.
- `solver.log`: process output and iteration information.
- `result.json`: solver output, including convergence status when available.

The panel prints the run directory. The solver object's `LastResult` property
records the accepted result file. A failed run does not produce a new accepted
result; existing result objects may still be visible from an earlier solve.

## 7. A simple first model

For a first model on a profile with a working FEM workbench and Gmsh:

1. Create a box, for example 10 × 2 × 2 mm, with its length along X.
2. Create a FEM analysis and a first-order Gmsh tetrahedral mesh with a maximum
   element length of 1 mm.
3. Assign one material, for example E = 1000 MPa and Poisson's ratio = 0.3.
4. Fix the face at X = 0 with a built-in fixed constraint.
5. On the face at X = 10 mm, add a built-in displacement constraint:
   X displacement = 0.1 mm; Y and Z free.
6. Switch to **MFEM Solid**, select the mesh, and choose **Add MFEM solver**. Open its panel, select CPU and click **Solve**.
7. Check that the fixed face stays still and the opposite face moves 0.1 mm
   in X. Some transverse contraction is expected away from the fixed face.

The [headless fresh-box check](../results/w42d3-t5l17M/fresh-box.log)
used these dimensions, material and face restraints and verified prescribed
motion, force balance and save/reopen. The packaged tension GUI example in
section 1 supplies its own mesh and boundary conditions.

## 8. Optional rigid-plane contact

1. Create the deformable body and a separate rigid support. Mesh **only the
   deformable body** for MFEM.
2. Choose **MFEM Solid → Contact between faces**, or **Set up / edit contact
   faces…** in the solver panel. No preselection is required.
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
switch to stress or change the scale. Disable **Open results automatically after
solving** to keep the solver log visible; **View last accepted result** opens the result panel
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
| MFEM Solid workbench missing | Verify the package directory is inside the active profile's `Mod` directory and restart FreeCAD. |
| MFEM menu entry disabled | Activate an analysis in the active document. |
| FEM fails to open with `KeyError: float32` | The [stock FreeCAD control](DAILY_DEVELOPMENT_TASKS.md#2026-11-26--w41d4-native-failure-repeated-and-remaining-work-ordered) reproduces a system VTK NumPy registration failure with no add-on installed. Use the qualified MFEM Solid example path for the supplied example. |
| No volume mesh / no tetrahedral volumes | Generate a solid volume mesh and place it in the active analysis. |
| Tet4 tutorial input expects first-order elements | Regenerate with first-order elements in Gmsh or Netgen. |
| No mesh nodes found on selected faces | Check face references against the meshed solid; remesh and reselect faces if geometry changed. |
| Conflicting prescribed displacements | Remove overlapping constraints that assign different values to the same component. |
| Unsupported native constraint | Use the supported conditions listed above, or suppress the unsupported condition if it is not needed. |
| Executable missing / CUDA runtime failure | Check the executable path; try the CPU executable with device `cpu`. |
| Newton iteration limit / linear solve failure | Check restraints, material, mesh quality and load magnitude. Try smaller loading increments by increasing their count. A larger iteration limit alone may not resolve the cause. |
| Mesh changed during solve | Run again with the model unchanged. |

The solid tutorial uses **mm, N and MPa**. Its solver settings and material
describe the homogeneous Tet4 example. The candidate matrix lists the tested
adaptive nonlinear Tet10 and separate CLI procedures.
