# Native FreeCAD contact comparison

Created and solved through FreeCAD MCP on 2026-11-18.

Open **`results/contact-comparison/MFEM_Contact_vs_CCX.FCStd`**.
The document contains both analyses and imported results, including all ten CCX
increments. The saved view shows MFEM displacement magnitude at true deformation
scale on the block and the gray fixed platen.

## Problem

- Block: 10 × 10 × 10 mm, E = 1000 MPa, Poisson ratio = 0.3.
- Platen: 12 × 12 × 2 mm; top at z = −0.01 mm. Every CCX platen node is fixed,
  including interior nodes, using a native fixed constraint referencing Solid1.
- Initial gap: 0.01 mm. Native displacement on the block top: Uz = −0.02 mm.
- Native symmetry conditions: Ux = 0 at x = 0 and Uy = 0 at y = 0.
- Frictionless contact, linear penalty stiffness 100000 N/mm³.
- Gmsh first-order tetrahedra: 257 block nodes and 827 block elements.
  MFEM uses the exact block subset of the CCX assembly mesh, preserving IDs.

MFEM uses its custom contact-face object and a stationary rigid plane.
CCX uses FreeCAD's native contact pair: block bottom as slave, platen top as
master, no friction and no initial adjustment. FreeCAD exports surface-to-surface
penalty contact. The [CalculiX manual](https://www.dhondt.de/ccx_2.20.pdf)
describes this linear pressure–overclosure formulation.

## Results

| Quantity | MFEM CUDA | CCX | Relative difference vs CCX |
|---|---:|---:|---:|
| Final contact force | 99.9772 N | 99.7506 N | 0.2271% |
| Maximum displacement magnitude | 0.0204446 mm | 0.0204436 mm | 0.00506% |
| Maximum block nodal von Mises stress | 0.999173 MPa | 0.996910 MPa | 0.2270% |
| Maximum penetration | 0.00000999772 mm | approximately 0.000010 mm | approximately 0.0228% |

Both solvers converge to the full imposed displacement. The gap closes at half
the prescribed motion; CCX reactions are zero before closure and rise to about
100 N afterward. The maximum corresponding-node displacement-vector difference
is 0.00000499012 mm. Vertical force-balance error is below 0.000001 N for MFEM
and zero at the printed precision for CCX. All platen nodes have zero displacement.

Contact force is the main comparison: the top displacement is imposed and cannot
independently validate the solution. An elementary small-strain estimate gives
approximately 99.9001 N, including contact compliance:
`F = (0.02 - 0.01) / (10 / (1000 * 100) + 1 / (100000 * 100))`.

The formulations are not identical: MFEM uses finite-strain compressible
neo-Hookean elasticity and nodal rigid-plane contact; CCX uses isotropic elastic
material with geometric nonlinearity and surface-to-surface contact. The block's
compression strain after gap closure is about 0.1%. This is a small-strain
cross-check, not proof of equivalence at large strains. No mesh or penalty
convergence study was performed. CCX penetration is derived from rounded FRD
displacements and should not be interpreted to more precision than that output.

## Inspect and rerun

In FreeCAD, expand **MFEM — rigid-plane contact** or **CCX — native surface
contact**. Double-click **MFEM CUDA — final contact result** or
**CCX — FINAL contact result (t = 1)** to inspect displacement and stress.
Hide the other solver's result mesh when comparing displays.
The **Comparison** object also stores the numerical report.

Files under `results/contact-comparison/`:

- `MFEM_Contact_vs_CCX.FCStd`: model, analyses and both result sets.
- `comparison.json`: scalar comparisons, reaction history and verification notes.
- `nodal-comparison.csv`: both displacement vectors and von Mises values by node.
- `contact-result.png`: saved MFEM result view.
- `mfem/`: exported job, CUDA solver log and result JSON.
- `ccx/`: native FreeCAD input deck, CCX log, FRD, DAT and convergence history.

Run `examples/ContactComparison.FCMacro` in FreeCAD to rebuild and solve the
benchmark (requires the project's CUDA executable, Gmsh and CCX). It writes to
the same result directory. Close the existing benchmark first if rebuilding.
To rerun the existing model, execute `examples/solve_contact_comparison.py`
inside FreeCAD using `runpy.run_path(...)`. It exports the current native
objects, runs both solvers, replaces their result objects, and saves the report.
The assertions and comparison metadata assume this benchmark geometry; changing
its gap or dimensions also requires updating the comparison script.
