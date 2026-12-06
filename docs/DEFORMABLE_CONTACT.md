# Contact between two deformable bodies

This is an experimental **frictionless, planar, small-sliding** formulation.
Both bodies deform and receive equal/opposite interface forces. It is not a
general finite-sliding contact implementation. The frozen package's headless
two-body check passed on [CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET4-PLANAR.log)
and [CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/TET4-PLANAR.log).
See the [candidate capability matrix](CANDIDATE_CAPABILITIES.md) for the
qualified GUI scope.

## FreeCAD workflow

1. Create two separate solids and put them in a Part Compound. Do not fuse them
   or merge their interface nodes. A small initial gap avoids accidental merging.
2. Generate one first-order Gmsh tetrahedral mesh of the compound. Both solids
   must be included. Assign one homogeneous material to the analysis.
3. Constrain both bodies so there are no rigid modes before contact closes.
   Contact does not provide tangential restraint.
4. Open **Contact between faces**, select **Deformable bodies (small sliding)**,
   and choose body A's contact face and body B's opposing face. Use the smaller
   or finer-meshed face as A. All A nodes must project within the selected B face.
5. Set contact stiffness, confirm the initial gap and click OK. Solve normally;
   native FreeCAD results open automatically and include both deforming bodies.

The contact type and both face references persist in the document. Double-click
the contact object to reopen its editor. The older **Rigid support** mode is
still available and retains its infinite stationary plane behavior.

## Formulation and limits

Each slave node on body A is projected onto a reference surface triangle of body
B. Its barycentric weights and the initial normal are held fixed. With weights
`w1+w2+w3=1`, the signed gap is:

`g = g0 + n · (uA - w1*uB1 - w2*uB2 - w3*uB3)`.

The penalty energy is `0.5*k*A*min(g,0)^2`. Its residual and exact tangent
distribute forces to all four nodes. Normal contact is unilateral; an open pair
has zero force, and no tangential penalty is applied. Bulk and contact residuals,
tangent-vector products and diagonal preconditioning run on the selected CPU
or CUDA device. Reference pairing and final diagnostics run on the CPU.

Supported: one pair of disconnected bodies, parallel planar reference faces,
linear tetrahedra, a common compressible neo-Hookean material, fully overlapping
reference patches and small relative sliding. Different meshes are allowed.

Not supported: friction, self-contact, curved reference faces, large sliding,
facet migration, edge-entry/exit contact, different materials, multiple pairs,
or mixing rigid and deformable contact in one solve. The projection does not
update as bodies move. A converged step is rejected above 10% relative tangential
slip measured against a master triangle's minimum altitude, or above 5° master
surface rotation. These are applicability guards, not an error estimate.

The [CalculiX manual](https://www.dhondt.de/ccx_2.15.pdf) describes node-to-face
penalty contact and its contact-pair updates. Our fixed-reference approximation
is more restricted than CCX's small-sliding implementation, which can update
pairing between increments; the two should not be treated as identical.

For force balance, the master/slave contact forces are internal to the combined
model and cancel. Add the applied forces to the support reactions; do not add
only one side's contact force to that global balance.

## Developer checkout FreeCAD / CCX example

Run `examples/DeformableContact.FCMacro` in FreeCAD. Requires Gmsh, CCX and the
project's CUDA executable. It writes `results/deformable-contact-example/` and
saves **Two_Deformable_Bodies.FCStd** with both analyses and imported results.

Two 10 × 10 × 10 mm blocks have a 0.01 mm gap. E = 1000 MPa, ν = 0.3,
contact stiffness = 100000 N/mm³. Both bodies have x/y symmetry conditions.
The lower bottom has Uz = 0, and the upper top moves down 0.03 mm. The interface
is not fixed. Both solvers use the same compound mesh: the demonstrated run has
509 nodes and 1627 linear tetrahedra.

| Final quantity | MFEM CUDA | CCX |
|---|---:|---:|
| Contact force | 100.027229 N | 99.800320 N |
| Lower interface mean Uz | −0.009994999 mm | −0.009995010 mm |
| Upper interface mean Uz | −0.020005001 mm | −0.020005000 mm |

Contact force differs by 0.2274%. Both bodies compress by approximately 0.01 mm;
the gap consumes the other 0.01 mm of top motion. MFEM interface forces cancel
exactly to reported precision, and the support reaction sum is below 10⁻⁶ N.
The final directional tangent check gives relative error below 4 × 10⁻¹¹.

The comparison uses native CCX surface-to-surface contact and elastic NLGEOM
material, versus MFEM's fixed-reference nodal contact and neo-Hookean material.
The constitutive laws and contact discretizations differ. This small-strain
comparison is not a mesh/penalty convergence study or a large-sliding validation.

`tests/deformable_contact.py` separately checks an independent uniaxial
neo-Hookean solution, deformation of both bodies, force balance, gap opening,
nonmatching meshes, translation and reference-rotation invariance, tangential
slip without friction, invalid inputs, excessive-slip rejection and CPU/CUDA
agreement. `tests/contact_faces.py` covers the existing rigid-face export path.
