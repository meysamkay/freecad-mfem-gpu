# JSON contract version 1

Run `mfem-solid input.json output.json`. Exit 0 means converged; exit 2 means
validation/solve failure. SIGTERM/SIGINT request cancellation at Newton iteration
boundaries. The GUI escalates to process kill after 3 seconds. A killed process may
not produce a result file. stdout contains JSON progress lines mixed with MFEM
initialization messages; consumers must tolerate non-JSON lines.

`mfem-solid --capabilities` describes compile-time capabilities. CUDA compiled
does not by itself mean a compatible driver/GPU exists.

Input required fields:

| Field | Meaning |
|---|---|
| schema_version | Integer 1 |
| units | Exactly `mm_N_MPa` |
| nodes | Array of [x,y,z] in mm |
| elements | Array of four zero-based node indices |
| material | young_modulus (MPa), poisson_ratio |
| dirichlet | Array of {node, component: 0/1/2, value: mm} |

Optional fields:

- device: `cpu` (default) or `cuda`. No silent fallback from requested CUDA.
- loads: array of {node, component, value: N}; duplicate loads add.
- solver: steps=10, max_newton=30, max_linear=1000,
  relative_tolerance=1e-8, absolute_tolerance=1e-9 N.
  verify_tangent=true adds a centered finite-difference diagnostic at the solution.
- contact: type=`rigid_plane`, normal=[nx,ny,nz], offset (mm), penalty (N/mm^3),
  nodes=[{node,area: reference mm^2}]. Normal is normalized internally; offset
  is already a physical signed distance and is not rescaled.

Constraints are final total displacements (ramped); loads are final dead loads.
Remove all rigid modes. Duplicate prescribed DOFs are rejected. Homogeneous
material, conforming connected volume meshes and valid topology are expected.
The importer rejects orphan nodes; the solver also checks them before accepting
output. Geometry/mesh quality beyond degenerate elements is the user's responsibility.

Converged output includes displacement, reactions (individual constrained DOFs),
support_reaction_N/contact_force_N/applied_force_N vectors, max_penetration_mm,
min_J, history, wall_seconds, device, and node/element counts. Stress arrays
`element_cauchy_stress_MPa` and `nodal_cauchy_stress_MPa` use [xx,yy,zz,xy,xz,yz].
Stress component shear values are tensor components, not engineering shear strains.
`wall_seconds` starts before input reading and stops before output serialization;
it includes device startup, preprocessing, nonlinear solution and postprocessing.
Failure output contains schema_version, status=`failed`/`cancelled`, and error.
Never import displacement from a non-converged or missing result.

See examples/*.json for complete runnable inputs.
