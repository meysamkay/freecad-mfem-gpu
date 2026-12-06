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
- Alternatively, contact: type=`deformable_small_sliding`, penalty (N/mm³),
  pairs=[{node: slave index, master: [three node indices], weights: [three
  nonnegative barycentric weights summing to one], normal: [unit nx,ny,nz],
  area: slave reference nodal area in mm²}]. Reference projection must lie on
  an exterior master triangle belonging to a disconnected body. Normals and
  weights stay fixed during the solve. The exporter requires planar parallel,
  fully overlapping faces and one pair of bodies with a common material.

Constraints are final total displacements (ramped); loads are final dead loads.
Remove all rigid modes. Duplicate prescribed DOFs are rejected. Homogeneous
material and valid volume topology are expected. Deformable contact uses two
disconnected bodies in one volume mesh; interface nodes must not be merged.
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

For deformable contact, `contact_force_N` is the force on the slave body and
`contact_master_force_N` is the equal/opposite force on the master body.
These are internal forces: check global balance using support + applied forces,
without adding the slave contact force again. `deformable_contact` contains
both force vectors, active_nodes, penetration, max_slip_limit_ratio and
max_master_rotation_deg. A converged load step is rejected if relative tangential
slip exceeds 10% of the reference master triangle's minimum altitude or its
normal rotates more than 5°. These guards bound the approximation, not its
accuracy; a convergence study remains necessary.

See examples/*.json for complete runnable inputs.

## Named surface pairs

Tet4 v1 and Tet10 v2 jobs can declare `contact.type = "surface_pairs"`. The
reader validates and resolves this input. Search, contact enforcement and
per-interface result production require the subsequent surface-pair solver.
The solve CLI currently rejects this contact type. The rigid-plane and
small-sliding alternatives above retain their input and output fields.

| Field within `contact` | Meaning |
|---|---|
| `surfaces` | Nonempty array of `{id, faces}`. Each ID is a unique nonempty, case-sensitive string. |
| `surfaces[].faces` | Nonempty array of `{element, face}`, with a zero-based row in `elements` and a zero-based local tetrahedron face. A face must have one volume owner, and may occur once per set. |
| `pairs` | Nonempty array of `{id, slave, master, penalty_N_per_mm3, search_distance_mm}`. Pair IDs are unique nonempty, case-sensitive strings. The two roles reference distinct surface IDs. A surface can be reused by different pairs. |
| `pairs[].penalty_N_per_mm3` | Finite positive normal penalty stiffness in N/mm³ for that pair. |
| `pairs[].search_distance_mm` | Finite nonnegative search padding in mm for that pair. The geometric gap defines opening and penetration. |

Local tetrahedron faces `0–3` are opposite corners `0–3`. For positively
oriented owners the outward node rows are gathered using the following local
slots. Tet10 uses the MFEM H1 order defined in the [v2 facet fixture](TET10_V2_FIXTURE.md).
The three midsides follow the ordered edges of the face corners.

| Face | Tet4 slots | Tet10 slots |
|---|---|---|
| 0 | 1, 2, 3 | 1, 2, 3, 7, 9, 8 |
| 1 | 0, 3, 2 | 0, 3, 2, 6, 9, 5 |
| 2 | 0, 1, 3 | 0, 1, 3, 4, 8, 6 |
| 3 | 0, 2, 1 | 0, 2, 1, 5, 7, 4 |

The surface-pair result contract uses `contact_interfaces`, one record per
pair in input order. Records describe the last accepted configuration.

| Interface field | Meaning |
|---|---|
| `id` | Input pair ID. |
| `active_points` | Number of contact integration points carrying positive compressive pressure. |
| `min_gap_mm` | Minimum signed normal gap, positive for opening and negative for penetration. Null when no gap was evaluated. |
| `max_penetration_mm` | Largest positive penetration depth, or zero without penetration. |
| `max_pressure_MPa` | Largest compressive contact pressure, or zero without active contact. |
| `slave_force_N`, `master_force_N` | Three-component contact force resultants on the named sides in global coordinates. For two deformable surfaces these are internal action and reaction forces. |

The [multi-pair reader fixture](../tests/fixtures/multi_pair_contact_v2.json)
defines two interfaces across three Tet10 bodies.
