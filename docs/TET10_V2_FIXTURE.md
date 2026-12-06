# Version 2 curved Tet10 job fixture

The [W01D2 fixture](../tests/fixtures/curved_tet10_v2.json) is the input reference for the upcoming reader. `schema_version` is `2`. `units`, `nodes`, `material` and `dirichlet` retain their [v1 meanings](CONTRACT.md). Coordinates and prescribed displacements are in mm, and Young's modulus is in MPa.

`elements` contains objects with `type: "tet10"`, `nodes` (ten zero-based indices into the job's coordinate array), and an integer `region` (`7` here). The top-level `material` is the single material for this job. `boundary_faces` contains tagged exterior faces. Each `type: "tri6"` entry gives six zero-based indices into the same coordinate array and an integer `tag` (`11` here). All six indices identify the face of its unique owning tetrahedron. This fixture tags one face.

## FreeCAD to MFEM ordering

| Local slots | FreeCAD `FemMesh` Tet10 | v2 Tet10 (MFEM H1) |
| --- | --- | --- |
| `0–3` | Corners `0,1,2,3` | Corners `0,1,2,3` |
| `4–9` | Edges `01,12,20,03,13,23` | Edges `01,02,03,12,13,23` |

For the positive corner ordering used here, gather FreeCAD `getElementNodes` slots `[0,1,2,3,4,6,7,5,8,9]` in that order, then map the resulting FreeCAD node IDs to zero-based indices in `nodes`. The installed FreeCAD test at `/usr/lib/freecad/Mod/Fem/femtest/app/test_mesh.py:134–157` gives the midside coordinates and asserts the returned tuple after a UNV round trip. The pinned MFEM constructor at `deps/mfem/fem/fe/fe_h1.cpp:653–694` enumerates the H1 vertex and edge slots.

MFEM local face `3`, opposite Tet10 corner `3`, has outward corners `(0,2,1)` according to `deps/mfem/fem/geom.cpp:987–988`. The triangle edge table at `geom.cpp:943` orders midsides along `(a,b),(b,c),(c,a)` for face corners `(a,b,c)`. On this face the edges are `02,21,10`, so gather parent slots `[0,2,1,5,7,4]` to obtain the outward Tri6. The fixture's element connectivity is the identity, so these slots also give the job node indices for tag `11`.

## Geometry reference

Node `7` is at `(0.5, 0.5, -0.125)` mm. For parent reference coordinates `(r,s,t)`, the quadratic map is `X = (r, s, t - rs/2)` mm and `det J = 1 mm³` throughout the reference tet. On face `11`, `u` points from corner `0` toward `2` and `v` from `0` toward `1`. The face map is `X = (v, u, -uv/2)` mm. At `(u,v) = (1/4,1/2)`, the oriented area vector `∂u X × ∂v X` is `(-1/8,-1/4,-1)` mm².

Run `python tests/check_curved_tet10_fixture.py` from the repository root. The check evaluates the quadratic geometry using exact rational arithmetic and requires zero error against the analytic reference.
