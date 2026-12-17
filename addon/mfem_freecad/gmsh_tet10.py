# SPDX-License-Identifier: MIT
"""Convert FreeCAD's Gmsh and Netgen connectivity to outward MFEM H1 Tet10/Tri6."""

import math

# The UNV import and NetgenTools both supply SMESH order: edges 01,12,20,03,13,23.
FREECAD_TO_H1 = (0, 1, 2, 3, 4, 6, 7, 5, 8, 9)
SWAP_CORNERS_1_2 = (0, 2, 1, 3, 5, 4, 6, 7, 9, 8)
OUTWARD_FACES = (
    (1, 2, 3, 7, 9, 8),
    (0, 3, 2, 6, 9, 5),
    (0, 1, 3, 4, 8, 6),
    (0, 2, 1, 5, 7, 4),
)


def face_edges(triangle):
    return {frozenset((triangle[i], triangle[(i + 1) % 3])): triangle[i + 3]
            for i in range(3)}


def matches_normal(face, a, b, c, opposite=None):
    """Resolve FreeCAD's geometric face lookup at unmerged touching solids."""
    normal = (b - a).cross(c - a)
    if opposite is not None and normal.dot(opposite - a) > 0:
        normal = -normal
    u, v = face.Surface.parameter((a + b + c) / 3)
    return normal.dot(face.normalAt(u, v)) > 0


def export_geometry(mesh, ids, elements):
    """Return typed connectivity and exterior Tri6 tags named by CAD FaceN indices."""
    part = getattr(mesh, "Shape", None)
    fm = mesh.FemMesh
    coordinates = fm.Nodes
    rows = {node: row for row, node in enumerate(ids)}
    tetrahedra, boundary_faces = [], []
    owners = {}
    for index, element in enumerate(elements):
        tet = [ids[element[i]] for i in FREECAD_TO_H1]
        a, b, c, d = (coordinates[node] for node in tet[:4])
        determinant = (b - a).dot((c - a).cross(d - a))
        if not math.isfinite(determinant) or determinant == 0.0:
            raise ValueError(f"Tet10 volume {index + 1} has degenerate corner geometry.")
        if determinant < 0.0:
            tet = [tet[i] for i in SWAP_CORNERS_1_2]
        tetrahedra.append(dict(type="tet10", nodes=[rows[node] for node in tet], region=1))
        for slots in OUTWARD_FACES:
            triangle = tuple(tet[i] for i in slots)
            corners = frozenset(triangle[:3])
            owners[corners] = None if corners in owners else triangle

    # Imported FemMesh objects can have only volume connectivity. Derive
    # their true exterior from the solid owners instead of requiring a mesher.
    if not part or not fm.FaceCount:
        for triangle in owners.values():
            if triangle is not None:
                boundary_faces.append(dict(type="tri6", nodes=[rows[node] for node in triangle],
                                           tag=len(boundary_faces) + 1))
        return tetrahedra, boundary_faces
    if part.Shape.isNull():
        raise ValueError("The linked CAD shape is empty. Repair it and remesh.")
    from femmesh.meshtools import sub_shape_at_global_placement

    exterior = {corners for corners, triangle in owners.items() if triangle is not None}
    candidates = {}
    for tag in range(1, len(part.Shape.Faces) + 1):
        face = sub_shape_at_global_placement(part, f"Face{tag}")
        for element_id in sorted(fm.getFacesByFace(face)):
            source = fm.getElementNodes(element_id)
            if len(source) != 6:
                raise ValueError(f"CAD Face{tag} contains a surface element other than Tri6.")
            corners = frozenset(source[:3])
            if corners not in owners:
                raise ValueError(f"CAD Face{tag} has a Tri6 with no Tet10 owner.")
            outward = owners[corners]
            if outward is None:
                continue  # CAD interfaces shared by two volumes are not exterior boundary faces.
            if face_edges(source) != face_edges(outward):
                raise ValueError(f"CAD Face{tag} has Tri6 midside IDs that differ from its Tet10 owner.")
            candidates.setdefault(corners, []).append((tag, face))
    if candidates.keys() != exterior:
        raise ValueError("Some exterior Tri6 elements have no CAD face association.")
    for corners, choices in candidates.items():
        outward = owners[corners]
        if len(choices) > 1:
            # getFacesByFace returns elements from both bodies at a zero gap.
            vertices = [coordinates[node] for node in outward[:3]]
            choices = [(tag, face) for tag, face in choices if matches_normal(face, *vertices)]
            if len(choices) != 1:
                raise ValueError("An exterior Tri6 has ambiguous CAD face ownership. Check for overlapping solids.")
        boundary_faces.append(dict(type="tri6", nodes=[rows[node] for node in outward], tag=choices[0][0]))
    return tetrahedra, boundary_faces
