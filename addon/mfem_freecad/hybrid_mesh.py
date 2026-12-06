# SPDX-License-Identifier: MIT
"""FreeCAD linear hexahedron, prism and pyramid connectivity and face quadrature."""

import math
from collections import Counter

TYPES = {8: "hex8", 6: "wedge6", 5: "pyramid5"}
ORIENTATION = {
    "hex8": ((1, 3, 4), (0, 3, 2, 1, 4, 7, 6, 5)),
    "wedge6": ((1, 2, 3), (0, 2, 1, 3, 5, 4)),
    "pyramid5": ((1, 3, 4), (0, 3, 2, 1, 4)),
}
FACES = {
    "hex8": ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)),
    "wedge6": ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
    "pyramid5": ((0, 1, 2, 3), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
}


def export_geometry(fm):
    points = fm.Nodes
    ids = sorted(points)
    rows = {node: i for i, node in enumerate(ids)}
    nodes = [list(points[node]) for node in ids]
    elements = []
    used = set()
    for volume in fm.Volumes:
        conn = fm.getElementNodes(volume)
        kind = TYPES.get(len(conn))
        if kind is None:
            raise ValueError("A linear hex/hybrid mesh must contain only Hex8, Wedge6 and Pyramid5 volumes.")
        corners, reverse = ORIENTATION[kind]
        origin = points[conn[0]]
        a, b, c = (points[conn[i]] - origin for i in corners)
        determinant = a.dot(b.cross(c))
        if not math.isfinite(determinant) or determinant == 0.0:
            raise ValueError(f"Volume {volume}: degenerate {kind} corner Jacobian.")
        if determinant < 0:
            conn = [conn[i] for i in reverse]
        used.update(conn)
        elements.append(dict(type=kind, nodes=[rows[node] for node in conn], region=1))
    if used != rows.keys():
        raise ValueError("Mesh contains unused nodes. Export a volume mesh without orphan nodes.")
    return ids, nodes, elements


def surface_weights(nodes, elements, selections):
    import FreeCAD as App

    faces = [tuple(element["nodes"][slot] for slot in local)
             for element in elements for local in FACES[element["type"]]]
    owners = Counter(frozenset(face) for face in faces)
    weights = {}
    gauss = ((1 - 1 / math.sqrt(3)) / 2, (1 + 1 / math.sqrt(3)) / 2)
    for face in faces:
        key = frozenset(face)
        if owners[key] != 1 or not any(key <= selected for selected in selections):
            continue
        xyz = [App.Vector(*nodes[i]) for i in face]
        if len(face) == 3:
            a, b, c = xyz
            local_weights = [(b - a).cross(c - a).Length / 6] * 3
        else:
            a, b, c, d = xyz
            local_weights = [0.0] * 4
            for r in gauss:
                for s in gauss:
                    dr = (b - a) * (1 - s) + (c - d) * s
                    ds = (d - a) * (1 - r) + (c - b) * r
                    scale = dr.cross(ds).Length / 4
                    for i, shape in enumerate(((1 - r) * (1 - s), r * (1 - s), r * s, (1 - r) * s)):
                        local_weights[i] += scale * shape
        for i, w in zip(face, local_weights):
            weights[i] = weights.get(i, 0.0) + w
    if not weights or sum(weights.values()) <= 0:
        raise ValueError("Select a complete exterior Tri3 or Quad4 mesh face for the load.")
    return weights
