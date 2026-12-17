# SPDX-License-Identifier: MIT
"""Map FreeCAD FEM selections and reference loads to the solver's nodal DOFs."""

from collections import defaultdict
from functools import cached_property
import itertools
import math

from .contact import object_name
from .hybrid_mesh import FACES


def referenced_shapes(obj):
    from femmesh.meshtools import sub_shape_at_global_placement

    for geo, names in obj.References:
        if isinstance(names, str):
            names = [names]
        for name in names or [""]:
            try:
                shape = sub_shape_at_global_placement(geo, name)
                if not shape.isNull():
                    yield shape
                    continue
            except (AttributeError, ValueError, RuntimeError):
                pass
            source = object_name(geo) if geo is not None else "deleted CAD object"
            raise ValueError(f"{object_name(obj)}: {source}.{name} no longer exists. Select it again.")


def selections(obj, fm, mapping):
    """Keep each CAD selection separate so adjacent faces never select a third facet."""
    groups = []
    explicit = getattr(obj, "NodeIDs", [])
    if explicit:
        groups.append(("Face", set(explicit)))
    for shape in referenced_shapes(obj):
        kind = shape.ShapeType
        if kind not in ("Face", "Edge", "Vertex"):
            raise ValueError(f"{object_name(obj)}: select faces, edges or vertices of the meshed solid.")
        nodes = set(getattr(fm, "getNodesBy" + kind)(shape))
        if not nodes:
            raise ValueError(f"{object_name(obj)}: a selected {kind.lower()} has no mesh nodes. "
                             "Check the mesh and select the geometry again.")
        groups.append((kind, nodes))
    if not groups:
        raise ValueError(f"{object_name(obj)}: select geometry on the meshed solid.")
    if any(not nodes <= mapping.keys() for _, nodes in groups):
        raise ValueError(f"{object_name(obj)}: node IDs do not belong to this mesh.")
    return [(kind, {mapping[n] for n in nodes}) for kind, nodes in groups]


def boundary_nodes(obj, fm, mapping):
    return set().union(*(nodes for _, nodes in selections(obj, fm, mapping)))


def _exterior(job):
    """Yield each exterior face and a node inside its owner for orienting pressure."""
    if "boundary_faces" in job:
        for facet in job["boundary_faces"]:
            yield tuple(facet["nodes"]), None  # outward Tri6
        return
    faces = {}
    tet_faces = tuple(itertools.combinations(range(4), 3))
    for element in job["elements"]:
        if isinstance(element, dict):
            rows, sides = element["nodes"], FACES[element["type"]]
        else:
            rows, sides = element, tet_faces
        for side in sides:
            face = tuple(rows[i] for i in side)
            key = tuple(sorted(face))
            if key in faces:
                faces[key] = None
            else:
                faces[key] = (face, next(n for n in rows if n not in face))
    yield from (entry for entry in faces.values() if entry is not None)


def _edges(faces):
    seen = set()
    for face, _ in faces:
        count = 3 if len(face) == 6 else len(face)
        for i in range(count):
            edge = tuple(sorted((face[i], face[(i + 1) % count])))
            if edge not in seen:
                seen.add(edge)
                yield (edge + (face[3 + i],) if len(face) == 6 else edge), None


def _quadrature(kind):
    """Shape values, reference gradients and weights on unit elements."""
    import numpy as np

    if kind in ("line3", "tri6"):
        # Curved edges and faces have non-polynomial arc length and area.
        points, weights = np.polynomial.legendre.leggauss(6)
        rule = list(zip((points + 1) / 2, weights / 2))
        if kind == "line3":
            for t, w in rule:
                yield w, [(1-t)*(1-2*t), t*(2*t-1), 4*t*(1-t)], [[4*t-3, 4*t-1, 4-8*t]]
        else:
            for (u, a), (t, b) in itertools.product(rule, repeat=2):
                v = (1-u) * t
                bary = np.array([1-u-v, u, v])
                db = np.array([[-1, 1, 0], [-1, 0, 1]])
                following = np.roll(bary, -1)
                shape = np.r_[bary * (2*bary-1), 4*bary*following]
                gradients = np.c_[db * (4*bary-1), 4*(db*following + bary*np.roll(db, -1, axis=1))]
                yield a * b * (1-u), shape, gradients
        return

    gauss = [(1 + sign / math.sqrt(3)) / 2 for sign in (-1, 1)]
    if kind == "wedge6":
        base = [(1/6, 1/6, 1/6), (2/3, 1/6, 1/6), (1/6, 2/3, 1/6)]
    else:
        base = [(r, s, .25) for r in gauss for s in gauss]
    for r, s, weight in base:
        if kind == "wedge6":
            q = np.array([1-r-s, r, s])
            dq = np.array([[-1, 1, 0], [-1, 0, 1]])
        else:
            q = np.array([(1-r)*(1-s), r*(1-s), r*s, (1-r)*s])
            dq = np.array([[s-1, 1-s, s, -s], [r-1, -r, r, 1-r]])
        if kind == "quad4":
            yield weight, q, dq
            continue
        for t in gauss:
            # A pyramid is a collapsed brick with a single apex DOF.
            top = np.ones(1) if kind == "pyramid5" else q
            dtop = np.zeros((2, 1)) if kind == "pyramid5" else dq
            gradients = np.vstack((np.c_[(1-t)*dq, t*dtop], np.r_[-q, top]))
            yield weight / 2, np.r_[(1-t)*q, t*top], gradients


def _integrate(xyz, kind, normal=False):
    """Consistent nodal weights. For pressure integrate oriented area vectors."""
    import numpy as np

    xyz = xyz - xyz[:, :1, :]
    if kind == "line2":
        length = np.linalg.norm(xyz[:, 1], axis=1)
        return np.repeat(length[:, None] / 2, 2, axis=1)
    if kind == "tri3":
        area = np.cross(xyz[:, 1], xyz[:, 2]) / 2
        scale = area if normal else np.linalg.norm(area, axis=1)
        return np.repeat(scale[:, None] / 3, 3, axis=1)
    if kind == "tet4":
        volume = np.abs(np.linalg.det(xyz[:, 1:])) / 6
        return np.repeat(volume[:, None] / 4, 4, axis=1)
    result = np.zeros(xyz.shape if normal else xyz.shape[:2])
    for weight, values, gradients in _quadrature(kind):
        jacobian = gradients @ xyz
        if kind == "line3":
            scale = np.linalg.norm(jacobian[:, 0], axis=1)
        elif kind in ("quad4", "tri6"):
            area = np.cross(jacobian[:, 0], jacobian[:, 1])
            scale = area if normal else np.linalg.norm(area, axis=1)
        else:
            scale = np.linalg.det(jacobian)
            if np.any(scale <= 0):
                raise ValueError(f"Invalid {kind} volume. Check the mesh before applying self-weight.")
        result += weight * scale[:, None] * (np.asarray(values)[:, None] if normal else values)
    return result


def _append(job, loads):
    import numpy as np

    if not np.isfinite(loads).all():
        raise ValueError("The applied load must be finite. Check the mesh and the load magnitude.")
    for node, component in zip(*np.nonzero(loads)):
        job["loads"].append(dict(node=int(node), component=int(component), value=float(loads[node, component])))


class Loads:
    """Reuse the exterior of the mesh across force and pressure constraints."""

    def __init__(self, job):
        self.job = job

    @cached_property
    def faces(self):
        return list(_exterior(self.job))

    @cached_property
    def xyz(self):
        import numpy as np

        return np.asarray(self.job["nodes"], dtype=float)

    def _selected(self, groups, edge):
        result = defaultdict(list)
        covered = set()
        entities = _edges(self.faces) if edge else self.faces
        for rows, inside in entities:
            matches = [i for i, (_, selection) in enumerate(groups) if selection.issuperset(rows)]
            if matches:
                result[len(rows)].append((rows, inside))
                covered.update(matches)
        if len(covered) != len(groups):
            kind = "edge" if edge else "face"
            raise ValueError(f"Select a complete exterior mesh {kind} for each reference.")
        return result

    def force(self, groups, force):
        import numpy as np

        kinds = {kind for kind, _ in groups}
        if len(kinds) != 1:
            raise ValueError("Use separate force constraints for faces, edges and vertices.")
        weights = np.zeros(len(self.xyz))
        if "Vertex" in kinds:
            weights[list(set().union(*(group for _, group in groups)))] = 1
        else:
            edge = "Edge" in kinds
            types = {2: "line2", 3: "line3"} if edge else {3: "tri3", 4: "quad4", 6: "tri6"}
            for size, selected in self._selected(groups, edge).items():
                rows = np.array([face for face, _ in selected])
                np.add.at(weights, rows, _integrate(self.xyz[rows], types[size]))
        total = weights.sum()
        if not math.isfinite(total) or total <= 0:
            raise ValueError("The selected geometry has zero length or area. Check the mesh.")
        _append(self.job, weights[:, None] * (np.asarray(list(force)) / total))

    def pressure(self, groups, pressure):
        import numpy as np

        if any(kind != "Face" for kind, _ in groups):
            raise ValueError("Select exterior faces for a pressure load.")
        forces = np.zeros_like(self.xyz)
        for size, selected in self._selected(groups, False).items():
            rows = np.array([face for face, _ in selected])
            xyz = self.xyz[rows]
            area = _integrate(xyz, {3: "tri3", 4: "quad4", 6: "tri6"}[size], normal=True)
            if size != 6:
                toward = self.xyz[[inside for _, inside in selected]] - xyz[:, 0]
                inward = np.sum(area.sum(axis=1) * toward, axis=1) > 0
                area[inward] *= -1
            np.add.at(forces, rows, -pressure * area)
        _append(self.job, forces)

    def gravity(self, acceleration, materials):
        import numpy as np

        # Convert kg/m³ to tonne/mm³. A tonne times mm/s² is a newton.
        density = {m.get("region", 1): m["density_kg_per_m3"] * 1e-12 for m in materials}
        masses = np.zeros(len(self.xyz))
        groups = defaultdict(list)
        for element in self.job["elements"]:
            if isinstance(element, dict):
                groups[element["type"], element["region"]].append(element["nodes"])
            else:
                groups["tet4", 1].append(element)
        for (kind, region), elements in groups.items():
            rows = np.asarray(elements)
            volumes = _integrate(self.xyz[rows], kind)
            np.add.at(masses, rows, volumes * density[region])
        _append(self.job, masses[:, None] * np.asarray(acceleration))


def check_restraints(job, ids):
    """Check whether the prescribed DOFs remove the six rigid modes of each free solid."""
    if "contact" in job:
        # Active contact can constrain motion between otherwise independent solids.
        return
    if not job["dirichlet"]:
        raise ValueError("Add a fixed support or constrain displacement to prevent rigid body motion.")
    import numpy as np

    parent = list(range(len(ids)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for element in job["elements"]:
        rows = element["nodes"] if isinstance(element, dict) else element
        first = root(rows[0])
        for node in rows[1:]:
            parent[root(node)] = first

    bodies = {root(i): [] for i in range(len(ids))}
    for dof in job["dirichlet"]:
        bodies[root(dof["node"])].append((dof["node"], dof["component"]))
    xyz = np.asarray(job["nodes"], dtype=float)
    for first, prescribed in bodies.items():
        if len(prescribed) >= 6:
            nodes, axes = np.asarray(prescribed).T
            positions = xyz[nodes]
            positions -= positions.mean(axis=0)
            scale = np.max(np.abs(positions))
            if scale:
                directions = np.eye(3)[axes]
                moments = np.cross(positions / scale, directions)
                if np.linalg.matrix_rank(np.c_[directions, moments]) == 6:
                    continue
        raise ValueError(f"The solid containing mesh node {ids[first]} can still move or rotate. "
                         "Add a fixed support on a face or restrain more displacement directions.")
