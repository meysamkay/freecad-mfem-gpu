# SPDX-License-Identifier: MIT
"""Persistent FreeCAD definitions for named surface pairs."""

from itertools import combinations
import math

from .model import prop
from .contact import face_shape, object_name


def definitions(analysis, role):
    return [obj for obj in analysis.Group if getattr(obj, "MFEMContactRole", None) == role]


def _faces(references, selection=None):
    for obj, names in references:
        for name in (names,) if isinstance(names, str) else names:
            yield obj, face_shape(obj, name, selection)


def make_surface(analysis, label, references):
    label = label.strip()
    references = list(references)
    if not label or not list(_faces(references)):
        raise ValueError("Enter a contact set name and select at least one CAD face.")
    obj = analysis.Document.addObject("App::FeaturePython", "MFEMContactSet")
    obj.Label = label
    prop(obj, "String", "MFEMContactRole", "Surface", "Contact")
    obj.setEditorMode("MFEMContactRole", 2)
    prop(obj, "LinkSubList", "References", references, "Contact")
    analysis.addObject(obj)
    return obj


def make_pair(analysis, slave, master, penalty, distance):
    surfaces = definitions(analysis, "Surface")
    if slave == master or slave not in surfaces or master not in surfaces:
        raise ValueError("Choose two distinct contact sets in this analysis.")
    if any({pair.Slave.Name, pair.Master.Name} == {slave.Name, master.Name}
           for pair in definitions(analysis, "Pair") if pair.Slave and pair.Master):
        raise ValueError("These contact sets are already paired.")
    if not math.isfinite(penalty) or penalty <= 0 or not math.isfinite(distance) or distance < 0:
        raise ValueError("Contact penalty must be positive and search distance must be nonnegative.")
    obj = analysis.Document.addObject("App::FeaturePython", "MFEMContactPair")
    obj.Label = f"{slave.Label} ↔ {master.Label}"
    prop(obj, "String", "MFEMContactRole", "Pair", "Contact")
    obj.setEditorMode("MFEMContactRole", 2)
    prop(obj, "Link", "Slave", slave, "Contact")
    prop(obj, "Link", "Master", master, "Contact")
    prop(obj, "Float", "NormalPenalty", penalty, "Contact", "Normal penalty in N/mm³.")
    prop(obj, "Distance", "SearchDistance", distance, "Contact", "Candidate search padding in mm.")
    prop(obj, "Enumeration", "FrictionLaw", ["Frictionless", "Coulomb"], "Friction")
    prop(obj, "Float", "FrictionCoefficient", 0.3, "Friction", "Dimensionless Coulomb coefficient.")
    prop(obj, "Float", "TangentialStiffness", 1000.0, "Friction", "Tangential penalty in MPa/mm.")
    analysis.addObject(obj)
    return obj


def suggest_pairs(analysis, distance):
    if not math.isfinite(distance) or distance < 0:
        raise ValueError("Pair suggestion distance must be finite and nonnegative.")
    paired = {frozenset((p.Slave.Name, p.Master.Name)) for p in definitions(analysis, "Pair")
              if p.Slave and p.Master}
    surfaces = sorted(definitions(analysis, "Surface"), key=lambda obj: obj.Name)
    # Compare individual face boxes. Sets that share a CAD object can be
    # paired manually when they represent different bodies.
    bounds = {}
    for surface in surfaces:
        faces = list(_faces(surface.References, surface))
        bounds[surface.Name] = ({obj.Name for obj, _ in faces}, [face.BoundBox for _, face in faces])
    for a, b in combinations(surfaces, 2):
        if frozenset((a.Name, b.Name)) in paired:
            continue
        owners_a, boxes_a = bounds[a.Name]
        owners_b, boxes_b = bounds[b.Name]
        if owners_a & owners_b:
            continue
        if any(all(getattr(x, axis + "Min") - distance <= getattr(y, axis + "Max") and
                   getattr(y, axis + "Min") <= getattr(x, axis + "Max") + distance
                   for axis in "XYZ") for x in boxes_a for y in boxes_b):
            yield a, b


def export_pairs(analysis, pairs, elements, mesh, mapping, *, curved=False):
    if curved:
        from .gmsh_tet10 import OUTWARD_FACES

        if len(pairs) != 1:
            raise ValueError("Nonlinear Tet10 contact requires one explicit pair.")
    surfaces = set(definitions(analysis, "Surface"))
    specs, used = [], {}
    paired = set()
    for pair in pairs:
        if pair.Slave not in surfaces or pair.Master not in surfaces or pair.Slave == pair.Master:
            raise ValueError(f"{pair.Label}: choose two distinct contact sets in this analysis.")
        key = frozenset((pair.Slave.Name, pair.Master.Name))
        if key in paired:
            raise ValueError(f"{pair.Label}: these contact sets are already paired.")
        paired.add(key)
        penalty, distance = pair.NormalPenalty, pair.SearchDistance.Value
        if not math.isfinite(penalty) or penalty <= 0 or not math.isfinite(distance) or distance < 0:
            raise ValueError(f"{pair.Label}: invalid contact penalty or search distance.")
        for surface in (pair.Slave, pair.Master):
            used[surface.Name] = surface
        spec = dict(id=pair.Name, slave=pair.Slave.Name, master=pair.Master.Name,
                    penalty_N_per_mm3=penalty, search_distance_mm=distance)
        if str(pair.FrictionLaw) == "Coulomb":
            coefficient, stiffness = pair.FrictionCoefficient, pair.TangentialStiffness
            if (not math.isfinite(coefficient) or coefficient < 0
                    or not math.isfinite(stiffness) or stiffness <= 0):
                raise ValueError(f"{pair.Label}: invalid Coulomb coefficient or tangential stiffness.")
            spec["friction"] = dict(coefficient=coefficient, tangential_stiffness_MPa_per_mm=stiffness)
        specs.append(spec)

    owners = {}
    for row, tet in enumerate(elements):
        for face in range(4):
            facet = ([tet["nodes"][i] for i in OUTWARD_FACES[face]]
                     if curved else tet[:face] + tet[face + 1:])
            owners.setdefault(frozenset(facet[:3]), []).append((frozenset(facet), (row, face)))
    exterior = [rows[0] for rows in owners.values() if len(rows) == 1]
    sets = []
    for name, surface in used.items():
        faces = set()
        for _, face in _faces(surface.References, surface):
            nodes = set(mesh.getNodesByFace(face))
            if not nodes or not nodes <= mapping.keys():
                raise ValueError(f"{surface.Label}: each selected CAD face needs nodes in the volume mesh.")
            group = {mapping[node] for node in nodes}
            rows = {row for nodes, row in exterior if nodes <= group}
            if not rows:
                raise ValueError(f"{surface.Label}: each selected CAD face needs exterior mesh facets.")
            faces.update(rows)
        if not faces:
            raise ValueError(f"{object_name(surface)}: select exterior CAD faces.")
        if curved and len(faces) != 1:
            raise ValueError(f"{surface.Label}: nonlinear Tet10 contact requires one Tri6 facet per set.")
        sets.append(dict(id=name, faces=[dict(element=row, face=face) for row, face in sorted(faces)]))
    if curved:
        facets = {(row, face): nodes for nodes, (row, face) in exterior}
        slave, master = (facets[ref["element"], ref["face"]] for surface in sets for ref in surface["faces"])
        if slave & master:
            raise ValueError("Nonlinear Tet10 contact requires disjoint master and slave nodes.")
    return dict(type="surface_pairs", surfaces=sets, pairs=specs)
