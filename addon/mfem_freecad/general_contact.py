# SPDX-License-Identifier: MIT
"""Persistent FreeCAD definitions for named surface pairs."""

from itertools import combinations
import math

from .model import prop
from .contact import face_shape, object_name


def definitions(analysis, role):
    return [obj for obj in analysis.Group if getattr(obj, "MFEMContactRole", None) == role]


def native_contacts(analysis):
    return [obj for obj in analysis.Group if not getattr(obj, "Suppressed", False)
            and obj.isDerivedFrom("Fem::ConstraintContact")] if analysis else []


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


def _native_contact(obj, used):
    # Use the same order as FEM's contact mesh sets. The final face is the
    # master. All preceding faces belong to the slave surface.
    references = [(geo, [name]) for geo, names in obj.References
                  for name in ([names] if isinstance(names, str) else names)]
    name = object_name(obj)
    if len(references) < 2:
        raise ValueError(f"{name}: select the slave face(s), then one master face.")
    if obj.SurfaceBehavior != "Linear" or obj.Adjust.Value or obj.EnableThermalContact:
        raise ValueError(f"{name}: choose Linear contact, zero adjustment and no thermal contact.")
    penalty = obj.Slope.getValueAs("MPa/mm").Value
    if not 0 < penalty < math.inf:
        raise ValueError(f"{name}: set a positive contact slope in MPa/mm.")
    slave, master = obj.Name + ".slave", obj.Name + ".master"
    used[slave] = obj, references[:-1]
    used[master] = obj, references[-1:]
    spec = dict(id=obj.Name, slave=slave, master=master, penalty_N_per_mm3=penalty)
    if obj.Friction:
        stick = obj.StickSlope.getValueAs("MPa/mm").Value
        if not (0 <= obj.FrictionCoefficient < math.inf and 0 < stick < math.inf):
            raise ValueError(f"{name}: set a nonnegative friction coefficient and positive stick slope.")
        spec["friction"] = dict(coefficient=obj.FrictionCoefficient, tangential_stiffness_MPa_per_mm=stick)
    return spec


def export_pairs(analysis, pairs, elements, mesh, mapping, *, curved=False):
    from .gmsh_tet10 import OUTWARD_FACES, matches_normal

    surfaces = set(definitions(analysis, "Surface"))
    specs, used = [], {}
    paired = set()
    for pair in pairs:
        if pair.isDerivedFrom("Fem::ConstraintContact"):
            specs.append(_native_contact(pair, used))
            continue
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
            used[surface.Name] = surface, surface.References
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
    points = mesh.Nodes
    coordinates = {row: points[node] for node, row in mapping.items()}

    def same_side(ref, face):
        row, local = ref
        tet = elements[row]["nodes"] if curved else elements[row]
        return matches_normal(face, *(coordinates[tet[i]] for i in OUTWARD_FACES[local][:3]),
                              coordinates[tet[local]])

    sets = []
    for name, (surface, references) in used.items():
        faces = set()
        for _, face in _faces(references, surface):
            nodes = set(mesh.getNodesByFace(face))
            if not nodes or not nodes <= mapping.keys():
                raise ValueError(f"{surface.Label}: each selected CAD face needs nodes in the volume mesh.")
            group = {mapping[node] for node in nodes}
            rows = {row for nodes, row in exterior if nodes <= group}
            if surface.isDerivedFrom("Fem::ConstraintContact"):
                rows = {ref for ref in rows if same_side(ref, face)}
            if not rows:
                raise ValueError(f"{surface.Label}: each selected CAD face needs exterior mesh facets. "
                                 "Mesh both solids in one compound. Turn off Gmsh Coherence Mesh or Netgen Glue and remesh.")
            faces.update(rows)
        if not faces:
            raise ValueError(f"{object_name(surface)}: select exterior CAD faces.")
        sets.append(dict(id=name, faces=[dict(element=row, face=face) for row, face in sorted(faces)]))
    by_name = {s["id"]: {(f["element"], f["face"]) for f in s["faces"]} for s in sets}
    facets = {(row, face): nodes for nodes, (row, face) in exterior}
    for spec in specs:
        slave_faces, master_faces = by_name[spec["slave"]], by_name[spec["master"]]
        if slave_faces & master_faces:
            raise ValueError(f"{spec['id']}: select distinct exterior mesh faces on the two contact sides.")
        if curved or "search_distance_mm" not in spec:
            slave_nodes = set().union(*(facets[face] for face in slave_faces))
            if any(slave_nodes.intersection(facets[face]) for face in master_faces):
                raise ValueError(f"{spec['id']}: contact requires disjoint master and slave nodes. "
                                 "Turn off Gmsh Coherence Mesh or Netgen Glue and remesh both solids in one compound.")
        if "search_distance_mm" not in spec:
            # FreeCAD's linear contact object has no search radius. Pad by
            # one local facet diameter so two parallel faces remain candidates
            # after a step closes the initial gap. This does not adjust the gap.
            spec["search_distance_mm"] = max(
                (coordinates[a] - coordinates[b]).Length
                for ref in slave_faces | master_faces for a, b in combinations(facets[ref], 2)
            )
    return dict(type="surface_pairs", surfaces=sets, pairs=specs)
