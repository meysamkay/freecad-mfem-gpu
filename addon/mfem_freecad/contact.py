# SPDX-License-Identifier: MIT
"""Geometry-derived rigid contact planes; shared by the editor and exporter."""


def object_name(obj):
    return obj.Label if obj.Label == obj.Name else f"{obj.Label} ({obj.Name})"


def face_shape(obj, name, selection=None):
    import Part
    from femmesh.meshtools import sub_shape_at_global_placement

    source = object_name(obj) if obj is not None else "deleted CAD object"
    reference = f"{source}.{name}"
    if selection is not None:
        reference = f"{object_name(selection)}: {reference}"
    if not name.rsplit(".", 1)[-1].startswith("Face"):
        raise ValueError(f"{reference}: select a CAD face, not an edge or a whole object.")
    try:
        face = sub_shape_at_global_placement(obj, name) if obj is not None and obj.Document is not None else None
    except (AttributeError, ValueError, RuntimeError) as error:
        raise ValueError(f"{reference}: the selected face no longer exists. Select it again.") from error
    if not isinstance(face, Part.Shape) or face.isNull() or face.ShapeType != "Face":
        raise ValueError(f"{reference}: the selected face no longer exists. Select it again.")
    return face


def contact_plane(references, master, *, selection=None):
    """Return normal, offset and initial vertex gap in document coordinates."""
    import FreeCAD as App
    import Part

    if not references:
        raise ValueError("Select at least one face on the deformable body.")
    if not master or not master[0] or len(master[1]) != 1:
        raise ValueError("Select one planar face on the rigid support.")
    support, names = master
    face = face_shape(support, names[0], selection)
    if not isinstance(face.Surface, Part.Plane):
        raise ValueError("The rigid support face must be flat. Curved contact is not supported.")
    vertices, centers = [], []
    for body, faces in references:
        if body.Document != support.Document:
            raise ValueError("Both contact sides must belong to the same document.")
        if body == support:
            raise ValueError("Choose a separate rigid support, not another face of the same body.")
        for name in faces:
            vertices.extend(v.Point for v in face_shape(body, name, selection).Vertexes)
        centers.append(body.getSubObject("").CenterOfMass)
    if not vertices:
        raise ValueError("Select complete CAD faces on the deformable body.")
    u0, u1, v0, v1 = face.ParameterRange
    normal = face.normalAt((u0 + u1) / 2, (v0 + v1) / 2)
    normal.normalize()
    toward = sum(centers, App.Vector()) / len(centers) - face.CenterOfMass
    if abs(normal.dot(toward)) < 1e-9:
        raise ValueError("The rigid plane crosses the deformable body. Choose its opposing support face.")
    if normal.dot(toward) < 0:
        normal = -normal
    offset = normal.dot(face.CenterOfMass)
    gap = min(normal.dot(p) - offset for p in vertices)
    if gap < -1e-7:
        raise ValueError("The selected faces initially penetrate the rigid plane. Move the geometry apart first.")
    return normal, offset, max(0.0, gap)
