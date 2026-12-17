# SPDX-License-Identifier: MIT
"""Translate native FEM loads and solid material assignments to MFEM jobs."""

import math

from .contact import object_name
from .material_calibration import export_calibration
from .native_loads import referenced_shapes


def elastic_properties(obj):
    import FreeCAD as App

    material = obj.Material
    young = material.get("YoungsModulus", material.get("YoungModulus"))
    try:
        modulus = App.Units.Quantity(young).getValueAs("MPa").Value if young else 0
        poisson = float(material["PoissonRatio"])
        if not (math.isfinite(modulus) and modulus > 0 and -1 < poisson < .5):
            raise ValueError
    except (TypeError, ValueError, KeyError, RuntimeError, OverflowError) as error:
        raise ValueError(f"{object_name(obj)}: set a positive Young's modulus with units "
                         "and a Poisson ratio between −1 and 0.5 in the solid material.") from error
    return dict(young_modulus=modulus, poisson_ratio=poisson)


def material_fields(obj, *, nonlinear=False):
    import FreeCAD as App

    fields = export_calibration(obj, nonlinear=nonlinear) or elastic_properties(obj)
    if "density_kg_per_m3" not in fields and obj.Material.get("Density"):
        try:
            density = App.Units.Quantity(obj.Material["Density"]).getValueAs("kg/m^3").Value
            if not math.isfinite(density) or density < 0:
                raise ValueError
            fields["density_kg_per_m3"] = density
        except (TypeError, ValueError, RuntimeError, OverflowError) as error:
            raise ValueError(f"{object_name(obj)}: enter a valid density, for example 7850 kg/m³.") from error
    return fields


def homogeneous_material(fm, ids, obj):
    if obj.References:
        covered = set()
        for shape in referenced_shapes(obj):
            if not shape.Solids:
                raise ValueError(f"{object_name(obj)}: assign the material to complete CAD solids.")
            for solid in shape.Solids:
                covered.update(fm.getNodesBySolid(solid))
        if not covered.issuperset(ids):
            raise ValueError(f"{object_name(obj)}: the material must cover the entire Tet4 mesh. "
                             "Clear the solid references to assign it to all volumes.")
    return material_fields(obj, nonlinear=True)


def export_materials(job, fm, ids, materials, family="Tet10", *, nonlinear=False):
    if not materials:
        return
    if len(materials) == 1 and not materials[0].References:
        job["material"] = material_fields(materials[0], nonlinear=nonlinear)
        return

    volumes = [set(ids[row] for row in el["nodes"]) for el in job["elements"]]
    assigned = {}
    regions = []
    default = None
    for region, obj in enumerate(materials, 1):
        if not obj.References:
            if default is not None:
                raise ValueError(f"Use at most one {family} material without solid references.")
            default = obj, region
            continue
        selected = set()
        for shape in referenced_shapes(obj):
            if shape.ShapeType not in ("Solid", "CompSolid", "Compound") or not shape.Solids:
                raise ValueError(f"{obj.Label}: select CAD solids for {family} materials.")
            for solid in shape.Solids:
                nodes = set(fm.getNodesBySolid(solid))
                matching = {i for i, volume in enumerate(volumes) if volume <= nodes}
                if not matching:
                    raise ValueError(f"{obj.Label}: a referenced solid has no complete {family} volumes.")
                selected.update(matching)
        if assigned.keys() & selected:
            raise ValueError(f"{obj.Label}: overlapping {family} material assignments.")
        assigned.update(dict.fromkeys(selected, region))
        regions.append(dict(region=region, **material_fields(obj, nonlinear=nonlinear)))

    remaining = set(range(len(volumes))) - assigned.keys()
    if remaining:
        if default is None:
            raise ValueError(f"Some {family} volumes have no assigned solid material.")
        obj, region = default
        assigned.update(dict.fromkeys(remaining, region))
        regions.append(dict(region=region, **material_fields(obj, nonlinear=nonlinear)))
    for i, element in enumerate(job["elements"]):
        element["region"] = assigned[i]
    job["region_materials"] = sorted(regions, key=lambda entry: entry["region"])
    del job["material"]


def export_pressure(job, fm, ids, obj):
    def corners(nodes):
        return frozenset(nodes[:3])

    tagged = {}
    for face in job["boundary_faces"]:
        tagged.setdefault(face["tag"], set()).add(corners([ids[row] for row in face["nodes"]]))
    exterior = set().union(*tagged.values())
    selected = set()
    for shape in referenced_shapes(obj):
        if shape.ShapeType != "Face":
            raise ValueError(f"{obj.Label}: select CAD faces for Tet10 pressure.")
        facets = {corners(fm.getElementNodes(e)) for e in fm.getFacesByFace(shape)}
        if not facets or not facets <= exterior:
            raise ValueError(f"{obj.Label}: pressure requires meshed exterior CAD faces.")
        selected.update(facets)
    tags = [tag for tag, facets in tagged.items() if facets <= selected]
    if not selected or set().union(*(tagged[tag] for tag in tags)) != selected:
        raise ValueError(f"{obj.Label}: pressure requires complete exterior CAD face tags.")
    pressure = obj.Pressure.getValueAs("MPa").Value * (-1 if obj.Reversed else 1)
    job.setdefault("surface_loads", []).extend(dict(tag=tag, pressure_MPa=pressure) for tag in tags)


def export_self_weight(job, obj):
    if obj.References:
        raise ValueError(f"{obj.Label}: self-weight applies to the whole mesh.")
    direction = obj.GravityDirection
    length = direction.Length
    if not math.isfinite(length) or length <= 0:
        raise ValueError(f"{obj.Label}: gravity direction must be finite and nonzero.")
    magnitude = obj.GravityAcceleration.getValueAs("mm/s^2").Value
    if not math.isfinite(magnitude):
        raise ValueError(f"{obj.Label}: enter a finite gravity acceleration.")
    acceleration = job.setdefault("body_acceleration_mm_per_s2", [0.0] * 3)
    for i in range(3):
        acceleration[i] += magnitude * (direction[i] / length)
