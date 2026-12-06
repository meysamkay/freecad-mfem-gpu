# SPDX-License-Identifier: MIT
"""Translate native FEM loads and solid material assignments to Tet10 jobs."""

import math

from .material_calibration import export_calibration


def elastic_properties(obj):
    import FreeCAD as App

    material = obj.Material
    young = material.get("YoungsModulus", material.get("YoungModulus"))
    return dict(
        young_modulus=App.Units.Quantity(young).getValueAs("MPa").Value,
        poisson_ratio=float(material["PoissonRatio"]),
    )


def material_fields(obj, *, nonlinear=False):
    import FreeCAD as App

    fields = export_calibration(obj, nonlinear=nonlinear) or elastic_properties(obj)
    if "density_kg_per_m3" not in fields and "Density" in obj.Material:
        fields["density_kg_per_m3"] = App.Units.Quantity(obj.Material["Density"]).getValueAs("kg/m^3").Value
    return fields


def referenced_shapes(obj):
    from femmesh.meshtools import sub_shape_at_global_placement

    for geo, names in obj.References:
        if isinstance(names, str):
            names = [names]
        for name in names or [""]:
            shape = sub_shape_at_global_placement(geo, name)
            if shape.isNull():
                raise ValueError(f"{obj.Label}: empty geometry reference.")
            yield shape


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
        raise ValueError(f"{obj.Label}: Tet10 self-weight applies to the whole mesh.")
    direction = obj.GravityDirection
    length = direction.Length
    if not math.isfinite(length) or length <= 0:
        raise ValueError(f"{obj.Label}: gravity direction must be finite and nonzero.")
    magnitude = obj.GravityAcceleration.getValueAs("mm/s^2").Value
    acceleration = job.setdefault("body_acceleration_mm_per_s2", [0.0] * 3)
    for i in range(3):
        acceleration[i] += magnitude * (direction[i] / length)
