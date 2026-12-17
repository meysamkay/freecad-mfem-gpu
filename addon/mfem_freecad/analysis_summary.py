# SPDX-License-Identifier: MIT
"""Read-only information for MFEM Job Control, taken from the active FEM model."""

from .bridge import solid_materials
from .tet10_controls import material_fields


def mesh_info(mesh):
    if mesh is None:
        return "", ""
    fm = mesh.FemMesh
    count = getattr(fm, "VolumeCount", 0)
    if not count:
        return "", "Generate a solid volume mesh."
    first = next(iter(fm.Volumes))
    size = len(fm.getElementNodes(first))
    family = {4: "Tet4", 10: "Tet10", 8: "Hex8", 6: "Wedge6", 5: "Pyramid5"}.get(size)
    if not family:
        return "", f"Unsupported {size}-node volumes. Choose a first-order mesh."
    # Mixed linear meshes have no single family. Do not scan the entire
    # connectivity whenever a device or analysis combo is changed.
    if size in (5, 6, 8):
        family = "Linear solid"
    return family, f"{fm.NodeCount:,} nodes · {count:,} elements"


def material_info(analysis, fallback, nonlinear):
    materials = solid_materials(analysis)
    if not materials:
        return "Solver properties" if fallback else "Add a solid material."
    if len(materials) > 1:
        return "\n".join(m.Material.get("Name") or m.Label for m in materials)
    material = materials[0]
    name = material.Material.get("Name") or material.Label
    try:
        fields = material_fields(material, nonlinear=nonlinear)
    except ValueError as error:
        return str(error)
    if "young_modulus" in fields:
        modulus = fields["young_modulus"]
        unit = f"{modulus / 1000:g} GPa" if modulus >= 1000 else f"{modulus:g} MPa"
        detail = f"E {unit} · ν {fields['poisson_ratio']:g}"
    else:
        detail = "Orthotropic"
    if "density_kg_per_m3" in fields:
        detail += f" · {fields['density_kg_per_m3']:g} kg/m³"
    return f"{name}\n{detail}"


def boundary_info(analysis):
    supports, loads, contacts, unknown = [], [], [], []
    for obj in analysis.Group if analysis else ():
        if getattr(obj, "Suppressed", False):
            continue
        kind = getattr(obj, "Kind", None)
        proxy = getattr(getattr(obj, "Proxy", None), "Type", None)
        label = obj.Label
        if label == obj.Name:
            label = {
                "Fem::ConstraintFixed": "Fixed support", "Fem::ConstraintDisplacement": "Displacement",
                "Fem::ConstraintForce": "Force", "Fem::ConstraintPressure": "Pressure",
                "Fem::ConstraintSelfWeight": "Self-weight", "Fem::ConstraintContact": "Contact",
            }.get(proxy or obj.TypeId, label)
        if obj.isDerivedFrom("Fem::ConstraintFixed") or kind == "Displacement":
            supports.append(label)
        elif obj.isDerivedFrom("Fem::ConstraintDisplacement"):
            values = [f"{axis.upper()} {getattr(obj, axis + 'Displacement').Value:g} mm"
                      for axis in "xyz" if not getattr(obj, axis + "Free")]
            supports.append(f"{label} ({', '.join(values) or 'all free'})")
        elif obj.isDerivedFrom("Fem::ConstraintForce"):
            loads.append(f"{label} ({obj.Force.getValueAs('N').Value:g} N)")
        elif obj.isDerivedFrom("Fem::ConstraintPressure"):
            sign = -1 if obj.Reversed else 1
            loads.append(f"{label} ({sign * obj.Pressure.getValueAs('MPa').Value:g} MPa)")
        elif proxy == "Fem::ConstraintSelfWeight":
            loads.append(f"{label} ({obj.GravityAcceleration.getValueAs('m/s^2').Value:g} m/s²)")
        elif kind == "Load":
            loads.append(f"{obj.Label} ({obj.Force.Length:g} N)")
        elif obj.isDerivedFrom("Fem::ConstraintContact"):
            slope = obj.Slope.getValueAs("MPa/mm").Value
            friction = f", μ {obj.FrictionCoefficient:g}" if obj.Friction else ""
            contacts.append(f"{label} ({obj.SurfaceBehavior}, {slope:g} MPa/mm{friction})")
        elif kind == "Contact" or getattr(obj, "MFEMContactRole", "") == "Pair":
            contacts.append(label)
        elif obj.TypeId.startswith("Fem::Constraint"):
            unknown.append(obj.Label)
    return [
        ("Supports", supports, "Add a fixed support or displacement."),
        ("Loads", loads, "None"),
        ("Contact", contacts, ""),
        ("Unsupported", unknown, ""),
    ]
