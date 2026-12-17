# SPDX-License-Identifier: MIT
"""FreeCAD JSON bridge. All units are mm, N and MPa."""

import itertools
import json
import math

from . import hybrid_mesh, tet10_controls
from .contact import contact_plane, object_name
from .native_loads import Loads, boundary_nodes, selections


def analysis_for(solver):
    return next((o for o in solver.InList if o.isDerivedFrom("Fem::FemAnalysis")), None)


def input_meshes(analysis):
    """Skip suppressed meshes and output meshes, including other solvers' results."""
    if analysis is None:
        return []
    outputs = {obj.Mesh for obj in analysis.Group
               if obj.isDerivedFrom("Fem::FemResultObject") and hasattr(obj, "Mesh")}
    return [obj for obj in analysis.Group
            if hasattr(obj, "FemMesh") and not getattr(obj, "Suppressed", False)
            and getattr(getattr(obj, "Proxy", None), "Type", "") != "Fem::MeshResult"
            and obj not in outputs]


def solid_materials(analysis):
    return [obj for obj in analysis.Group
            if hasattr(obj, "Material") and isinstance(obj.Material, dict)
            and getattr(obj, "Category", "Solid") == "Solid"
            and not getattr(obj, "Suppressed", False)] if analysis else []


def mesh_data(mesh, *, nodes_per_element=4):
    fm = mesh.FemMesh
    points = fm.Nodes
    ids = sorted(points)
    mapping = {n: i for i, n in enumerate(ids)}
    nodes = [[points[n].x, points[n].y, points[n].z] for n in ids]
    elements = []
    for e in fm.Volumes:
        conn = fm.getElementNodes(e)
        if len(conn) != nodes_per_element:
            if nodes_per_element == 10:
                raise ValueError("The quadratic volume mesh must contain only Tet10 elements.")
            raise ValueError(
                "Only linear tetrahedra are supported. Use first-order elements in Gmsh or Netgen and remesh."
            )
        elements.append([mapping[n] for n in conn])
    if not elements:
        raise ValueError("The selected FEM mesh has no tetrahedral volumes.")
    if set(itertools.chain.from_iterable(elements)) != set(range(len(nodes))):
        raise ValueError(
            "Mesh contains unused nodes. Export a volume mesh without orphan nodes."
        )
    return ids, nodes, elements


def surface_weights(nodes, elements, selected):
    faces = {}
    for tet in elements:
        for f in itertools.combinations(tet, 3):
            key = tuple(sorted(f))
            faces[key] = faces.get(key, 0) + 1
    weights = {}
    for face, count in faces.items():
        if count != 1 or not set(face) <= selected:
            continue
        a, b, c = [nodes[i] for i in face]
        u = [b[i] - a[i] for i in range(3)]
        v = [c[i] - a[i] for i in range(3)]
        cross = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
        area = math.sqrt(sum(x * x for x in cross)) / 2
        for i in face:
            weights[i] = weights.get(i, 0) + area / 3
    if not weights:
        raise ValueError("Select a complete exterior mesh face for load/contact.")
    return weights


def volume_geometry(mesh):
    fm = mesh.FemMesh
    sizes = {len(fm.getElementNodes(e)) for e in fm.Volumes}
    if sizes & {20, 27}:
        families = " and ".join(f"Hex{size}" for size in (20, 27) if size in sizes)
        correction = "Remesh with first-order Hex8 elements for FreeCAD."
        if 27 in sizes:
            correction += " To keep Hex27 elements, use a v2 JSON job with the mfem-solid CLI."
        raise ValueError(f"{families} volumes are unsupported by the FreeCAD exporter. {correction}")
    if sizes & hybrid_mesh.TYPES.keys():
        ids, nodes, elements = hybrid_mesh.export_geometry(fm)
        return "hybrid", ids, nodes, elements, []
    if 10 in sizes:
        from .gmsh_tet10 import export_geometry

        ids, nodes, raw = mesh_data(mesh, nodes_per_element=10)
        elements, faces = export_geometry(mesh, ids, raw)
        return "tet10", ids, nodes, elements, faces
    ids, nodes, elements = mesh_data(mesh)
    return "tet4", ids, nodes, elements, []


def export_job(solver):
    analysis = analysis_for(solver)
    if analysis is None:
        raise ValueError(f"{object_name(solver)}: add this solver to a FEM analysis.")
    meshes = input_meshes(analysis)
    mesh = solver.Mesh
    if mesh is None:
        if len(meshes) != 1:
            names = ", ".join(map(object_name, meshes)) or "none"
            raise ValueError(
                f"{object_name(analysis)}: select one volume mesh in the solver panel. "
                f"Available meshes: {names}."
            )
        mesh = solver.Mesh = meshes[0]
    elif mesh not in meshes:
        raise ValueError(
            f"{object_name(solver)}: {object_name(mesh)} is outside {object_name(analysis)}. "
            "Select a volume mesh in this analysis."
        )
    fm = mesh.FemMesh
    try:
        family, ids, nodes, elements, faces = volume_geometry(mesh)
    except ValueError as error:
        raise ValueError(f"{object_name(mesh)}: {error}") from error
    quadratic = family == "tet10"
    hybrid = family == "hybrid"
    v2 = family != "tet4"
    # Keep geometry helpers importable for headless utilities without FreeCAD.
    from .general_contact import definitions, export_pairs, native_contacts

    contacts = native_contacts(analysis)
    nonlinear = (getattr(solver, "AnalysisMode", "Default") == "Nonlinear Tet10"
                 or (quadratic and bool(contacts)))
    if nonlinear and (not quadratic or (str(solver.Device) != "cpu" and not contacts)):
        raise ValueError(
            f"{object_name(solver)} with {object_name(mesh)}: nonlinear Tet10 requires a Tet10 "
            "mesh and the CPU backend. Select CPU and a Tet10 mesh, or use Default analysis."
        )
    if hybrid and str(solver.Device) == "cuda" and any(e["type"] != "hex8" for e in elements):
        raise ValueError(
            f"{object_name(mesh)}: Wedge6, Pyramid5 and mixed linear solid jobs require the "
            "assembled CPU backend. Select CPU in Compute device."
        )
    mapping = {n: i for i, n in enumerate(ids)}
    settings = dict(
        relative_tolerance=solver.RelativeTolerance,
        absolute_tolerance=solver.AbsoluteTolerance,
    )
    if not (0 < solver.RelativeTolerance < 1 and math.isfinite(solver.AbsoluteTolerance)
            and solver.AbsoluteTolerance > 0):
        raise ValueError("Set relative tolerance between 0 and 1 and a positive absolute tolerance.")
    if (nonlinear or not v2) and (solver.LoadSteps < 1 or solver.MaxNewtonIterations < 1):
        raise ValueError("Choose at least one load step and one Newton iteration.")
    if nonlinear and solver.MaxCutbacks < 0:
        raise ValueError("Maximum cutbacks cannot be negative.")
    if not v2:
        settings = dict(steps=solver.LoadSteps, max_newton=solver.MaxNewtonIterations, **settings)
    job = dict(
        schema_version=2 if v2 else 1,
        units="mm_N_MPa",
        device=str(solver.Device),
        nodes=nodes,
        elements=elements,
        material=dict(
            young_modulus=solver.YoungModulus.getValueAs("MPa").Value,
            poisson_ratio=solver.PoissonRatio,
        ),
        solver=settings,
        dirichlet=[],
        loads=[],
    )
    if v2:
        job["node_ids"] = ids
    if quadratic:
        job["boundary_faces"] = faces
    if nonlinear:
        job["analysis"] = "nonlinear_neo_hookean"
        settings.update(steps=solver.LoadSteps, max_newton=solver.MaxNewtonIterations,
                        max_cutbacks=solver.MaxCutbacks,
                        record_accepted_subincrements=solver.RecordAcceptedSubincrements)
        if solver.AdaptiveIncrements:
            minimum, maximum, growth = solver.MinIncrement, solver.MaxIncrement, solver.IncrementGrowth
            if not (0 < minimum <= maximum <= 1 and math.isfinite(growth) and growth >= 1):
                raise ValueError("Adaptive increments require 0 < MinIncrement <= MaxIncrement <= 1 and finite IncrementGrowth >= 1.")
            settings["adaptive"] = dict(min_increment=minimum, max_increment=maximum, growth_factor=growth)
    schedule_text = getattr(solver, "LoadSchedule", "").strip()
    if (not v2 or nonlinear) and schedule_text:
        try:
            schedule = json.loads(schedule_text)
        except ValueError as exc:
            raise ValueError(f"LoadSchedule must be a JSON load_steps array. {exc}") from exc
        if not isinstance(schedule, list) or not schedule:
            raise ValueError("LoadSchedule must be a nonempty JSON load_steps array.")
        job["load_steps"] = schedule
    constraints = {}
    contact = set()
    planes = []
    deformable = []
    for obj in analysis.Group:
        if getattr(obj, "Suppressed", False):
            continue
        if getattr(getattr(obj, "Proxy", None), "Type", "") in (
                "Fem::MaterialMechanicalNonlinear", "Fem::MaterialReinforced"):
            raise ValueError(f"{object_name(obj)}: MFEM cannot use this material law. "
                             "Use an elastic solid material or suppress the unsupported law.")
    materials = solid_materials(analysis)
    if not materials and not getattr(solver, "UseFallbackMaterial", True):
        raise ValueError(f"{object_name(analysis)}: add a Solid Material using Model → Materials "
                         "and set Young's modulus and Poisson's ratio.")
    loads = Loads(job)
    if v2:
        tet10_controls.export_materials(job, fm, ids, materials,
                                        "Tet10" if quadratic else "linear hex/hybrid", nonlinear=nonlinear)
    elif len(materials) > 1:
        raise ValueError(
            "Multiple materials are not supported; use one homogeneous material."
        )
    elif materials:
        job["material"] = tet10_controls.homogeneous_material(fm, ids, materials[0])
    if "material" in job and job["material"].get("model") != "orthotropic":
        properties = job["material"]
        limit = .5 if v2 else .49
        if not (0 < properties["young_modulus"] < math.inf and -1 < properties["poisson_ratio"] < limit):
            name = object_name(materials[0] if materials else solver)
            raise ValueError(f"{name}: set a positive Young's modulus and a Poisson ratio "
                             f"greater than −1 and below {limit:g}.")
    for o in analysis.Group:
        if getattr(o, "Suppressed", False):
            continue
        if o.isDerivedFrom("Fem::ConstraintContact"):
            continue
        native_pressure = o.isDerivedFrom("Fem::ConstraintPressure")
        native_self_weight = getattr(getattr(o, "Proxy", None), "Type", None) == "Fem::ConstraintSelfWeight"
        if native_pressure:
            if o.EnableAmplitude:
                raise ValueError(f"{o.Label}: custom load amplitudes are not supported.")
            if quadratic and getattr(mesh, "Shape", None) and fm.FaceCount:
                tet10_controls.export_pressure(job, fm, ids, o)
            else:
                groups = selections(o, fm, mapping)
                try:
                    loads.pressure(groups, o.Pressure.getValueAs("MPa").Value * (-1 if o.Reversed else 1))
                except ValueError as error:
                    raise ValueError(f"{object_name(o)}: {error}") from error
            continue
        if native_self_weight:
            tet10_controls.export_self_weight(job, o)
            continue
        kind = getattr(o, "Kind", None)
        native_disp = o.isDerivedFrom('Fem::ConstraintDisplacement')
        native_force = o.isDerivedFrom('Fem::ConstraintForce')
        if (native_disp or native_force) and getattr(o, 'EnableAmplitude', False):
            raise ValueError(f"{object_name(o)}: custom load amplitudes are not supported.")
        if native_disp:
            if getattr(o, 'useFlowSurfaceForce', False):
                raise ValueError(f"{object_name(o)}: flow surface force coupling is not supported.")
            if any(getattr(o, 'has'+axis+'Formula', False) for axis in 'XYZ'):
                raise ValueError(f"{object_name(o)}: spatial displacement formulas are not supported.")
            if any(not getattr(o, "rot" + axis + "Free", True) for axis in "xyz"):
                raise ValueError(f"{object_name(o)}: solid elements have no rotational degrees of freedom. "
                                 "Leave the rotations free.")
            if all(getattr(o, axis + "Free") for axis in "xyz"):
                raise ValueError(f"{object_name(o)}: constrain at least one displacement direction.")
            kind = 'NativeDisplacement'
        if native_force:
            kind = 'NativeForce'
        native_fixed = o.isDerivedFrom("Fem::ConstraintFixed")
        if not kind and not native_fixed:
            if o.TypeId.startswith("Fem::Constraint"):
                raise ValueError(
                    f"{object_name(o)}: MFEM does not support this constraint. Suppress it or "
                    "use a fixed support, displacement, force, pressure or self-weight."
                )
            continue
        if native_fixed or kind in ("Displacement", "NativeDisplacement"):
            selected = boundary_nodes(o, fm, mapping)
            for n in selected:
                for c, axis in enumerate("XYZ"):
                    locked = native_fixed or (
                        not getattr(o, axis.lower() + "Free")
                        if native_disp else getattr(o, "Lock" + axis, False)
                    )
                    if locked:
                        if native_fixed:
                            value = 0.0
                        elif native_disp:
                            value = getattr(o, axis.lower() + "Displacement").getValueAs("mm").Value
                        else:
                            value = o.Displacement[c]
                        key = (n, c)
                        if key in constraints:
                            previous, owner = constraints[key]
                            if previous != value:
                                raise ValueError(
                                    f"{object_name(o)} conflicts with {object_name(owner)} at "
                                    f"mesh node {ids[n]}, {axis}: {value:g} mm versus {previous:g} mm. "
                                    "Remove a restraint or prescribe the same displacement."
                                )
                        constraints[key] = (value, o)
        elif kind in ("Load", "NativeForce"):
            if native_force:
                # FreeCAD resolves the selected direction and Reversed on recompute.
                direction = o.DirectionVector
                if not math.isfinite(direction.Length) or direction.Length == 0:
                    raise ValueError(f"{object_name(o)}: choose a nonzero force direction.")
                force = direction * (o.Force.getValueAs("N").Value / direction.Length)
            else:
                force = o.Force
            groups = selections(o, fm, mapping)
            try:
                loads.force(groups, force)
            except ValueError as error:
                raise ValueError(f"{object_name(o)}: {error}") from error
        elif kind == "Contact":
            selected = boundary_nodes(o, fm, mapping)
            if quadratic:
                correction = ("Nonlinear Tet10 contact requires named surface sets and an explicit pair."
                              if nonlinear else "Tet10 linear elasticity does not support contact.")
                raise ValueError(f"{object_name(o)}: {correction}")
            if hybrid:
                raise ValueError(f"{object_name(o)}: linear hex/hybrid jobs do not support contact.")
            if getattr(o, "ContactType", "Rigid support") == "Deformable bodies (small sliding)":
                master = getattr(o, "MasterFace", None)
                from .contact_mesh import stencils
                normal, _, _ = contact_plane(o.References, master, selection=o)
                master_ids = set(mesh.FemMesh.getNodesByFace(master[0].getSubObject(master[1][0])))
                if not master_ids or not master_ids <= mapping.keys():
                    raise ValueError("Mesh both deformable bodies together as separate solids; the second contact face is missing from the mesh.")
                if deformable:
                    raise ValueError("Only one deformable contact pair is currently supported per analysis.")
                deformable = stencils(nodes, elements, selected, {mapping[n] for n in master_ids}, list(normal))
                continue
            contact.update(selected)
            master = getattr(o, "MasterFace", None)
            if master and master[0]:
                normal, offset, _ = contact_plane(o.References, master, selection=o)
                # The master must not be part of this deformable volume mesh.
                support = master[0].getSubObject("")
                import FreeCAD as App
                for tet in elements:
                    center = sum((App.Vector(*nodes[n]) for n in tet), App.Vector()) / 4
                    if any(solid.isInside(center, 1e-7, True) for solid in support.Solids):
                        raise ValueError("The rigid support is included in the MFEM mesh. Mesh only the deformable body.")
                planes.append((normal, offset))
            else:
                normal = solver.PlaneNormal
                if normal.Length == 0:
                    raise ValueError("Contact plane normal must be nonzero.")
                planes.append((normal / normal.Length, solver.PlaneOffset.Value))
        else:
            raise ValueError(f"Unsupported boundary type: {kind}")
    if "body_acceleration_mm_per_s2" in job:
        materials = job["region_materials"] if "region_materials" in job else [job["material"]]
        if any(material.get("density_kg_per_m3", 0) <= 0 for material in materials):
            raise ValueError("Self-weight requires a native material density above zero for every volume.")
        if not quadratic:
            loads.gravity(job.pop("body_acceleration_mm_per_s2"), materials)
    if not v2:
        job["material"] = {key: job["material"][key] for key in ("young_modulus", "poisson_ratio")}
    job["dirichlet"] = [
        dict(node=n, component=c, value=v) for (n, c), (v, _) in sorted(constraints.items())
    ]
    if deformable:
        if contact:
            raise ValueError("Combining rigid and deformable contact in one analysis is not yet supported.")
        job["contact"] = dict(type="deformable_small_sliding", penalty=solver.ContactPenalty, pairs=deformable)
    if contact:
        normal, offset = planes[0]
        if any((n - normal).Length > 1e-7 or abs(d - offset) > 1e-7 for n, d in planes[1:]):
            raise ValueError("MFEM currently supports one rigid plane per analysis. Select coplanar support faces.")
        weights = surface_weights(nodes, elements, contact)
        job["contact"] = dict(
            type="rigid_plane",
            normal=list(normal),
            offset=offset,
            penalty=solver.ContactPenalty,
            nodes=[dict(node=n, area=w) for n, w in weights.items()],
        )
    pairs = definitions(analysis, "Pair") + contacts
    if pairs:
        if "contact" in job:
            raise ValueError("Use general surface pairs or legacy contact in this analysis.")
        if not nonlinear and (family != "tet4" or (str(solver.Device) != "cpu" and not contacts)):
            names = ", ".join(map(object_name, pairs))
            raise ValueError(
                f"{names} with {object_name(mesh)}: general surface-pair solving requires CPU "
                "Tet4 or nonlinear CPU Tet10. Select CPU and a supported mesh and analysis."
            )
        job["contact"] = export_pairs(analysis, pairs, elements, fm, mapping, curved=nonlinear)
    return job, ids


def import_result(solver, result, node_ids):
    import FreeCAD as App
    import ObjectsFem

    version = result.get("schema_version")
    if version not in (1, 2) or result.get("status") != "converged":
        raise ValueError(result.get("error", "Solver did not converge."))
    displacement = result["displacement"]
    if len(displacement) != len(node_ids) or any(
        len(v) != 3 or not all(math.isfinite(x) for x in v) for v in displacement
    ):
        raise ValueError("Invalid displacement result.")
    stress = result.get("nodal_cauchy_stress_MPa")
    if version == 2:
        family, ids, _, elements, _ = volume_geometry(solver.Mesh)
        if family == "tet4":
            raise ValueError("V2 result requires a Tet10 or linear hex/hybrid source mesh.")
        types = [element["type"] for element in elements]
        kind = types[0] if len(set(types)) == 1 else "mixed"
        if (result.get("element_type") != kind or result.get("node_ids") != ids or list(node_ids) != ids
                or kind == "mixed" and result.get("element_types") != types):
            raise ValueError("Result node IDs or element types do not match the source mesh.")
        if result.get("element_connectivity") != [element["nodes"] for element in elements]:
            raise ValueError("Result connectivity does not match the source mesh.")
        nonlinear = family == "tet10" and result.get("analysis") == "nonlinear_neo_hookean"
        if (family == "tet10" and not nonlinear or stress is not None) and (not stress or len(stress) != len(ids) or any(
            not isinstance(row, list) or len(row) != 6
            or not all(isinstance(value, (int, float)) and math.isfinite(value) for value in row)
            for row in stress
        )):
            raise ValueError("Invalid nodal stress result.")
    elif stress is not None and (not isinstance(stress, list) or len(stress) != len(node_ids)
                                 or any(not isinstance(row, list) or len(row) != 6
                                        or not all(isinstance(x, (int, float)) and math.isfinite(x) for x in row)
                                        for row in stress)):
        raise ValueError("Invalid nodal stress result.")
    doc = solver.Document
    analysis = analysis_for(solver)
    mesh = ObjectsFem.makeMeshResult(doc, "MFEMResultMesh")
    mesh.FemMesh = solver.Mesh.FemMesh
    res = ObjectsFem.makeResultMechanical(doc, "MFEMDisplacement")
    res.Mesh = mesh
    res.NodeNumbers = node_ids
    res.DisplacementVectors = [App.Vector(*v) for v in displacement]
    res.DisplacementLengths = [math.sqrt(sum(x * x for x in v)) for v in displacement]
    res.addProperty("App::PropertyString", "SolverDiagnostics", "MFEM")
    res.SolverDiagnostics = json.dumps(
        {
            k: v
            for k, v in result.items()
            if k
            not in (
                "displacement",
                "history",
                "accepted_subincrements",
                "reactions",
                "element_cauchy_stress_MPa",
                "nodal_cauchy_stress_MPa",
                "node_ids",
                "element_connectivity",
            )
        }
    )
    res.addProperty("App::PropertyString", "SolverHistory", "MFEM")
    res.SolverHistory = json.dumps({
        "history": result.get("history", []),
        "accepted_subincrements": [
            {key: value for key, value in row.items()
             if key not in ("displacement_mm", "reactions_N")}
            for row in result.get("accepted_subincrements", [])
        ],
    })
    if stress:
        for i, name in enumerate(("XX", "YY", "ZZ", "XY", "XZ", "YZ")):
            setattr(res, "NodeStress" + name, [v[i] for v in stress])
        from femresult import resulttools

        resulttools.add_von_mises(res)
        resulttools.add_principal_stress_std(res)
    from femresult.resulttools import fill_femresult_stats

    fill_femresult_stats(res)
    res.Label = "MFEM result (averaged Cauchy stress)" if stress else "MFEM result (displacement)"
    # The mechanical result owns its display mesh. Grouping that mesh in the
    # analysis makes it a second input for other FEM tools on the next solve.
    analysis.addObject(res)
    doc.recompute()
    if App.GuiUp:
        # Old contours and undeformed CAD can cover a newly imported result.
        for old in analysis.Group:
            if old != res and old.isDerivedFrom("Fem::FemResultObject") and getattr(old, "Mesh", None):
                old.Mesh.ViewObject.Visibility = False
        geometry = getattr(solver.Mesh, "Shape", None)
        if hasattr(geometry, "ViewObject"):
            geometry.ViewObject.Visibility = False
            for parent in geometry.InListRecursive:
                if hasattr(parent, "Shape"):
                    parent.ViewObject.Visibility = False
        for boundary in analysis.Group:
            if getattr(boundary, "Kind", "") == "Contact":
                for body, _ in boundary.References:
                    body.ViewObject.Visibility = False
                master = getattr(boundary, "MasterFace", None)
                if master and master[0]:
                    master[0].ViewObject.Visibility = getattr(boundary, "ContactType", "Rigid support") == "Rigid support"
        solver.Mesh.ViewObject.Visibility = False
        mesh.ViewObject.setNodeColorByScalars(node_ids, res.DisplacementLengths)
        mesh.ViewObject.setNodeDisplacementByVectors(node_ids, res.DisplacementVectors)
        mesh.ViewObject.applyDisplacement(1.0)
        mesh.ViewObject.Visibility = True
    return res
