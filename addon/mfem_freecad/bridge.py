# SPDX-License-Identifier: MIT
"""Version 1 JSON bridge. All units are mm, N and MPa."""

import itertools
import json
import math
from pathlib import Path


def analysis_for(solver):
    return next((o for o in solver.InList if o.isDerivedFrom("Fem::FemAnalysis")), None)


def mesh_data(mesh):
    fm = mesh.FemMesh
    ids = sorted(fm.Nodes)
    mapping = {n: i for i, n in enumerate(ids)}
    nodes = [[fm.Nodes[n].x, fm.Nodes[n].y, fm.Nodes[n].z] for n in ids]
    elements = []
    for e in fm.Volumes:
        conn = fm.getElementNodes(e)
        if len(conn) != 4:
            raise ValueError(
                "Only linear tetrahedra are supported. Set Gmsh ElementOrder to 1 and remesh."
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


def boundary_nodes(obj, fm, mapping):
    ids = set(getattr(obj, "NodeIDs", []))
    for ref in getattr(obj, "References", []):
        geo, names = ref
        if isinstance(names, str):
            names = [names]
        for name in names:
            if not name.startswith("Face"):
                raise ValueError(
                    "Only face references are supported; select a solid face."
                )
            ids.update(fm.getNodesByFace(geo.Shape.getElement(name)))
    if not ids:
        raise ValueError(f"{obj.Label}: no mesh nodes found on the selected faces.")
    if not ids <= mapping.keys():
        raise ValueError(f"{obj.Label}: node IDs do not belong to this mesh.")
    return {mapping[n] for n in ids}


def export_job(solver):
    mesh = solver.Mesh
    if mesh is None:
        raise ValueError("Choose a FEM mesh in the solver settings.")
    analysis = analysis_for(solver)
    if analysis is None:
        raise ValueError("Solver must belong to a FEM analysis.")
    ids, nodes, elements = mesh_data(mesh)
    mapping = {n: i for i, n in enumerate(ids)}
    job = dict(
        schema_version=1,
        units="mm_N_MPa",
        device=str(solver.Device),
        nodes=nodes,
        elements=elements,
        material=dict(
            young_modulus=solver.YoungModulus.getValueAs("MPa").Value,
            poisson_ratio=solver.PoissonRatio,
        ),
        solver=dict(
            steps=solver.LoadSteps,
            max_newton=solver.MaxNewtonIterations,
            relative_tolerance=solver.RelativeTolerance,
            absolute_tolerance=solver.AbsoluteTolerance,
        ),
        dirichlet=[],
        loads=[],
    )
    constraints = {}
    contact = set()
    # Use an existing single homogeneous FEM material if one is supplied.
    materials = [
        o
        for o in analysis.Group
        if hasattr(o, "Material") and "YoungModulus" in o.Material
    ]
    if len(materials) > 1:
        raise ValueError(
            "Multiple materials are not supported; use one homogeneous material."
        )
    if materials:
        import FreeCAD as App

        m = materials[0].Material
        job["material"] = dict(
            young_modulus=App.Units.Quantity(m["YoungModulus"]).getValueAs("MPa").Value,
            poisson_ratio=float(m["PoissonRatio"]),
        )
    for o in analysis.Group:
        kind = getattr(o, "Kind", None)
        native_fixed = o.isDerivedFrom("Fem::ConstraintFixed")
        if not kind and not native_fixed:
            if o.TypeId.startswith("Fem::Constraint"):
                raise ValueError(
                    f"{o.Label}: unsupported native constraint. Use MFEM Displacement/Load/Contact commands."
                )
            continue
        selected = boundary_nodes(o, mesh.FemMesh, mapping)
        if native_fixed or kind == "Displacement":
            for n in selected:
                for c, axis in enumerate("XYZ"):
                    if native_fixed or getattr(o, "Lock" + axis):
                        value = 0.0 if native_fixed else o.Displacement[c]
                        key = (n, c)
                        if key in constraints and constraints[key] != value:
                            raise ValueError("Conflicting prescribed displacements.")
                        constraints[key] = value
        elif kind == "Load":
            weights = surface_weights(nodes, elements, selected)
            total = sum(weights.values())
            for n, w in weights.items():
                for c in range(3):
                    if o.Force[c]:
                        job["loads"].append(
                            dict(node=n, component=c, value=o.Force[c] * w / total)
                        )
        elif kind == "Contact":
            contact.update(selected)
        else:
            raise ValueError(f"Unsupported boundary type: {kind}")
    job["dirichlet"] = [
        dict(node=n, component=c, value=v) for (n, c), v in sorted(constraints.items())
    ]
    if contact:
        weights = surface_weights(nodes, elements, contact)
        job["contact"] = dict(
            type="rigid_plane",
            normal=list(solver.PlaneNormal),
            offset=solver.PlaneOffset.Value,
            penalty=solver.ContactPenalty,
            nodes=[dict(node=n, area=w) for n, w in weights.items()],
        )
    return job, ids


def import_result(solver, result, node_ids):
    import FreeCAD as App
    import ObjectsFem

    if result.get("schema_version") != 1 or result.get("status") != "converged":
        raise ValueError(result.get("error", "Solver did not converge."))
    displacement = result["displacement"]
    if len(displacement) != len(node_ids) or any(
        len(v) != 3 or not all(math.isfinite(x) for x in v) for v in displacement
    ):
        raise ValueError("Invalid displacement result.")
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
                "reactions",
                "element_cauchy_stress_MPa",
                "nodal_cauchy_stress_MPa",
            )
        }
    )
    stress = result.get("nodal_cauchy_stress_MPa")
    if stress:
        if len(stress) != len(node_ids):
            raise ValueError("Invalid stress result length.")
        for i, name in enumerate(("XX", "YY", "ZZ", "XY", "XZ", "YZ")):
            setattr(res, "NodeStress" + name, [v[i] for v in stress])
        from femresult import resulttools

        resulttools.add_von_mises(res)
        resulttools.add_principal_stress_std(res)
    from femresult.resulttools import fill_femresult_stats

    fill_femresult_stats(res)
    res.Label = "MFEM result (averaged Cauchy stress)"
    analysis.addObject(mesh)
    analysis.addObject(res)
    doc.recompute()
    if App.GuiUp:
        solver.Mesh.ViewObject.Visibility = False
        mesh.ViewObject.setNodeColorByScalars(node_ids, res.DisplacementLengths)
        mesh.ViewObject.setNodeDisplacementByVectors(node_ids, res.DisplacementVectors)
        mesh.ViewObject.applyDisplacement(1.0)
        mesh.ViewObject.Visibility = True
    return res
