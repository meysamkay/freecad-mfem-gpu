# SPDX-License-Identifier: MIT
"""Run native FEM loads on first- and second-order Gmsh meshes and check reactions."""
import json
import math
from pathlib import Path
import sys
import tempfile

import FreeCAD as App
import ObjectsFem
from femsolver import run
from femtools.membertools import get_mesh_to_solve

from check_gmsh_tet10_export import mesh_cylinder
from check_freecad_general_contact import fixture, x_face
from check_hybrid_freecad import build_model
from check_hex8_freecad_export import make_model
from mfem_freecad.bridge import export_job
from mfem_freecad.model import make_boundary, make_solver
from mfem_freecad.native_loads import check_restraints


def expect_error(action, phrase):
    try:
        action()
    except ValueError as error:
        assert phrase in str(error), str(error)
    else:
        raise AssertionError(f"Expected error containing {phrase}")


def reaction(solver, directory, expected):
    directory.mkdir(parents=True, exist_ok=True)
    previous = solver.LastResult
    run.run_fem_solver(solver, str(directory))
    assert solver.LastResult and previous != solver.LastResult
    path = Path(solver.LastResult)
    assert path.parent.parent == directory
    result = json.loads(path.read_text())
    assert result["device"] == solver.Device and result["status"] == "converged"
    measured = result["support_reaction_N"]
    assert math.dist(measured, expected) < 1e-5, (measured, expected)
    assert solver.LastResultObject.Mesh.FemMesh.NodeCount == solver.Mesh.FemMesh.NodeCount
    assert get_mesh_to_solve(solver.Document.Analysis) == (solver.Mesh, "")
    return result


def check_box(output, order, device):
    doc = App.newDocument("NativeBeam")
    output.mkdir(parents=True, exist_ok=True)
    try:
        analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
        solver = make_solver(doc, analysis, require_material=True)
        solver.Device = device
        expect_error(lambda: export_job(solver), "volume mesh")
        beam = doc.addObject("Part::Box", "Beam")
        beam.Length, beam.Width, beam.Height = 4, 2, 2
        mesh = mesh_cylinder(doc, analysis, beam, output, "gmsh", order=order)
        expect_error(lambda: export_job(solver), "Solid Material")
        steel = ObjectsFem.makeMaterialSolid(doc)
        analysis.addObject(steel)
        expect_error(lambda: export_job(solver), "Young's modulus")
        steel.Material = {"Name": "Steel", "YoungsModulus": "210 GPa",
                          "PoissonRatio": "0.30", "Density": "7850 kg/m^3"}
        steel.References = [(beam, ["Solid1"])]
        doc.recompute()
        job, ids = export_job(solver)
        assert solver.Mesh == mesh
        expect_error(lambda: check_restraints(job, ids), "fixed support")
        fixed = ObjectsFem.makeConstraintFixed(doc)
        analysis.addObject(fixed)
        fixed.References = [(beam, ["Vertex1"])]
        expect_error(lambda: check_restraints(*export_job(solver)), "move or rotate")
        # x=0 is the clamped end. Force, pressure and gravity act together.
        fixed.References = [(beam, ["Face1"])]
        force = ObjectsFem.makeConstraintForce(doc)
        force.References = [(beam, ["Face2"])]
        force.Direction = (beam, ["Face2"])
        force.Force = "10 N"
        pressure = ObjectsFem.makeConstraintPressure(doc)
        pressure.References, pressure.Pressure = force.References, "500 kPa"
        gravity = ObjectsFem.makeConstraintSelfWeight(doc)
        gravity.GravityDirection = App.Vector(0, 0, -3)
        gravity.GravityAcceleration = "10 m/s^2"
        for obj in (force, pressure, gravity):
            analysis.addObject(obj)
        doc.recompute()
        assert force.DirectionVector.x == 1
        runs = output / "runs"
        weight = 16 * 7850 * 1e-12 * 10000
        reaction(solver, runs, (-8, 0, weight))
        pressure.Reversed = force.Reversed = True
        doc.recompute()
        reaction(solver, runs, (8, 0, weight))
        if order == "2nd" and device == "cpu":
            solver.AnalysisMode = "Nonlinear Tet10"
            solver.LoadSteps = 2
            reaction(solver, runs, (8, 0, weight))
            solver.AnalysisMode = "Default"
            imported = doc.addObject("Fem::FemMeshObject", "ImportedMesh")
            imported.FemMesh = mesh.FemMesh
            analysis.addObject(imported)
            mesh.Suppressed = True
            solver.Mesh = imported
            reaction(solver, runs, (8, 0, weight))
            solver.Mesh = mesh
            mesh.Suppressed = False
            doc.removeObject(imported.Name)
        gravity.Suppressed = pressure.Suppressed = True
        force.Reversed = False
        # Verify total force and its first moment about the origin on a
        # selected edge, two vertices and two adjacent faces.
        tip = beam.Shape.Faces[1]
        vertex_ids = [i for i, v in enumerate(beam.Shape.Vertexes, 1) if v.Point.x == 4]
        edge_id, edge = next((i, edge) for i, edge in enumerate(beam.Shape.Edges, 1)
                             if edge.CenterOfMass.x == 4)
        for refs, center in [
            ([f"Edge{edge_id}"], edge.CenterOfMass),
            ([f"Vertex{i}" for i in vertex_ids], tip.CenterOfMass),
            (["Face2", "Face6"], (tip.CenterOfMass + 2 * beam.Shape.Faces[5].CenterOfMass) / 3),
        ]:
            force.References = [(beam, refs)]
            doc.recompute()
            job, ids = export_job(solver)
            assert all(r["component"] == 0 for r in job["loads"])
            assert math.isclose(sum(r["value"] for r in job["loads"]), 10, abs_tol=1e-10)
            centroid = sum((App.Vector(*job["nodes"][r["node"]]) * r["value"]
                            for r in job["loads"]), App.Vector()) / 10
            assert (centroid - center).Length < 1e-8, (refs, centroid, center)
        # An assigned mesh which has been suppressed is never silently used.
        mesh.Suppressed = True
        expect_error(lambda: export_job(solver), "mesh")
        mesh.Suppressed = False
        print(f"PASS {order} {device}: native FEM selections, checks, reactions and repeated solves")
    finally:
        App.closeDocument(doc.Name)


def check_contact(output):
    solver, bodies, specs = fixture()
    doc = solver.Document
    try:
        contact = ObjectsFem.makeConstraintContact(doc)
        contact.References = [(obj, [x_face(obj, spec[2])])
                              for obj, spec in zip(bodies[:2], specs[:2])]
        contact.Slope = "2300 MPa/mm"
        doc.Analysis.addObject(contact)
        doc.recompute()
        exported = export_job(solver)[0]["contact"]
        assert [row["faces"] for row in exported["surfaces"]] == [
            [{"element": 0, "face": 3}], [{"element": 1, "face": 3}]]
        assert exported["pairs"][0]["penalty_N_per_mm3"] == 2300
        contact.Friction = True
        contact.FrictionCoefficient = .3
        contact.StickSlope = "120 MPa/mm"
        friction = export_job(solver)[0]["contact"]["pairs"][0]["friction"]
        assert friction == dict(coefficient=.3, tangential_stiffness_MPa_per_mm=120)
        moving = make_boundary(doc, doc.Analysis, "Displacement", node_ids=[1, 2, 3, 4])
        moving.Displacement = App.Vector(.06, 0, 0)
        make_boundary(doc, doc.Analysis, "Displacement", node_ids=list(range(5, 13)))
        solver.OutputDirectory = ""
        doc.recompute()
        result = reaction(solver, output / "contact", (0, 0, 0))
        interface = result["contact_interfaces"][0]
        assert interface["active_points"] > 0
        assert math.isclose(interface["max_penetration_mm"], .01, abs_tol=1e-10)
        # 0.125 mm², 0.01 mm overlap and 2300 MPa/mm normal penalty.
        assert math.isclose(abs(interface["slave_force_N"][0]), 2.875, abs_tol=1e-8), interface
        contact.SurfaceBehavior = "Hard"
        expect_error(lambda: export_job(solver), "Linear contact")
        contact.Suppressed = True
        assert "contact" not in export_job(solver)[0]
        print("PASS native contact surfaces, contact law, friction and suppression")
    finally:
        App.closeDocument(doc.Name)


def check_linear_solids(output):
    for kind in ("hex8", "wedge6", "pyramid5"):
        if kind == "hex8":
            doc = App.newDocument("Hex8")
            solver = make_model(doc)
        else:
            fixture = Path(__file__).with_name("fixtures") / f"mixed_hex8_{kind}_v2.json"
            doc, solver = build_model(kind, None, output, json.loads(fixture.read_text()))
        try:
            analysis = doc.Analysis
            solver.OutputDirectory = ""
            force = next(o for o in analysis.Group if o.isDerivedFrom("Fem::ConstraintForce"))
            force.Suppressed = True
            pressure = ObjectsFem.makeConstraintPressure(doc)
            pressure.References = force.References
            pressure.Pressure = "1 MPa"
            analysis.addObject(pressure)
            weight = ObjectsFem.makeConstraintSelfWeight(doc)
            weight.GravityAcceleration = "10 m/s^2"
            analysis.addObject(weight)
            volume = 0.0
            for material in analysis.Group:
                if getattr(getattr(material, "Proxy", None), "Type", None) == "Fem::MaterialCommon":
                    material.Material = dict(material.Material, Density="1000 kg/m^3")
                    volume += material.References[0][0].Shape.Volume
            doc.recompute()
            expected = App.Vector(0, 0, volume * 1e-5)
            for obj, faces in pressure.References:
                for name in faces:
                    face = obj.getSubObject(name)
                    expected += face.normalAt(0, 0) * face.Area
            reaction(solver, output / kind, list(expected))
            print(f"PASS {kind} with native pressure and gravity")
        finally:
            App.closeDocument(doc.Name)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    base = root / "results"
    base.mkdir(exist_ok=True)
    out = Path(tempfile.mkdtemp(prefix="native-headless-", dir=base))
    print(out, flush=True)
    check_contact(out)
    check_linear_solids(out)
    for backend in sys.argv[1:] or ["cpu"]:
        for order in ("1st", "2nd"):
            check_box(out / (backend + order), order, backend)
