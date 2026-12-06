"""Check native FreeCAD pressure, self-weight and solid materials through the Tet10 CLI."""

import json
import math
from pathlib import Path
import sys

import FreeCAD as App
import ObjectsFem

from check_gmsh_tet10_export import mesh_cylinder
from check_tet10_cli import run
from mfem_freecad.bridge import export_job
from mfem_freecad.model import make_solver


def x_face(box, xmax):
    x = box.Shape.BoundBox.XMax if xmax else box.Shape.BoundBox.XMin
    index = next(i for i, face in enumerate(box.Shape.Faces, 1) if abs(face.CenterOfMass.x - x) < 1e-8)
    return box, (f"Face{index}",)


def rejected(solver, message):
    try:
        export_job(solver)
    except ValueError as exc:
        assert message in str(exc), str(exc)
    else:
        raise AssertionError(f"Expected rejection containing {message}")


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    doc = App.newDocument("Tet10NativeControls")
    try:
        analysis = ObjectsFem.makeAnalysis(doc)
        left = doc.addObject("Part::Box", "LightBox")
        left.Length, left.Width, left.Height = 2, 1, 1
        right = doc.addObject("Part::Box", "HeavyBox")
        right.Length, right.Width, right.Height = 3, 2, 1
        right.Placement.Base = App.Vector(0, 3, 0)
        part = doc.addObject("Part::Compound", "MeshGeometry")
        part.Links = [left, right]
        mesh = mesh_cylinder(doc, analysis, part, output, "gmsh")
        solver = make_solver(doc, analysis, mesh)

        light = ObjectsFem.makeMaterialSolid(doc, "LightMaterial")
        light.Material = {"YoungsModulus": "1 GPa", "PoissonRatio": "0.25", "Density": "1 g/cm^3"}
        light.References = [(part, ("Solid1",))]
        heavy = ObjectsFem.makeMaterialSolid(doc, "HeavyMaterial")
        heavy.Material = {"YoungsModulus": "2 GPa", "PoissonRatio": "0.3", "Density": "2500 kg/m^3"}
        heavy.References = [(part, ("Solid2",))]
        fixed = ObjectsFem.makeConstraintFixed(doc)
        fixed.References = [x_face(left, xmax=False), x_face(right, xmax=False)]
        pressure = ObjectsFem.makeConstraintPressure(doc, "InwardPressure")
        pressure.References, pressure.Pressure = [x_face(left, xmax=True)], "2 kPa"
        suction = ObjectsFem.makeConstraintPressure(doc, "OutwardPressure")
        suction.References, suction.Pressure = [x_face(right, xmax=True)], "3 kPa"
        suction.Reversed = True
        gravity = ObjectsFem.makeConstraintSelfWeight(doc)
        gravity.GravityDirection, gravity.GravityAcceleration = App.Vector(0, 3, -4), "10 m/s^2"
        for obj in (light, heavy, fixed, pressure, suction, gravity):
            analysis.addObject(obj)
        doc.recompute()

        job, ids = export_job(solver)
        assert job["schema_version"] == 2
        assert [(m["region"], m["young_modulus"], m["poisson_ratio"]) for m in job["region_materials"]] == [
            (1, 1000, 0.25), (2, 2000, 0.3)]
        for m, density in zip(job["region_materials"], (1000, 2500), strict=True):
            assert math.isclose(m["density_kg_per_m3"], density, rel_tol=1e-12)
        regions = set()
        for element in job["elements"]:
            sides = {1 if job["nodes"][row][1] < 2 else 2 for row in element["nodes"]}
            assert sides == {element["region"]}
            regions.update(sides)
        assert regions == {1, 2}
        assert job["body_acceleration_mm_per_s2"] == [0, 6000, -8000]
        assert {load["pressure_MPa"] for load in job["surface_loads"]} == {0.002, -0.003}
        assert len(job["surface_loads"]) == 2
        for load, box in zip(job["surface_loads"], (left, right), strict=True):
            triangles = [face for face in job["boundary_faces"] if face["tag"] == load["tag"]]
            covered = {ids[row] for face in triangles for row in face["nodes"]}
            obj, (name,) = x_face(box, xmax=True)
            assert covered == set(mesh.FemMesh.getNodesByFace(obj.Shape.getElement(name)))

        heavy.References = []
        assert export_job(solver) == (job, ids)
        heavy.References = light.References
        rejected(solver, "overlapping Tet10 material assignments")
        heavy.Suppressed = True
        rejected(solver, "volumes have no assigned solid material")
        heavy.Suppressed = False
        heavy.References = [(part, ("Solid2",))]
        material = heavy.Material
        heavy.Material = {key: value for key, value in material.items() if key != "Density"}
        rejected(solver, "requires a native material density")
        heavy.Material = material
        pressure.EnableAmplitude = True
        rejected(solver, "load amplitudes are not supported")
        pressure.EnableAmplitude = False
        pressure.References = []
        rejected(solver, "requires complete exterior CAD face tags")
        pressure.References = [x_face(left, xmax=True)]
        suction.Suppressed = True
        assert export_job(solver)[0]["surface_loads"] == job["surface_loads"][:1]
        suction.Suppressed = False
        doc.recompute()

        document = output / "NativeTet10Controls.FCStd"
        solver_name = solver.Name
        doc.saveAs(str(document))
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(document))
        assert export_job(doc.getObject(solver_name)) == (job, ids)
        result = run(executable, output, "native-controls", job)
        # CAD areas are 1 and 2 mm², volumes are 2 and 6 mm³.
        mass_kg = (2 * 1000 + 6 * 2500) * 1e-9
        expected = {
            "surface_force_N": (-0.002 * 1 + 0.003 * 2, 0, 0),
            "body_force_N": (0, mass_kg * 6, -mass_kg * 8),
        }
        force = tuple(a + b for a, b in zip(*expected.values(), strict=True))
        expected.update(applied_force_N=force, support_reaction_N=tuple(-x for x in force))
        errors = {key: math.dist(result[key], target) for key, target in expected.items()}
        tolerance = 1e-9
        assert all(error <= tolerance for error in errors.values()), errors
        report = dict(tet10_count=len(job["elements"]), pressure_tags=job["surface_loads"],
                      expected_N=expected, errors_N=errors, force_tolerance_N=tolerance)
        (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
        print("PASS native Tet10 pressure, self-weight and solid materials", json.dumps(report))
    finally:
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
