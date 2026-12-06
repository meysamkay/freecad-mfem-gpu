"""Verify two native Hex8 bricks against a hand-checked v2 job."""

import json
import math
from pathlib import Path
import sys

import FreeCAD as App
import Fem
import ObjectsFem

FIXTURE = Path(__file__).with_name("fixtures") / "two_region_hex8_freecad_v2.json"
LOAD_TOL_N = 1e-12


def brick_mesh():
    fm = Fem.FemMesh()
    layers = ((101, 12, 82, 181), (23, 64, 104, 103), (70, 91, 93, 92))
    side = ((0, 0), (1, 0), (1, 1), (0, 1))
    for x, layer in enumerate(layers):
        for node, (y, z) in zip(layer, side, strict=True):
            fm.addNode(x, y, z, node)
    # FreeCAD/SMESH order runs clockwise on the bottom face when seen from above.
    fm.addVolume([101, 12, 64, 23, 181, 82, 104, 103], 301)
    fm.addVolume([23, 64, 91, 70, 103, 104, 93, 92], 302)
    return fm


def make_model(doc):
    from mfem_freecad.model import make_solver

    analysis = ObjectsFem.makeAnalysis(doc)
    root = doc.addObject("Part::Box", "Root")
    tip = doc.addObject("Part::Box", "Tip")
    for box in (root, tip):
        box.Length = box.Width = box.Height = 1
    tip.Placement.Base = App.Vector(1, 0, 0)
    doc.recompute()

    mesh = doc.addObject("Fem::FemMeshObject", "Hex8Mesh")
    mesh.Label = "Two-region brick mesh"
    mesh.FemMesh = brick_mesh()
    analysis.addObject(mesh)

    # Insert materials in the opposite order to their mesh elements.
    for box, modulus in ((tip, 2000), (root, 1000)):
        material = ObjectsFem.makeMaterialSolid(doc)
        material.Material = {"YoungsModulus": f"{modulus} MPa", "PoissonRatio": "0"}
        material.References = [(box, ("Solid1",))]
        analysis.addObject(material)

    def end_face(box, x):
        return next(f"Face{i}" for i, face in enumerate(box.Shape.Faces, 1)
                    if math.isclose(face.CenterOfMass.x, x, abs_tol=1e-9))

    fixed = ObjectsFem.makeConstraintFixed(doc, "FixedRoot")
    fixed.References = [(root, (end_face(root, 0),))]
    guide = ObjectsFem.makeConstraintDisplacement(doc, "TipGuide")
    guide.References = [(tip, (end_face(tip, 2),))]
    guide.xFree, guide.yFree, guide.zFree = True, False, True
    guide.yDisplacement = "0 mm"
    load = ObjectsFem.makeConstraintForce(doc, "TipLoad")
    load.References = guide.References
    load.Force = "10 N"
    edge = next(i for i, e in enumerate(root.Shape.Edges, 1)
                if abs(e.Vertexes[0].Point.x - e.Vertexes[1].Point.x) == 1)
    load.Direction = (root, (f"Edge{edge}",))
    for constraint in (fixed, guide, load):
        analysis.addObject(constraint)
    doc.recompute()
    if load.DirectionVector.x < 0:
        load.Reversed = True
        doc.recompute()
    assert load.DirectionVector == App.Vector(1, 0, 0)
    return make_solver(doc, analysis, mesh)


def check(output):
    from mfem_freecad.bridge import export_job

    reference = json.loads(FIXTURE.read_text())
    doc = App.newDocument("Hex8Export")
    try:
        solver = make_model(doc)
        job, ids = export_job(solver)
        assert ids == reference["node_ids"]
        assert job.keys() == reference.keys()
        for key, expected in reference.items():
            if key != "loads":
                assert job[key] == expected, (key, job[key], expected)
        loads = sorted(job["loads"], key=lambda row: row["node"])
        load_error = 0.0
        for actual, expected in zip(loads, reference["loads"], strict=True):
            assert (actual["node"], actual["component"]) == (expected["node"], expected["component"])
            assert math.isfinite(actual["value"])
            load_error = max(load_error, abs(actual["value"] - expected["value"]))
        assert load_error <= LOAD_TOL_N
        assert abs(sum(row["value"] for row in loads) - 10) <= LOAD_TOL_N
        output.mkdir(parents=True, exist_ok=True)
        (output / "job.json").write_text(json.dumps(job, indent=2) + "\n")

        mesh = solver.Mesh
        corners = ((3, 0, 0), (4, 0, 0), (3, 1, 0), (3, 0, 1))
        midsides = ((3.5, 0, 0), (3.5, .5, 0), (3, .5, 0),
                    (3, 0, .5), (3.5, 0, .5), (3, .5, .5))
        for points in (corners, corners + midsides):
            mixed = brick_mesh()
            for node, point in enumerate(points, 401):
                mixed.addNode(*point, node)
            mixed.addVolume(list(range(401, 401 + len(points))), 900)
            assert len(mixed.getElementNodes(900)) == len(points)
            mesh.FemMesh = mixed
            try:
                export_job(solver)
            except ValueError as error:
                diagnostic = str(error)
                assert mesh.Label in diagnostic and mesh.Name in diagnostic, diagnostic
                assert "must contain only Hex8, Wedge6 and Pyramid5" in diagnostic, diagnostic
                print(f"Hex8/Tet{len(points)}: {diagnostic}", flush=True)
            else:
                raise AssertionError(f"Hex8/Tet{len(points)} was exported")
        mesh.FemMesh = brick_mesh()
        assert export_job(solver) == (job, ids)
        print(f"PASS FreeCAD {'.'.join(App.Version()[:3])} Hex8 export, "
              f"maximum nodal load error {load_error:.3g} N (tolerance {LOAD_TOL_N:g} N)", flush=True)
    finally:
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
    check(Path(sys.argv[1]).resolve())
