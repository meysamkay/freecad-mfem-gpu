"""Run native mixed solids through the headless bridge and live FreeCAD solver panel."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

import FreeCAD as App
import Fem
import ObjectsFem
import Part

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))

FIXTURES = Path(__file__).with_name("fixtures")
OTHER_FACES = {
    "wedge6": ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
    "pyramid5": ((0, 1, 2, 3), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
}
SMESH = {"hex8": (0, 3, 2, 1, 4, 7, 6, 5), "wedge6": (0, 2, 1, 3, 5, 4),
         "pyramid5": (0, 3, 2, 1, 4)}


def face_references(obj, condition):
    return [(obj, tuple(f"Face{i}" for i, face in enumerate(obj.Shape.Faces, 1) if condition(face)))]


def build_model(kind, executable, output, fixture):
    from mfem_freecad.model import make_solver

    doc = App.newDocument(f"Hybrid{kind}")
    analysis = ObjectsFem.makeAnalysis(doc)
    mixed = len(fixture["elements"]) > 1
    if mixed:
        box = doc.addObject("Part::Feature", "HexSolid")
        box.Shape = Part.makeBox(1, 1, 1)
    transition = doc.addObject("Part::Feature", "TransitionSolid")
    nodes = fixture["nodes"]
    ids = fixture["node_ids"]
    local = [App.Vector(*nodes[row]) for row in fixture["elements"][-1]["nodes"]]
    center = sum(local, App.Vector()) / len(local)
    faces = []
    for slots in OTHER_FACES[kind]:
        points = [local[i] for i in slots]
        a, b, c = points[:3]
        if (b - a).cross(c - a).dot(a - center) < 0:
            points.reverse()
        faces.append(Part.Face(Part.makePolygon(points + points[:1])))
    transition.Shape = Part.makeSolid(Part.makeShell(faces))
    assert transition.Shape.isValid() and transition.Shape.Volume > 0
    fm = Fem.FemMesh()
    for node, xyz in zip(ids, nodes, strict=True):
        fm.addNode(*xyz, node)
    for i, el in enumerate(fixture["elements"], 300):
        fm.addVolume([ids[el["nodes"][slot]] for slot in SMESH[el["type"]]], i)
    mesh = doc.addObject("Fem::FemMeshObject", "HybridVolumeMesh")
    mesh.FemMesh = fm
    analysis.addObject(mesh)

    solids = (box, transition) if mixed else (transition,)
    for obj, fields in zip(solids, fixture["region_materials"], strict=True):
        material = ObjectsFem.makeMaterialSolid(doc)
        material.Material = {"YoungsModulus": f'{fields["young_modulus"]} MPa', "PoissonRatio": "0"}
        material.References = [(obj, ("Solid1",))]
        analysis.addObject(material)
    fixed = ObjectsFem.makeConstraintFixed(doc)
    root, root_x = (box, 0) if mixed else (transition, 1)
    fixed.References = face_references(root, lambda face: abs(face.CenterOfMass.x - root_x) < 1e-8)
    analysis.addObject(fixed)
    force = ObjectsFem.makeConstraintForce(doc)
    # The pyramid triangles are congruent. The wedge load acts on its inclined Quad4.
    force.References = face_references(transition, lambda face: face.normalAt(0, 0).x > 1e-8)
    force.Force = "10 N"
    if mixed:
        edge = next(i for i, edge in enumerate(box.Shape.Edges, 1)
                    if abs(edge.Vertexes[0].Point.x - edge.Vertexes[1].Point.x) > 0.5)
        force.Direction = (box, (f"Edge{edge}",))
    else:
        axis = doc.addObject("Part::Feature", "LoadDirection")
        axis.Shape = Part.makeLine(App.Vector(0, 0, 0), App.Vector(1, 0, 0))
        force.Direction = (axis, ("Edge1",))
    analysis.addObject(force)
    solver = make_solver(doc, analysis, mesh)
    solver.Device, solver.Executable, solver.OutputDirectory = "cpu", str(executable or ""), str(output)
    doc.recompute()
    if force.DirectionVector.x < 0:
        force.Reversed = True
        doc.recompute()
    assert force.DirectionVector == App.Vector(1, 0, 0)
    return doc, solver


def verify_job(job, fixture):
    assert job["schema_version"] == 2 and job["device"] == "cpu"
    for key in ("nodes", "node_ids", "dirichlet"):
        assert job[key] == fixture[key], key
    for a, b in zip(job["elements"], fixture["elements"], strict=True):
        assert (a["type"], a["nodes"]) == (b["type"], b["nodes"])
    assert [e["region"] for e in job["elements"]] == [m["region"] for m in job["region_materials"]]
    for actual, expected in zip(job["region_materials"], fixture["region_materials"], strict=True):
        assert actual == dict(expected, region=actual["region"])
    actual = {(e["node"], e["component"]): e["value"] for e in job["loads"]}
    reference = {(e["node"], e["component"]): e["value"] for e in fixture["loads"]}
    assert actual.keys() == reference.keys(), (actual, reference)
    assert max(abs(actual[k] - reference[k]) for k in actual) <= 1e-12


def verify_result(job, raw, imported, solver):
    assert imported.NodeNumbers == job["node_ids"] and not imported.vonMises
    fm = imported.Mesh.FemMesh
    source = solver.Mesh.FemMesh
    assert fm.Volumes == source.Volumes and fm.Nodes == source.Nodes
    assert all(fm.getElementNodes(i) == source.getElementNodes(i) for i in fm.Volumes)
    hex_strain = 0.01 if len(job["elements"]) > 1 else 0
    error = max(math.dist(tuple(value), (hex_strain * min(x, 1) + 0.005 * max(x - 1, 0), 0, 0))
                for value, (x, _, _) in zip(imported.DisplacementVectors, job["nodes"], strict=True))
    reaction = math.dist(raw["support_reaction_N"], (-10, 0, 0))
    assert raw["operator_backend"] == "cpu_assembled"
    assert error <= 1e-11 and reaction <= 1e-9, (error, reaction)
    return dict(displacement_max_l2_mm=error, reaction_l2_error_N=reaction)


def headless(executable, output):
    from mfem_freecad.bridge import export_job, import_result

    for kind in OTHER_FACES:
        folder = output / kind
        folder.mkdir(parents=True, exist_ok=True)
        fixture = json.loads((FIXTURES / f"mixed_hex8_{kind}_v2.json").read_text())
        doc, solver = build_model(kind, executable, folder, fixture)
        try:
            job, ids = export_job(solver)
            verify_job(job, fixture)
            solver.Device = "cuda"
            try:
                export_job(solver)
            except ValueError as error:
                assert "require the assembled CPU backend" in str(error)
            else:
                raise AssertionError("Mixed model accepted CUDA.")
            solver.Device = "cpu"
            if kind == "wedge6":
                model = folder / "Mixed.FCStd"
                doc.saveAs(str(model))
                App.closeDocument(doc.Name)
                doc = App.openDocument(str(model))
                solver = doc.SolverMFEM
                # Native FCStd persistence can renumber a mesh with sparse IDs.
                current, current_ids = export_job(solver)
                assert current == dict(job, node_ids=current_ids)
                job, ids = current, current_ids
            source, target = folder / "job.json", folder / "result.json"
            source.write_text(json.dumps(job, indent=2) + "\n")
            process = subprocess.run([executable, source, target], capture_output=True, text=True, timeout=60)
            assert process.returncode == 0, process.stdout + process.stderr
            result = json.loads(target.read_text())
            imported = import_result(solver, result, ids)
            report = verify_result(job, result, imported, solver)
            (folder / "report.json").write_text(json.dumps(report, indent=2) + "\n")
            print(f"PASS headless Hex8/{kind} {report}", flush=True)
        finally:
            App.closeDocument(doc.Name)


def gui(kind, executable, reference, output):
    import FreeCADGui as Gui
    from PySide import QtCore
    from mfem_freecad.gui import SolverPanel

    output.mkdir(parents=True, exist_ok=True)
    if kind == "wedge6":
        doc = App.openDocument(str(reference / "Mixed.FCStd"))
        solver = doc.SolverMFEM
    else:
        # FreeCAD's current FCStd mesh serializer drops pyramid volumes.
        fixture = json.loads((FIXTURES / f"mixed_hex8_{kind}_v2.json").read_text())
        doc, solver = build_model(kind, executable, output, fixture)
    try:
        solver.OutputDirectory = str(output)
        panel = SolverPanel(solver)
        panel.auto_results.setChecked(False)
        Gui.Control.showDialog(panel)
        try:
            panel.run.click()
            assert panel.process is not None, panel.log.toPlainText()
            loop = QtCore.QEventLoop()
            timer = QtCore.QTimer()
            timer.setSingleShot(True)
            timer.timeout.connect(loop.quit)
            panel.process.finished.connect(loop.quit)
            if panel.process.state() != panel.process.ProcessState.NotRunning:
                timer.start(60000)
                loop.exec()
            timer.stop()
            (output / "panel.log").write_text(panel.log.toPlainText())
            assert getattr(panel, "result_object", None) is not None, panel.log.toPlainText()
            headless_job = json.loads((reference / "job.json").read_text())
            gui_job = json.loads((panel.directory / "job.json").read_text())
            assert gui_job == headless_job
            result = json.loads(panel.output.read_text())
            imported = panel.result_object
            assert imported.Mesh.ViewObject.Visibility
            report = verify_result(gui_job, result, imported, solver)
            previous = json.loads((reference / "result.json").read_text())
            for key in ("displacement", "reactions", "element_connectivity", "element_types", "node_ids"):
                assert previous[key] == result[key], key
            (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
            print(f"PASS GUI and headless use identical jobs and results {report}", flush=True)
        finally:
            Gui.Control.closeDialog()
    finally:
        App.closeDocument(doc.Name)


def transition_only(fixture):
    """Cut the Hex8 from the affine reference and fix the former interface."""
    element = fixture["elements"][-1]
    rows = sorted(element["nodes"])
    index = {row: i for i, row in enumerate(rows)}
    nodes = [fixture["nodes"][row] for row in rows]
    return dict(
        fixture,
        nodes=nodes,
        node_ids=[fixture["node_ids"][row] for row in rows],
        elements=[dict(element, nodes=[index[row] for row in element["nodes"]])],
        region_materials=fixture["region_materials"][-1:],
        dirichlet=[dict(node=i, component=component, value=0)
                   for i, (x, _, _) in enumerate(nodes) if x == 1 for component in range(3)],
        loads=[dict(row, node=index[row["node"]]) for row in fixture["loads"]],
    )


def packaged(package, output):
    sys.path.insert(0, str(package))
    from PySide import QtWidgets
    from mfem_freecad.gui import SolverPanel
    from mfem_freecad.package_runtime import MANIFEST, PROJECT

    assert PROJECT == package
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["backends"] == ["cpu", "cuda"]
    assert (package / "runtime/cuda/bin/mfem-solid").is_file()
    executable = package / "runtime/cpu/bin/mfem-solid"
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    for kind in OTHER_FACES:
        mixed = json.loads((FIXTURES / f"mixed_hex8_{kind}_v2.json").read_text())
        for case, fixture in ((kind, transition_only(mixed)), (f"hex8-{kind}", mixed)):
            folder = output / case
            folder.mkdir(parents=True)
            doc, solver = build_model(kind, None, folder / "runs", fixture)
            panel = None
            try:
                panel = SolverPanel(solver)
                panel.auto_results.setChecked(False)
                panel.device.setCurrentText("cuda")
                for button in (panel.check, panel.run):
                    panel.log.clear()
                    button.click()
                    diagnostic = panel.log.toPlainText()
                    assert solver.Mesh.Label in diagnostic, diagnostic
                    assert "require the assembled CPU backend. Select CPU in Compute device." in diagnostic, diagnostic
                    assert panel.process is None and not (folder / "runs").exists()
                (folder / "cuda-rejection.log").write_text(diagnostic + "\n")

                panel.device.setCurrentText("cpu")
                panel.run.click()
                assert panel.process is not None, panel.log.toPlainText()
                assert Path(panel.process.program()).samefile(executable)
                if panel.running:
                    assert panel.process.waitForFinished(30000)
                (folder / "panel.log").write_text(panel.log.toPlainText())
                imported = getattr(panel, "result_object", None)
                assert not panel.running and imported is not None, panel.log.toPlainText()
                assert imported is solver.LastResultObject and not solver.Executable
                job = json.loads((panel.directory / "job.json").read_text())
                verify_job(job, fixture)
                result = json.loads(panel.output.read_text())
                assert result["status"] == "converged" and result["device"] == "cpu"
                report = verify_result(job, result, imported, solver)
                (folder / "report.json").write_text(json.dumps(report, indent=2) + "\n")
                print(f"PASS packaged {case}: CPU solve and native import, CUDA rejected before launch {report}",
                      flush=True)
            finally:
                if panel is not None:
                    panel.form.close()
                App.closeDocument(doc.Name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", action="store_true", help="exercise an installed CPU/CUDA package")
    parser.add_argument("runtime", type=Path, help="headless executable or installed package directory")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    check = packaged if args.package else headless
    check(args.runtime.resolve(), args.output.resolve())
