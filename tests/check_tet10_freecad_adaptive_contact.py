"""Round-trip the existing curved Tet10 gate through the live FreeCAD Solve panel."""

import argparse
import ast
import json
import math
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import FreeCAD as App
import Fem
import FreeCADGui as Gui
import ObjectsFem
import Part

ROOT = Path(__file__).resolve().parents[1]

def curved_face(points):
    # Compose the quadratic triangle with s=u, t=(1-u)*v. Convert its
    # biquadratic samples at 0, 1/2, 1 to Bernstein poles in each axis.
    def point(u, v):
        s, t = u, (1 - u) * v
        r = 1 - s - t
        weights = (r * (2 * r - 1), s * (2 * s - 1), t * (2 * t - 1),
                   4 * r * s, 4 * s * t, 4 * t * r)
        return sum((p * w for p, w in zip(points, weights, strict=True)), App.Vector())

    poles = [[point(u, v) for v in (0, .5, 1)] for u in (0, .5, 1)]
    for row in poles:
        row[1] = 2 * row[1] - (row[0] + row[2]) * .5
    poles[1] = [2 * b - (a + c) * .5 for a, b, c in zip(*poles, strict=True)]
    surface = Part.BSplineSurface()
    surface.buildFromPolesMultsKnots(poles, [3, 3], [3, 3], [0, 1], [0, 1], False, False, 2, 2)
    return surface.toShape()


def make_gate(doc, fixture):
    from mfem_freecad.bridge import export_job
    from mfem_freecad.general_contact import make_pair, make_surface
    from mfem_freecad.gmsh_tet10 import FREECAD_TO_H1, OUTWARD_FACES
    from mfem_freecad.model import make_boundary, make_solver

    analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
    # This is an exact reconstruction of the archived mesh, with FreeCAD's
    # native mesh and CAD association paths. No Gmsh remeshing is involved.
    fm = Fem.FemMesh()
    points = [App.Vector(*xyz) for xyz in fixture["nodes"]]
    for node, p in enumerate(points, 1):
        fm.addNode(p.x, p.y, p.z, node)
    bodies, sets = [], []
    for index, element in enumerate(fixture["elements"]):
        conn = element["nodes"]
        fm.addVolume([conn[FREECAD_TO_H1.index(i)] + 1 for i in range(10)], index + 1)
        faces = []
        for face, slots in enumerate(OUTWARD_FACES):
            ids = [conn[i] for i in slots]
            fm.addFace([node + 1 for node in ids], 100 + index * 4 + face)
            faces.append(curved_face([points[node] for node in ids]))
        shell = Part.Shell(faces)
        shell.sewShape()
        assert shell.isClosed()
        body = doc.addObject("Part::Feature", f"GateBody{index + 1}")
        body.Shape = Part.makeSolid(shell)
        assert body.Shape.isValid() and body.Shape.Volume > 0
        bodies.append(body)
        surface_nodes = {conn[i] + 1 for i in OUTWARD_FACES[3]}
        face_name, = (f"Face{i}" for i, face in enumerate(body.Shape.Faces, 1)
                      if set(fm.getNodesByFace(face)) == surface_nodes)
        sets.append(make_surface(analysis, ("Master", "Slave")[index], [(body, [face_name])]))
        fields = next(m for m in fixture["region_materials"] if m["region"] == element["region"])
        material = ObjectsFem.makeMaterialSolid(doc, f"GateMaterial{index + 1}")
        material.Material = {"YoungsModulus": f'{fields["young_modulus"]} MPa',
                             "PoissonRatio": str(fields["poisson_ratio"])}
        material.References = [(body, [""])]
        analysis.addObject(material)

    assembly = doc.addObject("Part::Compound", "GateAssembly")
    assembly.Links = bodies
    mesh = ObjectsFem.makeMeshGmsh(doc, "GateMesh")
    mesh.Shape, mesh.ElementOrder, mesh.SecondOrderLinear = assembly, "2nd", False
    mesh.FemMesh = fm
    analysis.addObject(mesh)
    solver = make_solver(doc, analysis, mesh)
    if App.GuiUp:
        for body in bodies:
            body.ViewObject.Visibility = False

    groups = {}
    for row in fixture["dirichlet"]:
        groups.setdefault((row["component"], row["value"]), []).append(row["node"] + 1)
    for (component, value), ids in groups.items():
        bc = make_boundary(doc, analysis, "Displacement", node_ids=ids)
        for c, axis in enumerate("XYZ"):
            setattr(bc, "Lock" + axis, c == component)
        bc.Displacement = App.Vector(*(value if c == component else 0 for c in range(3)))

    # Verify the preexisting linear Tet10 export before opting in.
    linear, _ = export_job(solver)
    assert linear["schema_version"] == 2 and "analysis" not in linear and "load_steps" not in linear
    spec, = fixture["contact"]["pairs"]
    pair = make_pair(analysis, sets[1], sets[0], spec["penalty_N_per_mm3"], spec["search_distance_mm"])
    pair.FrictionLaw = "Coulomb"
    pair.FrictionCoefficient = spec["friction"]["coefficient"]
    pair.TangentialStiffness = spec["friction"]["tangential_stiffness_MPa_per_mm"]
    return solver, pair


def run_cli(executable, job_path, output, name):
    result_path = output / (name + ".result.json")
    with (output / (name + ".log")).open("w") as log:
        subprocess.run([str(executable), str(job_path), str(result_path)],
                       stdout=log, stderr=subprocess.STDOUT, check=True, timeout=30)
    return json.loads(result_path.read_text())


def normalized_history(rows):
    return [{**row, "contact_interfaces": [
        {k: v for k, v in entry.items() if k not in ("id", "master", "slave")}
        for entry in row.get("contact_interfaces", [])
    ]} for row in rows]


def check_packaged_preflight(panel, solver, pair, output):
    from mfem_freecad.model import make_boundary

    def reject(name, message):
        for button in (panel.check, panel.run):
            panel.log.clear()
            button.click()
            diagnostic = panel.log.toPlainText()
            assert name in diagnostic and message in diagnostic, diagnostic
            assert panel.process is None and not Path(solver.OutputDirectory).exists()
        return diagnostic

    panel.device.setCurrentText("cuda")
    device_error = reject(solver.Mesh.Label, "Select CPU and a Tet10 mesh, or use Default analysis.")
    panel.device.setCurrentText("cpu")
    doc = solver.Document
    legacy = make_boundary(doc, doc.Analysis, "Contact", references=pair.Slave.References)
    try:
        legacy_error = reject(legacy.Label, "Nonlinear Tet10 contact requires named surface sets and an explicit pair.")
    finally:
        doc.removeObject(legacy.Name)
    (output / "preflight.log").write_text(device_error + "\n" + legacy_error + "\n")


def check_packaged_history(executable, output, job, result):
    sys.path.insert(0, str(ROOT / "tests"))
    from check_tet10_curved_contact_cli import check_equilibrium, check_rejected_trial, check_restart, contact, interfaces

    balance, residual = check_equilibrium(result)
    rows = [contact(row) for row in interfaces(result)]
    forward, reverse = (rows[i]["tangential_slave_force_N"][0] for i in (4, 7))
    assert forward < -0.1 and reverse > 0.1
    assert rows[7]["max_slip_mm"] > rows[4]["max_slip_mm"] > 0
    opened = rows[8:11]
    assert all(row["active_points"] == 0 and row["max_slip_mm"] == opened[0]["max_slip_mm"]
               for row in opened)
    assert rows[11]["active_points"] > 0 and rows[11]["max_slip_mm"] >= opened[0]["max_slip_mm"]
    cutback, restart = output / "cutback", output / "restart"
    cutback.mkdir()
    restart.mkdir()
    rejected = check_rejected_trial(executable, cutback, job)
    # The existing restart check uses one trace row per accepted increment.
    restart_job = dict(job, solver={key: value for key, value in job["solver"].items() if key != "adaptive"})
    stopped_at = check_restart(executable, restart, restart_job)
    return dict(max_force_balance_error_N=balance, max_free_residual_N=residual,
                forward_shear_N=forward, reverse_shear_N=reverse, final_slip_mm=rows[-1]["max_slip_mm"],
                recovered_rejections=rejected, restarted_from=stopped_at)


def main(executable, output, *, package=None, native=True):
    assert not native or App.GuiUp
    if package:
        if native:
            assert "MFEMWorkbench" in Gui.listWorkbenches()
            Gui.activateWorkbench("MFEMWorkbench")
            assert "MFEM_Run" in Gui.listCommands()
        else:
            sys.path.insert(0, str(package))
        from mfem_freecad.package_runtime import MANIFEST, PROJECT

        assert PROJECT == package and MANIFEST.is_file()
        assert json.loads(MANIFEST.read_text())["backends"] == ["cpu"]
        executable = package / "runtime/cpu/bin/mfem-solid"
    else:
        sys.path.insert(0, str(ROOT / "addon"))

    from mfem_freecad import gui as commands
    from mfem_freecad.bridge import export_job
    from mfem_freecad.contact_results import ContactResultsPanel
    from mfem_freecad.result_data import latest_result, saved_history

    def close_dialog(dialog):
        if native:
            Gui.Control.closeDialog()
        else:
            dialog.form.close()

    output.mkdir(parents=True, exist_ok=True)
    fixture = json.loads((ROOT / "tests/fixtures/curved_tet10_frictional_gate_v2.json").read_text())
    previous = App.ActiveDocument
    doc = App.newDocument("AdaptiveTet10Gate")
    panel = None
    try:
        solver, pair = make_gate(doc, fixture)
        solver.Executable = "" if package else str(executable)
        solver.OutputDirectory = str(output / "runs" if package else output)
        solver.AnalysisMode = "Nonlinear Tet10"
        solver.LoadSchedule = json.dumps(fixture["load_steps"])
        solver.AdaptiveIncrements = solver.RecordAcceptedSubincrements = True
        assert (solver.MinIncrement, solver.MaxIncrement, solver.IncrementGrowth) == (.02, .25, 2)
        doc.recompute()
        job, _ = export_job(solver)
        assert job["nodes"] == fixture["nodes"]
        assert [e["nodes"] for e in job["elements"]] == [e["nodes"] for e in fixture["elements"]]
        assert [e["region"] for e in job["elements"]] == [1, 2]
        assert job["region_materials"] == [
            dict(m, region=i) for i, m in enumerate(fixture["region_materials"], 1)]
        assert job["dirichlet"] == fixture["dirichlet"]
        assert len(job["boundary_faces"]) == 8
        for actual, source in zip(job["contact"]["surfaces"], fixture["contact"]["surfaces"][::-1], strict=True):
            assert actual["faces"] == source["faces"]
        config, = job["contact"]["pairs"]
        assert config["friction"] == fixture["contact"]["pairs"][0]["friction"]
        assert config["master"] == pair.Master.Name and config["slave"] == pair.Slave.Name
        assert job["load_steps"] == fixture["load_steps"]
        assert job["solver"]["adaptive"] == dict(min_increment=.02, max_increment=.25, growth_factor=2)
        assert job["solver"]["record_accepted_subincrements"]
        slave_reference = pair.Slave.References
        pair.Slave.References = pair.Master.References
        try:
            export_job(solver)
        except ValueError as error:
            assert "disjoint master and slave nodes" in str(error), error
        else:
            raise AssertionError("Overlapping contact facets were accepted")
        finally:
            pair.Slave.References = slave_reference

        setup = output / "curved-tet10-adaptive.FCStd"
        doc.recompute()
        doc.saveAs(str(setup))
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(setup))
        solver = doc.SolverMFEM
        assert export_job(solver)[0] == job
        pair = doc.getObject(config["id"])

        if package and native:
            panels = []
            factory = commands.SolverPanel

            def capture(obj):
                panels.append(factory(obj))
                return panels[-1]

            Gui.Selection.clearSelection()
            with patch.object(commands, "SolverPanel", side_effect=capture):
                Gui.runCommand("MFEM_Run")
            panel, = panels
        else:
            panel = commands.SolverPanel(solver)
            if native:
                Gui.Control.showDialog(panel)
        panel.auto_results.setChecked(False)
        if package:
            check_packaged_preflight(panel, solver, pair, output)
        panel.run.click()
        assert panel.process is not None, panel.log.toPlainText()
        assert Path(panel.process.program()).samefile(executable)
        if panel.running:
            assert panel.process.waitForFinished(20_000)
        (output / "freecad-solve.log").write_text(panel.log.toPlainText() + "\n")
        assert panel.result_button.isEnabled(), panel.log.toPlainText()
        assert panel.progress.value() == 100 and panel.accepted_load_label.text() == "Accepted load factor 0.75"
        assert panel.result_object.NodeNumbers == list(range(1, 21))
        result_name = panel.result_object.Name
        panel_output = panel.output
        result = json.loads(panel_output.read_text())
        assert result["device"] == "cpu" and result["analysis"] == "nonlinear_neo_hookean"
        assert result["accepted_increments"] == 13 and len(result["accepted_subincrements"]) == 26
        assert result["load_factor"] == .75
        cli = run_cli(executable, panel.directory / "job.json", output, "cli-export")
        assert {k: v for k, v in result.items() if k != "wall_seconds"} == {
            k: v for k, v in cli.items() if k != "wall_seconds"}

        # Also run the original gate geometry, IDs and contact names to check
        # that CAD export did not change the physical problem or accepted path.
        reference = dict(fixture, analysis=job["analysis"], solver=job["solver"])
        reference_path = output / "fixture.job.json"
        reference_path.write_text(json.dumps(reference))
        reference_result = run_cli(executable, reference_path, output, "cli-fixture")
        for field in ("history", "accepted_subincrements"):
            assert normalized_history(result[field]) == normalized_history(reference_result[field]), field
        if package:
            report = check_packaged_history(executable, output, job, result)

        doc.saveAs(str(output / "curved-tet10-adaptive-solved.FCStd"))
        solved_path = doc.FileName
        close_dialog(panel)
        panel = None
        App.closeDocument(doc.Name)
        doc = App.openDocument(solved_path)
        assert Path(doc.SolverMFEM.LastResult) == panel_output
        assert doc.getObject(result_name).NodeNumbers == list(range(1, 21))
        if package:
            solver = doc.SolverMFEM
            imported = latest_result(solver)
            assert imported is solver.LastResultObject and imported.Name == result_name
            assert imported.SolverHistory
            embedded = saved_history(solver, imported)
            assert embedded["history"] == result["history"]
            assert embedded["accepted_subincrements"] == [
                {key: value for key, value in row.items() if key not in ("displacement_mm", "reactions_N")}
                for row in result["accepted_subincrements"]
            ]
            displacement_error = max(math.dist(native_u, raw_u) for native_u, raw_u in zip(
                imported.DisplacementVectors, result["displacement"], strict=True))
            stress_error = max(
                abs(value - row[component])
                for component, label in enumerate(("XX", "YY", "ZZ", "XY", "XZ", "YZ"))
                for value, row in zip(getattr(imported, "NodeStress" + label),
                                      result["nodal_cauchy_stress_MPa"], strict=True)
            )
            assert displacement_error <= 1e-12 and stress_error <= 1e-10
            report.update(reopen_displacement_error_mm=displacement_error, reopen_stress_error_MPa=stress_error)
        contacts = ContactResultsPanel.from_solver(doc.SolverMFEM)
        if native:
            Gui.Control.showDialog(contacts)
        try:
            assert contacts.increment.count() == 26
            contacts.increment.setCurrentIndex(12)
            selected = result["accepted_subincrements"][12]
            record, = selected["contact_interfaces"]
            assert float(contacts.values["load_factor"].text()) == selected["load_factor"]
            assert abs(float(contacts.values["min_gap_mm"].text()) - record["min_gap_mm"]) < 1e-14
            assert abs(float(contacts.values["max_slip_mm"].text()) - record["max_slip_mm"]) < 1e-14
            assert abs(float(contacts.values["max_pressure_MPa"].text()) - record["max_pressure_MPa"]) < 1e-12
            for key in ("master_force_N", "slave_force_N"):
                displayed = ast.literal_eval(contacts.values[key].text())
                assert all(math.isclose(actual, expected, rel_tol=1e-14, abs_tol=1e-14)
                           for actual, expected in zip(displayed, record[key], strict=True))
        finally:
            close_dialog(contacts)
        if package:
            (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
        scope = "live"
        if package:
            scope = "registered workbench command" if native else "offscreen Qt panel"
        print(f"PASS {scope} CPU FreeCAD gate. FCStd setup and result reopened. All 13 increments and "
              "26 accepted subincrements match both CLI runs. Final load factor 0.75.", flush=True)
    finally:
        if panel is not None:
            if panel.process and panel.running:
                panel.process.kill()
                panel.process.waitForFinished()
            close_dialog(panel)
        if doc.Name in App.listDocuments():
            App.closeDocument(doc.Name)
        if previous:
            App.setActiveDocument(previous.Name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", action="store_true")
    parser.add_argument("runtime", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.package:
        from PySide import QtWidgets
        app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        main(None, args.output.resolve(), package=args.runtime.resolve(), native=False)
    else:
        main(args.runtime.resolve(), args.output.resolve())
