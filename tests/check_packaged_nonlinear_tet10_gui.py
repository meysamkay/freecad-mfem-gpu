"""Solve a CAD-derived Tet10 mesh from the installed FreeCAD solver panel."""

import json
import math
from pathlib import Path
import subprocess
import sys

import FreeCAD as App
import ObjectsFem
from femmesh.gmshtools import GmshTools
from PySide import QtWidgets

DISPLACEMENT_TOL_MM = 1e-12
REACTION_TOL_N = 1e-9
NATIVE_STRESS_TOL_MPA = 1e-10


def max_difference(left, right):
    values = [abs(a - b) for a, b in zip(left, right, strict=True)]
    assert values and all(map(math.isfinite, values))
    return max(values)


def check(package, gmsh, output):
    sys.path.insert(0, str(package))
    from mfem_freecad.gui import SolverPanel
    from mfem_freecad.model import make_solver
    from mfem_freecad.package_runtime import MANIFEST, PROJECT
    from mfem_freecad.result_data import latest_result

    assert PROJECT == package and MANIFEST.is_file()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["backends"] == ["cpu"]
    executable = package / "runtime/cpu/bin/mfem-solid"
    if App.GuiUp:
        import FreeCADGui as Gui
        Gui.activateWorkbench("MFEMWorkbench")

    App.ParamGet("User parameter:BaseApp/Preferences/Mod/Fem/Gmsh").SetString(
        "gmshBinaryPath", str(gmsh)
    )
    mesh_work = output / "gmsh"
    mesh_work.mkdir()
    doc = App.newDocument("PackagedNonlinearTet10")
    panel = None
    try:
        box = doc.addObject("Part::Box", "Box")
        box.Length, box.Width, box.Height = 4, 2, 2
        analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
        mesh = ObjectsFem.makeMeshGmsh(doc, "QuadraticMesh")
        mesh.Shape = box
        mesh.WorkingDirectory = str(mesh_work)
        mesh.CharacteristicLengthMax = "1.25 mm"
        mesh.ElementOrder = "2nd"
        analysis.addObject(mesh)
        doc.recompute()
        GmshTools(mesh).create_mesh()
        volumes = mesh.FemMesh.Volumes
        assert volumes and all(len(mesh.FemMesh.getElementNodes(i)) == 10 for i in volumes)

        def end_face(x):
            return next(f"Face{i}" for i, face in enumerate(box.Shape.Faces, 1)
                        if math.isclose(face.CenterOfMass.x, x, abs_tol=1e-9))

        fixed = ObjectsFem.makeConstraintFixed(doc, "FixedEnd")
        fixed.References = [(box, [end_face(0)])]
        moved = ObjectsFem.makeConstraintDisplacement(doc, "MovedEnd")
        moved.References = [(box, [end_face(4)])]
        moved.xFree, moved.yFree, moved.zFree = False, True, True
        moved.xDisplacement = "0.08 mm"
        transverse = ObjectsFem.makeConstraintDisplacement(doc, "TransverseRestraint")
        transverse.References = [(box, [f"Face{i}" for i in range(1, 7)])]
        transverse.xFree, transverse.yFree, transverse.zFree = True, False, False
        for restraint in (fixed, moved, transverse):
            analysis.addObject(restraint)

        solver = make_solver(doc, analysis, mesh)
        assert not solver.Executable
        panel = SolverPanel(solver)
        if App.GuiUp:
            Gui.Control.showDialog(panel)
        panel.analysis_mode.setCurrentText("Nonlinear Tet10")
        panel.device.setCurrentText("cpu")
        panel.steps.setValue(2)
        panel.adaptive_increments.setChecked(True)
        panel.min_increment.setText("0.05")
        panel.max_increment.setText("0.25")
        panel.increment_growth.setText("1.5")
        panel.max_cutbacks.setText("4")
        panel.record_accepted_subincrements.setChecked(True)
        panel.folder.setText(str(output / "runs"))
        panel.auto_results.setChecked(False)
        panel.run.click()
        assert panel.process, panel.log.toPlainText()
        assert Path(panel.process.program()).samefile(executable)
        if panel.running:
            assert panel.process.waitForFinished(30000)
        (output / "panel.log").write_text(panel.log.toPlainText())
        assert not panel.running and panel.progress.value() == 100 and solver.LastResult, panel.log.toPlainText()

        result_path = Path(solver.LastResult)
        job_path = result_path.with_name("job.json")
        job = json.loads(job_path.read_text())
        result = json.loads(result_path.read_text())
        assert job["analysis"] == "nonlinear_neo_hookean" and job["device"] == "cpu"
        assert result["status"] == "converged" and result["device"] == "cpu"
        assert result["load_factor"] == 1 and result["accepted_increments"] == 2
        trace = result["accepted_subincrements"]
        assert [row["load_factor"] for row in trace] == [0.25, 0.5, 0.75, 1.]
        assert len(job["boundary_faces"]) > 0
        assert all(face["type"] == "tri6" for face in job["boundary_faces"])

        cli_path = output / "cli-result.json"
        with (output / "cli.log").open("w") as log:
            subprocess.run([executable, job_path, cli_path], check=True, timeout=30,
                           stdout=log, stderr=subprocess.STDOUT)
        cli = json.loads(cli_path.read_text())
        assert cli["status"] == "converged" and cli["device"] == "cpu"
        assert cli["node_ids"] == result["node_ids"]
        displacement_error = max_difference(
            (x for row in result["displacement"] for x in row),
            (x for row in cli["displacement"] for x in row),
        )
        assert displacement_error <= DISPLACEMENT_TOL_MM

        def reactions(data):
            return {(r["node"], r["component"]): r["value"] for r in data["reactions"]}

        actual, reference = reactions(result), reactions(cli)
        assert actual.keys() == reference.keys() and actual
        reaction_error = max_difference(actual.values(), (reference[key] for key in actual))
        assert reaction_error <= REACTION_TOL_N
        assert result["history"] == cli["history"] and trace == cli["accepted_subincrements"]

        # Homogeneous axial stretch, with zero transverse displacements on the
        # boundary. Both the stress and loaded-end reaction have closed forms.
        stretch = 1.02
        mu, lam = 1000 / (2 * 1.3), 1000 * .3 / (1.3 * .4)
        transverse_stress = lam * math.log(stretch) / stretch
        axial_stress = transverse_stress + mu * (stretch**2 - 1) / stretch
        analytic_stress = (axial_stress, transverse_stress, transverse_stress, 0., 0., 0.)
        stress = result["nodal_cauchy_stress_MPa"]
        analytical_stress_error = max(max_difference(row, analytic_stress) for row in stress)
        assert analytical_stress_error <= 1e-6, analytical_stress_error
        thrust = sum(value for (node, component), value in actual.items()
                     if component == 0 and math.isclose(job["nodes"][node][0], 4, abs_tol=1e-9))
        assert abs(thrust - 4 * axial_stress) <= 1e-6, thrust
        assert latest_result(solver) is solver.LastResultObject
        saved = output / "NonlinearTet10.FCStd"
        doc.saveAs(str(saved))
    finally:
        if panel is not None:
            if App.GuiUp:
                Gui.Control.closeDialog()
            elif panel.form is not None:
                panel.form.close()
        App.closeDocument(doc.Name)

    doc = App.openDocument(str(saved))
    try:
        solver = doc.SolverMFEM
        native = latest_result(solver)
        assert native is solver.LastResultObject and native is not None
        assert solver.AnalysisMode == "Nonlinear Tet10" and solver.RecordAcceptedSubincrements
        assert native.NodeNumbers == result["node_ids"]
        assert native.Mesh.FemMesh.VolumeCount == len(volumes)
        native_displacement_error = max_difference(
            (x for row in native.DisplacementVectors for x in row),
            (x for row in result["displacement"] for x in row),
        )
        assert native_displacement_error <= DISPLACEMENT_TOL_MM
        native_stress_error = max(
            max_difference(getattr(native, "NodeStress" + component), (row[i] for row in stress))
            for i, component in enumerate(("XX", "YY", "ZZ", "XY", "XZ", "YZ"))
        )
        assert native_stress_error <= NATIVE_STRESS_TOL_MPA
        assert len(native.vonMises) == len(stress) and max(native.vonMises) > 10
        history = json.loads(native.SolverHistory)
        assert history["history"] == result["history"]
        assert history["accepted_subincrements"] == [
            {key: value for key, value in row.items() if key not in ("displacement_mm", "reactions_N")}
            for row in trace
        ]
    finally:
        App.closeDocument(doc.Name)
    report = {
        "freecad": ".".join(App.Version()[:3]), "freecad_gui_process": bool(App.GuiUp), "package": manifest,
        "gmsh": subprocess.check_output([gmsh, "--version"], stderr=subprocess.STDOUT, text=True).strip(),
        "nodes": result["nodes"], "tet10_elements": result["elements"], "subincrements": len(trace),
        "job": str(job_path), "cli_displacement_error_mm": displacement_error, "cli_reaction_error_N": reaction_error,
        "native_displacement_error_mm": native_displacement_error, "native_stress_error_MPa": native_stress_error,
        "analytical_stress_error_MPa": analytical_stress_error, "end_thrust_N": thrust,
        "tolerances": {"displacement_mm": DISPLACEMENT_TOL_MM, "reaction_N": REACTION_TOL_N,
                       "native_stress_MPa": NATIVE_STRESS_TOL_MPA, "analytical_stress_MPa": 1e-6,
                       "analytical_thrust_N": 1e-6, "accepted_history": "exact"},
    }
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS packaged nonlinear Tet10 GUI solve, FCStd native fields and CPU CLI parity", flush=True)


if __name__ == "__main__":
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    check(*(Path(arg).resolve() for arg in sys.argv[1:]))
