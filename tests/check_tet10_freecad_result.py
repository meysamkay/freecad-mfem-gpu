"""Import a solved curved Tet10 case and verify native result display and persistence."""

import json
import math
from pathlib import Path
import shutil
import sys

import FreeCAD as App
from femresult import resulttools

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
from mfem_freecad.bridge import export_job, import_result


STRESS_COMPONENTS = ("XX", "YY", "ZZ", "XY", "XZ", "YZ")


def mesh_snapshot(mesh):
    return (dict(mesh.Nodes), {e: mesh.getElementNodes(e) for e in mesh.Volumes},
            {e: mesh.getElementNodes(e) for e in mesh.Faces})


def check_result(imported, result, source_mesh):
    ids = result["node_ids"]
    stress = result["nodal_cauchy_stress_MPa"]
    assert list(imported.NodeNumbers) == ids
    assert mesh_snapshot(imported.Mesh.FemMesh) == source_mesh
    assert all(len(nodes) == 10 for nodes in source_mesh[1].values())
    assert all(len(nodes) == 6 for nodes in source_mesh[2].values())
    displacement_error = max(abs(v - ref) for got, expected in
                             zip(imported.DisplacementVectors, result["displacement"], strict=True)
                             for v, ref in zip(got, expected, strict=True))
    stress_error = max(abs(v - row[i]) for i, component in enumerate(STRESS_COMPONENTS)
                       for v, row in zip(getattr(imported, "NodeStress" + component), stress, strict=True))
    assert displacement_error <= 1e-12 and stress_error <= 1e-12
    assert len(imported.vonMises) == len(ids) and max(imported.vonMises) > min(imported.vonMises)
    assert all(math.isfinite(value) for value in imported.vonMises)
    return displacement_error, stress_error


def display_stress(imported, target):
    import FreeCADGui as Gui

    resulttools.show_result(imported, "Sabs")
    resulttools.show_displacement(imported, 1.0)
    assert imported.Mesh.ViewObject.Visibility
    view = Gui.activeDocument().activeView()
    view.viewAxonometric()
    view.fitAll()
    Gui.updateGui()
    view.saveImage(str(target), 820, 680, "White")
    assert target.is_file() and target.stat().st_size > 0


def check_panel(solver, result_path, output):
    from PySide import QtCore
    from mfem_freecad.gui import SolverPanel

    panel = SolverPanel(solver)
    panel.job, panel.ids = export_job(solver)
    panel.process = QtCore.QProcess(panel.form)
    panel.directory, panel.output = output, result_path
    panel.cancelled, panel.partial = False, ""
    panel.auto_results.setChecked(False)
    panel.finished(0)
    assert panel.progress.value() == 100, panel.log.toPlainText()
    imported = panel.result_object
    panel.form.deleteLater()
    return imported


def main(source, result_path, output):
    output.mkdir(parents=True, exist_ok=True)
    input_copy = output / "InputTet10.FCStd"
    shutil.copyfile(source, input_copy)
    result = json.loads(result_path.read_text())
    doc = App.openDocument(str(input_copy))
    try:
        solver = doc.SolverMFEM
        source_mesh = mesh_snapshot(solver.Mesh.FemMesh)
        _, ids = export_job(solver)
        before = {o.Name for o in doc.Objects}
        malformed = (
            (dict(result, node_ids=result["node_ids"][::-1]), "node IDs"),
            (dict(result, element_connectivity=result["element_connectivity"][::-1]), "connectivity"),
            (dict(result, nodal_cauchy_stress_MPa=[None] * len(ids)), "nodal stress"),
        )
        for invalid, expected in malformed:
            try:
                import_result(solver, invalid, ids)
            except ValueError as error:
                assert expected in str(error), error
            else:
                raise AssertionError(f"accepted invalid {expected}")
            assert {o.Name for o in doc.Objects} == before

        imported = check_panel(solver, result_path, output) if App.GuiUp else import_result(solver, result, ids)
        errors = check_result(imported, result, source_mesh)
        if App.GuiUp:
            display_stress(imported, output / "stress-before.png")
        saved = output / "QuadraticResult.FCStd"
        name = imported.Name
        doc.saveAs(str(saved))
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(saved))
        imported = doc.getObject(name)
        restored_errors = check_result(imported, result, source_mesh)
        if App.GuiUp:
            assert imported.Mesh.ViewObject.Visibility
            display_stress(imported, output / "stress-reopened.png")
        displacement_error, stress_error = map(max, zip(errors, restored_errors))
        report = dict(gui=bool(App.GuiUp), nodes=len(ids), tet10=len(source_mesh[1]),
                      tri6=len(source_mesh[2]), max_displacement_error_mm=displacement_error,
                      max_stress_error_MPa=stress_error, tolerance=1e-12)
        (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
        print(f"PASS: gui={App.GuiUp}, {len(ids)} nodes, {len(source_mesh[1])} Tet10s, "
              f"{len(source_mesh[2])} Tri6s; displacement error {displacement_error:.6g} mm, "
              f"stress error {stress_error:.6g} MPa (both tol 1e-12)")
    finally:
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
