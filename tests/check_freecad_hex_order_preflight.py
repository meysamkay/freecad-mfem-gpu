"""Check Hex20/Hex27 rejection through FreeCAD export and the Qt Solver panel."""

import json
from pathlib import Path
import sys
from types import SimpleNamespace

import FreeCAD as App
import Fem
from PySide import QtWidgets

from check_hex8_freecad_export import make_model


def check(output):
    from mfem_freecad.bridge import analysis_for, export_job
    from mfem_freecad.gui import SolverPanel

    doc = App.newDocument("HexOrderPreflight")
    panel = None
    try:
        solver = make_model(doc)
        solver.OutputDirectory = str(output / "runs")
        analysis = analysis_for(solver)
        supported = solver.Mesh
        hex8_job, ids = export_job(solver)

        corners = ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0),
                   (0, 0, 1), (0, 1, 1), (1, 1, 1), (1, 0, 1))
        edges = ((0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6),
                 (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7))
        midsides = tuple(tuple((a + b) / 2 for a, b in zip(corners[i], corners[j], strict=True))
                         for i, j in edges)
        native = Fem.FemMesh()
        for node, xyz in enumerate(corners + midsides, 1):
            native.addNode(*xyz, node)
        native.addVolume(list(range(1, 21)), 1)
        assert len(native.getElementNodes(1)) == 20
        hex20 = doc.addObject("Fem::FemMeshObject", "Hex20Mesh")
        hex20.Label = "Quadratic brick selection (20 nodes)"
        hex20.FemMesh = native
        analysis.addObject(hex20)

        # FreeCAD 1.1.4 cannot construct a native Hex27 volume. Supply the
        # connectivity the exporter would see, on a selectable document object.
        hex27 = doc.addObject("App::FeaturePython", "Hex27Mesh")
        hex27.Label = "Quadratic brick selection (27 nodes)"
        hex27.addProperty("App::PropertyPythonObject", "FemMesh")
        volumes = {1: tuple(range(1, 28))}
        hex27.FemMesh = SimpleNamespace(Volumes=tuple(volumes), getElementNodes=volumes.__getitem__)
        analysis.addObject(hex27)
        doc.recompute()

        panel = SolverPanel(solver)
        for mesh, order in ((hex20, 20), (hex27, 27)):
            solver.Mesh = mesh
            panel.mesh.setCurrentIndex(panel.meshes.index(mesh))
            try:
                export_job(solver)
            except ValueError as error:
                message = str(error)
            else:
                raise AssertionError(f"Hex{order} was exported")
            assert f"{mesh.Label} ({mesh.Name})" in message, message
            assert f"Hex{order} volumes are unsupported" in message, message
            assert "Remesh with first-order Hex8 elements for FreeCAD." in message, message
            cli_advice = "use a v2 JSON job with the mfem-solid CLI"
            assert (cli_advice in message) == (order == 27), message
            for button in (panel.check, panel.run):
                panel.log.clear()
                button.click()
                assert message in panel.log.toPlainText(), panel.log.toPlainText()
                assert panel.process is None and not (output / "runs").exists()
            print(f"Hex{order}: {message}", flush=True)

        panel.mesh.setCurrentIndex(panel.meshes.index(supported))
        assert {element["type"] for element in hex8_job["elements"]} == {"hex8"}
        for device in ("cpu", "cuda"):
            panel.device.setCurrentText(device)
            panel.log.clear()
            panel.check.click()
            assert "Model check passed" in panel.log.toPlainText(), panel.log.toPlainText()
            assert panel.checked_job() == (dict(hex8_job, device=device), ids)
            assert panel.process is None and not (output / "runs").exists()
        (output / "hex8-job.json").write_text(json.dumps(hex8_job, indent=2) + "\n")
        print(f"PASS FreeCAD {'.'.join(App.Version()[:3])} Hex20/Hex27 preflight and Hex8 alternatives",
              flush=True)
    finally:
        if panel is not None:
            panel.form.close()
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    check(Path(sys.argv[1]).resolve())
