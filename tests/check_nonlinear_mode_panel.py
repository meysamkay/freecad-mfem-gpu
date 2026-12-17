"""Exercise the analysis selector with real FreeCAD meshes and Qt button clicks."""

import json
from pathlib import Path
import sys

import FreeCAD as App
import Fem
import ObjectsFem
import Part
from PySide import QtWidgets

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "addon"))

from mfem_freecad.gmsh_tet10 import FREECAD_TO_H1, OUTWARD_FACES
from mfem_freecad.gui import SolverPanel
from mfem_freecad.model import make_solver


def check(output):
    fixture = json.loads((ROOT / "tests/fixtures/curved_tet10_v2.json").read_text())
    points = [App.Vector(*xyz) for xyz in fixture["nodes"]]
    points[7].z = 0  # Planar CAD faces are sufficient for the panel check.
    doc = App.newDocument("MFEMAnalysisMode")
    panel = None
    try:
        analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
        linear = doc.addObject("Fem::FemMeshObject", "Tet4Mesh")
        tet4 = Fem.FemMesh()
        for node, p in enumerate(points[:4], 1):
            tet4.addNode(p.x, p.y, p.z, node)
        tet4.addVolume([1, 2, 3, 4])
        linear.FemMesh = tet4
        analysis.addObject(linear)

        tet10 = Fem.FemMesh()
        for node, p in enumerate(points, 1):
            tet10.addNode(p.x, p.y, p.z, node)
        tet10.addVolume([FREECAD_TO_H1.index(i) + 1 for i in range(10)])
        faces = []
        for slots in OUTWARD_FACES:
            corners = [points[i] for i in slots[:3]]
            faces.append(Part.Face(Part.makePolygon(corners + corners[:1])))
            tet10.addFace([i + 1 for i in slots])
        solid = doc.addObject("Part::Feature", "Tet10Solid")
        solid.Shape = Part.makeSolid(Part.makeShell(faces))
        quadratic = ObjectsFem.makeMeshGmsh(doc, "Tet10Mesh")
        quadratic.Shape = solid
        quadratic.ElementOrder = "2nd"
        quadratic.FemMesh = tet10
        analysis.addObject(quadratic)

        fixed = ObjectsFem.makeConstraintFixed(doc)
        fixed.References = [(solid, ["Face1"])]
        analysis.addObject(fixed)
        solver = make_solver(doc, analysis, quadratic)
        solver.OutputDirectory = str(output / "runs")
        panel = SolverPanel(solver)
        assert panel.analysis_mode.currentText() == "Default"
        default_job, _ = panel.checked_job()
        assert default_job["schema_version"] == 2 and "analysis" not in default_job

        def reject(mesh_name):
            for button in (panel.check, panel.run):
                panel.log.clear()
                button.click()
                message = panel.log.toPlainText()
                assert mesh_name in message, message
                assert "Select CPU and a Tet10 mesh, or use Default analysis." in message, message
                assert panel.process is None and not panel.running
                assert not (output / "runs").exists()

        panel.analysis_mode.setCurrentText("Nonlinear Tet10")
        panel.device.setCurrentText("cuda")
        reject(quadratic.Name)
        panel.device.setCurrentText("cpu")
        panel.mesh.setCurrentIndex(panel.meshes.index(linear))
        reject(linear.Name)
        panel.mesh.setCurrentIndex(panel.meshes.index(quadratic))
        panel.log.clear()
        panel.check.click()
        assert "Model check passed" in panel.log.toPlainText(), panel.log.toPlainText()
        nonlinear_job, _ = panel.checked_job()
        assert nonlinear_job["analysis"] == "nonlinear_neo_hookean"
        assert nonlinear_job["device"] == "cpu"
        assert solver.AnalysisMode == "Nonlinear Tet10"

        path = output / "AnalysisMode.FCStd"
        doc.saveAs(str(path))
        panel.form.close()
        panel = None
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(path))
        panel = SolverPanel(doc.SolverMFEM)
        assert panel.analysis_mode.currentText() == "Nonlinear Tet10"
        assert panel.checked_job()[0] == nonlinear_job
        panel.analysis_mode.setCurrentText("Default")
        assert panel.checked_job()[0] == default_job
        linear = doc.getObject("Tet4Mesh")
        panel.mesh.setCurrentIndex(panel.meshes.index(linear))
        panel.device.setCurrentText("cuda")
        tet4_job, _ = panel.checked_job()
        assert tet4_job["schema_version"] == 1 and tet4_job["device"] == "cuda"
        print("PASS solver analysis mode, FCStd round trip and pre-launch CUDA/Tet4 rejection",
              flush=True)
    finally:
        if panel is not None:
            panel.form.close()
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    check(Path(sys.argv[1]).resolve())
