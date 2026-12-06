"""Exercise the same FreeCAD model checks from export and the solver panel."""

from pathlib import Path
import sys

import FreeCAD as App
import ObjectsFem

from check_freecad_general_contact import fixture, x_face
from mfem_freecad.bridge import export_job
from mfem_freecad.general_contact import make_pair, make_surface
from mfem_freecad.model import make_boundary


def check(output, *, gui=False):
    solver, bodies, specs = fixture()
    doc = solver.Document
    analysis = doc.Analysis
    solver.Mesh.Label = "Structural volume mesh"
    solver.OutputDirectory = str(output / "runs")
    left, right = [
        make_surface(analysis, label, [(body, [x_face(body, spec[2])])])
        for label, body, spec in zip(("Moving interface", "Support interface"), bodies, specs)
    ]
    pair = make_pair(analysis, left, right, 2300, 0.06)
    pair.Label = "Contact at the seam"
    panel = None
    if gui:
        from mfem_freecad.gui import SolverPanel
        panel = SolverPanel(solver)

    def rejected(*phrases):
        try:
            export_job(solver)
        except ValueError as error:
            message = str(error)
        else:
            raise AssertionError("Invalid model exported.")
        assert all(phrase in message for phrase in phrases), message
        if panel is not None:
            panel.log.clear()
            panel.check.click()
            assert message in panel.log.toPlainText(), panel.log.toPlainText()
            panel.log.clear()
            panel.run.click()
            assert message in panel.log.toPlainText(), panel.log.toPlainText()
            assert panel.process is None
            assert not Path(solver.OutputDirectory).exists()
        print(message, flush=True)

    try:
        expected = export_job(solver)
        body = bodies[0]
        valid = left.References
        left.References = [(body, ["Face999"])]
        rejected("Moving interface", left.Name, body.Name, "Face999", "Select it again")
        left.References = valid

        fixed = ObjectsFem.makeConstraintFixed(doc)
        fixed.Label = "Clamped edge side"
        analysis.addObject(fixed)
        fixed.References = [(body, ["Face999"])]
        rejected("Clamped edge side", fixed.Name, body.Name, "Face999", "Select it again")
        doc.removeObject(fixed.Name)

        solver.Device = "cuda"
        if panel is not None:
            panel.device.setCurrentText("cuda")
        rejected("Contact at the seam", pair.Name, "Structural volume mesh", "CPU Tet4", "Select CPU")
        solver.Device = "cpu"
        if panel is not None:
            panel.device.setCurrentText("cpu")

        first = make_boundary(doc, analysis, "Displacement", node_ids=[1])
        second = make_boundary(doc, analysis, "Displacement", node_ids=[1])
        first.Label, second.Label = "Hold foot", "Move foot"
        second.Displacement = App.Vector(0.1, 0, 0)
        rejected("Move foot", "Hold foot", "mesh node 1, X", "prescribe the same displacement")
        doc.removeObject(first.Name)
        doc.removeObject(second.Name)

        assert export_job(solver) == expected
        if panel is not None:
            panel.log.clear()
            panel.check.click()
            messages = panel.log.toPlainText()
            assert all(text in messages for text in (
                "Model check passed", "Structural volume mesh", "Moving interface", "Support interface"
            )), messages
            assert panel.process is None and not Path(solver.OutputDirectory).exists()
        print(f"PASS FreeCAD {'.'.join(App.Version()[:3])} model preflight ({'GUI' if gui else 'export'})",
              flush=True)
    finally:
        if panel is not None:
            panel.form.close()
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
