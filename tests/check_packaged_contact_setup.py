"""Create and round-trip a Tet4 Coulomb pair in an isolated MFEM Solid install."""

import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import FreeCAD as App
import Fem
import ObjectsFem

FIXTURE = Path(__file__).with_name("fixtures") / "packaged_tet4_contact_setup_v1.json"


def make_model(doc):
    from mfem_freecad.model import make_solver

    analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
    mesh = doc.addObject("Fem::FemMeshObject", "ContactMesh")
    analysis.addObject(mesh)
    fem = Fem.FemMesh()
    selections = []
    for index, (name, origin, x, depth) in enumerate(
        (("Slider", 0, 1, -0.4), ("Support", 1.05, 1.05, 0.4))
    ):
        body = doc.addObject("Part::Box", name)
        body.Length = body.Width = body.Height = 1
        body.Placement.Base = App.Vector(origin, 0, 0)
        doc.recompute()
        face = next(f"Face{i}" for i, shape in enumerate(body.Shape.Faces, 1)
                    if abs(shape.CenterOfMass.x - x) < 1e-10)
        selections.append((body, face))
        edge1, edge2 = (x, 0.7, 0.2), (x, 0.2, 0.7)
        if depth < 0:
            edge1, edge2 = edge2, edge1
        first = 4 * index + 1
        for node, point in enumerate(((x, 0.2, 0.2), edge1, edge2, (x + depth, 0.3, 0.3)), first):
            fem.addNode(*point, node)
        fem.addVolume(list(range(first, first + 4)), index + 1)
    mesh.FemMesh = fem
    solver = make_solver(doc, analysis, mesh)
    solver.ContactPenalty = 2300
    return solver, selections


def create_with_workbench(solver, selections):
    import FreeCADGui as Gui
    from mfem_freecad import gui as commands
    from mfem_freecad.general_contact import definitions

    labels = iter(("Sliding face", "Support face"))

    def warning(_parent, _title, message):
        raise AssertionError(message)

    widgets = SimpleNamespace(QInputDialog=SimpleNamespace(getText=lambda *_: (next(labels), True)),
                              QMessageBox=SimpleNamespace(warning=warning))
    with patch.object(commands, "QtWidgets", widgets):
        for body, face in selections:
            Gui.Selection.clearSelection()
            Gui.Selection.addSelection(body, face)
            Gui.runCommand("MFEM_ContactSet")
        Gui.Selection.clearSelection()
        for surface in definitions(solver.Document.Analysis, "Surface"):
            Gui.Selection.addSelection(surface)
        Gui.runCommand("MFEM_ContactPair")
    pair, = definitions(solver.Document.Analysis, "Pair")
    return pair


def check(package, output, *, native=True):
    package, output = package.resolve(), output.resolve()
    if native:
        import FreeCADGui as Gui

        assert App.GuiUp and "MFEMWorkbench" in Gui.listWorkbenches()
        Gui.activateWorkbench("MFEMWorkbench")
        assert {"MFEM_ContactSet", "MFEM_ContactPair"} <= set(Gui.listCommands())
    else:
        sys.path.insert(0, str(package))

    from mfem_freecad.bridge import export_job
    from mfem_freecad.general_contact import definitions, make_pair, make_surface
    from mfem_freecad.package_runtime import MANIFEST, PROJECT

    assert PROJECT == package and MANIFEST.is_file()
    fixture = json.loads(FIXTURE.read_text())
    expected_pair, = fixture["contact"]["pairs"]
    output.mkdir(parents=True, exist_ok=True)
    doc = App.newDocument("PackagedContactSetup")

    def verify(solver):
        assert not solver.Executable
        analysis = solver.Document.Analysis
        surfaces = definitions(analysis, "Surface")
        descriptions = []
        for surface in surfaces:
            (body, subelements), = surface.References
            descriptions.append(dict(id=surface.Name, label=surface.Label, body=body.Name,
                                     subelements=list(subelements)))
        assert descriptions == fixture["surface_references"], descriptions
        pair, = definitions(analysis, "Pair")
        assert (pair.Name, pair.Slave.Name, pair.Master.Name) == (
            expected_pair["id"], expected_pair["slave"], expected_pair["master"]
        )
        assert pair.NormalPenalty == expected_pair["penalty_N_per_mm3"]
        assert abs(pair.SearchDistance.getValueAs("mm").Value - expected_pair["search_distance_mm"]) < 1e-12
        assert str(pair.FrictionLaw) == "Coulomb"
        assert pair.FrictionCoefficient == expected_pair["friction"]["coefficient"]
        assert pair.TangentialStiffness == expected_pair["friction"]["tangential_stiffness_MPa_per_mm"]
        assert "N/mm³" in pair.getDocumentationOfProperty("NormalPenalty")
        assert "MPa/mm" in pair.getDocumentationOfProperty("TangentialStiffness")
        job, ids = export_job(solver)
        assert job["schema_version"] == 1 and job["device"] == "cpu"
        assert job["units"] == fixture["units"]
        assert job["contact"] == fixture["contact"], job["contact"]
        return job, ids

    try:
        solver, selections = make_model(doc)
        if native:
            pair = create_with_workbench(solver, selections)
        else:
            slave, master = [make_surface(doc.Analysis, label, [(body, [face])])
                             for label, (body, face) in zip(("Sliding face", "Support face"), selections, strict=True)]
            pair = make_pair(doc.Analysis, slave, master, solver.ContactPenalty, 0.1)
        pair.SearchDistance = "0.006 cm"
        pair.FrictionLaw = "Coulomb"
        pair.FrictionCoefficient = 0.42
        pair.TangentialStiffness = 815
        doc.recompute()
        reference = verify(solver)
        saved = output / "Tet4ContactSetup.FCStd"
        doc.saveAs(str(saved))
    finally:
        App.closeDocument(doc.Name)

    doc = App.openDocument(str(saved))
    try:
        reopened = verify(doc.SolverMFEM)
        assert reopened == reference
        (output / "job.json").write_text(json.dumps(reopened[0], indent=2) + "\n")
    finally:
        App.closeDocument(doc.Name)
    scope = "registered workbench commands" if native else "headless package API"
    print(f"PASS packaged Tet4 Coulomb setup, FCStd reopen and export ({scope})", flush=True)


if __name__ == "__main__":
    check(Path(sys.argv[1]), Path(sys.argv[2]), native=False)
