"""Save and reopen the general-contact setup using native FreeCAD properties."""

import json
from pathlib import Path
import sys

import FreeCAD as App
import Fem
import ObjectsFem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
from mfem_freecad.bridge import export_job
from mfem_freecad.general_contact import definitions, make_pair, make_surface, suggest_pairs
from mfem_freecad.model import make_solver


def x_face(obj, x):
    return next(f"Face{i}" for i, face in enumerate(obj.Shape.Faces, 1)
                if abs(face.CenterOfMass.x - x) < 1e-10)


def fixture():
    doc = App.newDocument("GeneralContactCheck")
    analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
    mesh_obj = doc.addObject("Fem::FemMeshObject", "Mesh")
    analysis.addObject(mesh_obj)
    solver = make_solver(doc, analysis, mesh_obj)
    mesh = Fem.FemMesh()
    specs = [("First", 0, 1, -0.4), ("Second", 1.05, 1.05, 0.4), ("Third", 3, 3, 0.4)]
    bodies = []
    for i, (name, origin, x, apex) in enumerate(specs):
        body = doc.addObject("Part::Box", name)
        body.Length = body.Width = body.Height = 1
        body.Placement.Base = App.Vector(origin, 0, 0)
        bodies.append(body)
        first = 4 * i + 1
        for node, point in enumerate([(x, .2, .2), (x, .7, .2), (x, .2, .7), (x + apex, .3, .3)], first):
            mesh.addNode(*point, node)
        mesh.addVolume([first, first + 1, first + 2, first + 3], i + 1)
    mesh_obj.FemMesh = mesh
    doc.recompute()
    return solver, bodies, specs


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    solver, bodies, specs = fixture()
    doc = solver.Document
    analysis = doc.Analysis
    sets = [make_surface(analysis, body.Label + " contact", [(body, [x_face(body, spec[2])])])
            for body, spec in zip(bodies, specs, strict=True)]
    assert list(suggest_pairs(analysis, 0.04)) == []
    nearby = list(suggest_pairs(analysis, 0.06))
    assert nearby == [(sets[0], sets[1])]
    pair = make_pair(analysis, *nearby[0], 2300, 0.06)
    assert list(suggest_pairs(analysis, 0.06)) == []
    job = export_job(solver)[0]["contact"]
    assert job["type"] == "surface_pairs"
    assert [row["faces"] for row in job["surfaces"]] == [[{"element": 0, "face": 3}],
                                                        [{"element": 1, "face": 3}]]
    assert job["pairs"][0]["slave"] == sets[0].Name and job["pairs"][0]["master"] == sets[1].Name

    pair.FrictionLaw = "Coulomb"
    pair.FrictionCoefficient = 0.42
    pair.TangentialStiffness = 815
    names, reference_names = [obj.Name for obj in sets], [x_face(obj, spec[2]) for obj, spec in zip(bodies, specs)]
    pair_name = pair.Name
    path = out / "general-contact.FCStd"
    doc.recompute()
    doc.saveAs(str(path))
    App.closeDocument(doc.Name)
    reopened = App.openDocument(str(path))
    try:
        analysis, solver, pair = reopened.Analysis, reopened.SolverMFEM, reopened.getObject(pair_name)
        assert [obj.Name for obj in definitions(analysis, "Surface")] == names
        for name, body, ref in zip(names, specs, reference_names, strict=True):
            surf = reopened.getObject(name)
            assert surf.References[0][0].Name == body[0] and list(surf.References[0][1]) == [ref]
            assert surf.Label == body[0] + " contact"
        assert pair.Slave.Name == names[0] and pair.Master.Name == names[1]
        assert pair.NormalPenalty == 2300 and abs(pair.SearchDistance.Value - 0.06) < 1e-12
        assert str(pair.FrictionLaw) == "Coulomb"
        assert pair.FrictionCoefficient == 0.42 and pair.TangentialStiffness == 815
        assert list(suggest_pairs(analysis, 0.06)) == []
        coulomb = dict(job, pairs=[dict(job["pairs"][0], friction={
            "coefficient": 0.42, "tangential_stiffness_MPa_per_mm": 815,
        })])
        assert export_job(solver)[0]["contact"] == coulomb
        pair.FrictionLaw = "Frictionless"
        assert export_job(solver)[0]["contact"] == job
        (out / "contact.json").write_text(json.dumps(job, indent=2) + "\n")
    finally:
        App.closeDocument(reopened.Name)
    print("PASS FreeCAD named sets, pair suggestions, friction settings and FCStd round trip")


def gui(out):
    """Exercise live commands with scripted dialog responses."""
    from types import SimpleNamespace
    from unittest.mock import patch
    import FreeCADGui as Gui
    from mfem_freecad import gui as commands

    assert App.GuiUp
    previous = App.ActiveDocument
    selection = [(item.Object, list(item.SubElementNames)) for item in Gui.Selection.getSelectionEx()]
    solver, bodies, specs = fixture()
    doc = solver.Document
    try:
        state = SimpleNamespace(label="", accept=True)

        def choose(_parent, _title, _label, choices, _index, _editable):
            assert len(choices) == 1 and "First contact" in choices[0] and "Second contact" in choices[0]
            return choices[0], True

        def warning(_parent, _title, message):
            raise AssertionError(message)

        dialogs = SimpleNamespace(getText=lambda *_: (state.label, state.accept),
                                  getDouble=lambda *_: (0.06, True), getItem=choose)
        widgets = SimpleNamespace(QInputDialog=dialogs, QMessageBox=SimpleNamespace(warning=warning))
        with patch.object(commands, "QtWidgets", widgets):
            def run(kind):
                commands.Command(kind, kind, kind).Activated()

            for body, spec in zip(bodies, specs, strict=True):
                Gui.Selection.clearSelection()
                Gui.Selection.addSelection(body, x_face(body, spec[2]))
                state.label = body.Label + " contact"
                run("ContactSet")
            sets = definitions(doc.Analysis, "Surface")
            assert len(sets) == 3
            Gui.Selection.clearSelection()
            Gui.Selection.addSelection(bodies[0], x_face(bodies[0], specs[0][2]))
            state.accept = False
            run("ContactSet")
            assert definitions(doc.Analysis, "Surface") == sets
            run("SuggestPairs")
            suggested = definitions(doc.Analysis, "Pair")[0]
            assert Gui.Selection.getSelection() == [suggested]
            assert suggested.Slave == sets[0] and suggested.Master == sets[1]
            Gui.Selection.clearSelection()
            Gui.Selection.addSelection(sets[1])
            Gui.Selection.addSelection(sets[2])
            run("ContactPair")
            manual = definitions(doc.Analysis, "Pair")[1]
            assert manual.Slave == sets[1] and manual.Master == sets[2]
        suggested.FrictionLaw = "Coulomb"
        suggested.FrictionCoefficient = 0.42
        path = out / "gui-general-contact.FCStd"
        doc.recompute()
        doc.saveAs(str(path))
        name = suggested.Name
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(path))
        assert doc.getObject(name).FrictionCoefficient == 0.42
        assert len(definitions(doc.Analysis, "Pair")) == 2
        print("PASS live FreeCAD general-contact commands, selection, cancel and reopen")
    finally:
        App.closeDocument(doc.Name)
        if previous:
            App.setActiveDocument(previous.Name)
        Gui.Selection.clearSelection()
        for obj, subnames in selection:
            if subnames:
                for subname in subnames:
                    Gui.Selection.addSelection(obj, subname)
            else:
                Gui.Selection.addSelection(obj)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
