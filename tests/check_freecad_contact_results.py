"""Compare native FreeCAD contact history controls with solver output."""

import json
from pathlib import Path
import sys

import FreeCAD as App

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
from mfem_freecad.contact_results import ContactResultsPanel
from mfem_freecad.general_contact import make_pair, make_surface
from mfem_freecad.model import make_solver


def select(combo, value):
    index = combo.findData(value)
    assert index >= 0, value
    combo.setCurrentIndex(index)


def check_values(panel, step, pair_id, row):
    select(panel.pair, pair_id)
    select(panel.increment, step)
    record = next(item for item in row["contact_interfaces"] if item["id"] == pair_id)
    seen = {}
    for key, value in panel.values.items():
        expected = row.get(key) if key == "load_factor" else record.get(key)
        text = value.text()
        if expected is None:
            assert text == "Unavailable", (key, text)
            seen[key] = None
        elif isinstance(expected, list):
            actual = [float(part) for part in text[1:-1].split(",")]
            assert len(actual) == 3
            assert all(abs(a - b) <= 1e-12 for a, b in zip(actual, expected, strict=True)), key
            seen[key] = actual
        else:
            actual = float(text)
            assert abs(actual - expected) <= 1e-12, (key, actual, expected)
            seen[key] = actual
    return seen


def gui(source, out):
    import FreeCADGui as Gui

    assert App.GuiUp
    previous = App.ActiveDocument
    doc = App.newDocument("ContactHistoryCheck")
    out.mkdir(exist_ok=True, parents=True)
    try:
        solver = make_solver(doc)
        solver.LastResult = str(source)
        result = json.loads(source.read_text())
        rows = {row["step"]: row for row in result["history"] if "contact_interfaces" in row}
        panel = ContactResultsPanel.from_solver(solver)
        show = not Gui.Control.activeDialog()
        if show:
            Gui.Control.showDialog(panel)
        try:
            assert not show or Gui.Control.activeDialog()
            assert panel.increment.count() == 66 and panel.increment.currentData() == 66
            selected = {f"{step}/{name}": check_values(panel, step, name, rows[step])
                        for step, name in ((1, "pair-a"), (2, "pair-a"), (2, "self"), (66, "self"))}
        finally:
            if show:
                Gui.Control.closeDialog()
            else:
                panel.form.deleteLater()

        box = doc.addObject("Part::Box", "ContactBox")
        doc.recompute()
        slave = make_surface(doc.MFEMAnalysis, "Left face", [(box, ["Face1"])])
        master = make_surface(doc.MFEMAnalysis, "Right face", [(box, ["Face2"])])
        pair = make_pair(doc.MFEMAnalysis, slave, master, 1000, 0.1)
        pair.Label = "Recorded slip example"
        # The nonlinear CLI's frictionless fixture has no slip history.
        # Exercise the optional field and rejected-record filtering separately.
        record = dict(rows[2]["contact_interfaces"][0], id=pair.Name, max_slip_mm=0.00625)
        accepted = dict(rows[2], contact_interfaces=[record])
        rejected = dict(accepted, step=3, event="increment_rejected",
                        contact_interfaces=[dict(record, max_slip_mm=99)])
        path = out / "optional-slip-fixture.json"
        path.write_text(json.dumps(dict(status="converged", history=[accepted, rejected]), indent=2))
        solver.LastResult = str(path)
        panel = ContactResultsPanel.from_solver(solver)
        assert panel.pair.currentText() == pair.Label and panel.increment.count() == 1
        selected["optional-slip"] = check_values(panel, 2, pair.Name, accepted)
        assert panel.increment.findData(3) == -1
        panel.form.deleteLater()
        (out / "selected-values.json").write_text(json.dumps(selected, indent=2) + "\n")
        print("PASS FreeCAD contact increment and pair selectors, optional slip and rejected-row filtering")
    finally:
        App.closeDocument(doc.Name)
        if previous:
            App.setActiveDocument(previous.Name)
