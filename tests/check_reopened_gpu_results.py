"""Compare reopened FreeCAD probes, history and CSV with archived CUDA output."""

import ast
import csv
import json
import math
from pathlib import Path
import shutil

import FreeCAD as App
from PySide import QtCore

from mfem_freecad.bridge import import_result
from mfem_freecad.contact_results import ContactResultsPanel
from mfem_freecad.gui import SolverPanel
from mfem_freecad.model import prop
from mfem_freecad.result_data import ResultDataPanel, latest_result


def von_mises(stress):
    xx, yy, zz, xy, xz, yz = stress
    return math.sqrt(((xx - yy)**2 + (yy - zz)**2 + (zz - xx)**2) / 2
                     + 3 * (xy**2 + xz**2 + yz**2))


def close_value(got, expected):
    assert math.isclose(got, expected, rel_tol=1e-12, abs_tol=1e-12), (got, expected)


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def check_data(solver, raw, out):
    native = latest_result(solver)
    panel = ResultDataPanel(solver)
    try:
        assert "Backend: cuda" in panel.summary.text()
        assert f"Contact force (N): {raw['contact_force_N']}" in panel.summary.text()
        assert f"Support reaction (N): {raw['support_reaction_N']}" in panel.summary.text()
        assert f"Maximum penetration (mm): {raw['max_penetration_mm']}" in panel.summary.text()
        assert len(native.NodeNumbers) == len(raw["displacement"]) == raw["nodes"]
        row = max(range(raw["nodes"]), key=lambda index: math.hypot(*raw["displacement"][index]))
        node = native.NodeNumbers[row]
        panel.node.setText(str(node))
        panel.node.editingFinished.emit()
        shown = panel.node_value.text().splitlines()
        displacement = ast.literal_eval(shown[0].removeprefix("Displacement (mm): "))
        assert len(displacement) == 3
        for a, b in zip(displacement, raw["displacement"][row], strict=True):
            close_value(a, b)
        close_value(float(shown[1].removeprefix("Magnitude (mm): ")), math.hypot(*raw["displacement"][row]))
        close_value(float(shown[2].removeprefix("Von Mises (MPa): ")), von_mises(raw["nodal_cauchy_stress_MPa"][row]))
        panel.sample.setValue(len(raw["history"]))
        assert json.loads(panel.sample_value.toPlainText()) == raw["history"][-1]

        panel.export_nodes(out / "nodes.csv")
        rows = read_csv(out / "nodes.csv")
        assert [int(row["node_id"]) for row in rows] == list(native.NodeNumbers)
        for row, u, stress in zip(rows, raw["displacement"], raw["nodal_cauchy_stress_MPa"], strict=True):
            for name, value in zip(("ux_mm", "uy_mm", "uz_mm"), u, strict=True):
                close_value(float(row[name]), value)
            close_value(float(row["displacement_mm"]), math.hypot(*u))
            close_value(float(row["von_mises_MPa"]), von_mises(stress))

        panel.export_history(out / "history.csv")
        rows = read_csv(out / "history.csv")
        assert len(rows) == len(raw["history"])
        for row, expected in zip(rows, raw["history"], strict=True):
            assert {key: json.loads(row[key]) for key in expected} == expected
            assert all(not value for key, value in row.items() if key not in expected)
    finally:
        panel.form.deleteLater()


def check_animation(solver):
    solver_panel = SolverPanel(solver)
    assert solver_panel.result_button.isEnabled() and solver_panel.data_button.isEnabled()
    solver_panel.form.deleteLater()

    panel = ResultDataPanel(solver)
    view = panel.view
    factors = []

    class ViewProbe:
        def __getattr__(self, name):
            return getattr(view, name)

        def applyDisplacement(self, factor):
            factors.append(factor)
            view.applyDisplacement(factor)

    panel.view = ViewProbe()
    panel.timer.setInterval(5)
    loop = QtCore.QEventLoop()
    panel.timer.timeout.connect(lambda: loop.quit() if len(factors) >= 2 else None)
    QtCore.QTimer.singleShot(5000, loop.quit)
    panel.animate.click()
    assert panel.timer.isActive()
    loop.exec()
    assert panel.timer.isActive() and len(factors) >= 2, factors
    close_value(factors[0], 0)
    close_value(factors[1], math.sin(math.tau / 24))
    # Exercise the extrema and final restore without relying on the display
    # server to render a complete cycle within a fixed time.
    for frame, expected in ((6, 1), (12, 0), (18, -1), (23, 1)):
        panel.frame = frame
        panel.animation_frame()
        close_value(factors[-1], expected)
    assert not panel.timer.isActive()
    panel.form.deleteLater()
    return factors


def check(root, output):
    raw_tension = root / "results/w40d1-JnDW2i/gui-cuda-9VD6hs/gui-result.json"
    raw_contact = root / "results/mcp-live-20261116-171320/contact-cuda/run-3ffafe15b759/result.json"
    for name, source, raw_path in (
        ("tension", raw_tension.with_name("Example.FCStd"), raw_tension),
        ("contact", raw_contact.parents[2] / "contact-cuda.FCStd", raw_contact),
    ):
        out = output / name
        out.mkdir()
        raw = json.loads(raw_path.read_text())
        assert raw["device"] == "cuda" and raw["status"] == "converged"
        copied = out / "ArchivedGPU.FCStd"
        shutil.copyfile(source, copied)
        doc = App.openDocument(str(copied))
        try:
            solver = doc.SolverMFEM
            assert not getattr(solver, "LastResultObject", None)
            check_data(solver, raw, out)
            if name == "tension":
                factors = check_animation(solver)
                print(f"Native animation factors {factors}", flush=True)
            else:
                assert math.hypot(*raw["contact_force_N"]) > 0 and raw["max_penetration_mm"] > 0
            # Reimport the same genuine GPU data to exercise the new embedded history.
            imported = import_result(solver, raw, list(latest_result(solver).NodeNumbers))
            prop(solver, "Link", "LastResultObject", imported, "Results")
            solver.LastResult = str(out / "unavailable" / "result.json")
            portable = out / "Portable.FCStd"
            doc.recompute()
            doc.saveAs(str(portable))
        finally:
            App.closeDocument(doc.Name)
        reopened = App.openDocument(str(portable))
        try:
            reopened_solver = reopened.SolverMFEM
            assert not Path(reopened_solver.LastResult).exists()
            assert reopened_solver.LastResultObject is latest_result(reopened_solver)
            portable_exports = out / "portable"
            portable_exports.mkdir()
            check_data(reopened_solver, raw, portable_exports)
            for filename in ("nodes.csv", "history.csv"):
                assert (out / filename).read_bytes() == (portable_exports / filename).read_bytes()
        finally:
            App.closeDocument(reopened.Name)
        print(f"PASS reopened CUDA {name}: {raw['nodes']} nodes, {len(raw['history'])} history rows", flush=True)
    check_curved_history(root, output / "curved-contact")


def check_curved_history(root, out):
    out.mkdir()
    raw = json.loads((root / "results/w22d4-coulomb-tBeN4u/cuda-host/gate.json").read_text())
    assert raw["device"] == "cuda" and raw["status"] == "converged"
    model = root / "results/w22d4-freecad-e3tnT8/acceptance/curved-tet10-adaptive.FCStd"
    scratch = out / "Setup.FCStd"
    shutil.copyfile(model, scratch)
    portable = out / "Portable.FCStd"
    doc = App.openDocument(str(scratch))
    try:
        solver = doc.SolverMFEM
        imported = import_result(solver, raw, raw["node_ids"])
        prop(solver, "Link", "LastResultObject", imported, "Results")
        solver.LastResult = str(out / "unavailable" / "result.json")
        doc.recompute()
        doc.saveAs(str(portable))
    finally:
        App.closeDocument(doc.Name)
    doc = App.openDocument(str(portable))
    try:
        solver = doc.SolverMFEM
        assert not Path(solver.LastResult).exists()
        panel = ResultDataPanel(solver)
        panel.series.setCurrentIndex(panel.series.findData("accepted_subincrements"))
        rows = raw["accepted_subincrements"]
        panel.sample.setValue(len(rows))
        reduced = [{k: v for k, v in row.items() if k not in ("displacement_mm", "reactions_N")}
                   for row in rows]
        assert json.loads(panel.sample_value.toPlainText()) == reduced[-1]
        panel.export_history(out / "accepted-subincrements.csv")
        for exported, expected in zip(read_csv(out / "accepted-subincrements.csv"), reduced, strict=True):
            assert {key: json.loads(exported[key]) for key in expected} == expected

        contact = ContactResultsPanel.from_solver(solver)
        assert contact.increment.count() == len(rows)
        active = max(range(len(rows)), key=lambda i: rows[i]["contact_interfaces"][0]["max_slip_mm"])
        contact.increment.setCurrentIndex(active)
        expected = rows[active]["contact_interfaces"][0]
        assert expected["max_slip_mm"] > 0
        for key in ("min_gap_mm", "max_pressure_MPa", "max_slip_mm"):
            close_value(float(contact.values[key].text()), expected[key])
        contact.form.deleteLater()
        panel.form.deleteLater()
    finally:
        App.closeDocument(doc.Name)
    print(f"PASS reopened CUDA curved contact: {len(rows)} accepted subincrements", flush=True)
