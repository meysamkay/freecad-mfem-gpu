"""Verify committed-load progress through the CLI and the live FreeCAD solver panel."""

from copy import deepcopy
import json
from pathlib import Path
import sys

from check_checkpoint_identity import run, write
from check_load_steps import make_job


def cases():
    job = make_job()
    job["solver"].update(max_newton=2, relative_tolerance=1e-6, max_cutbacks=1, verify_tangent=False)
    job["load_steps"] = [
        dict(increments=1, curve=[[0, 0], [1, 0.1]]),
        dict(increments=1, curve=[[0, 0.1], [0.5, 0.4], [1, 1]]),
    ]
    failed = deepcopy(job)
    failed["load_steps"][1]["curve"] = [[0, 0.1], [0.5, 0.2], [1, -200]]
    return (("recovered", job, True), ("rejected", failed, False))


def events_from_log(log):
    events = []
    for line in log.splitlines():
        if line.startswith("{"):
            record = json.loads(line)
            if record.get("event") in ("increment_accepted", "increment_rejected"):
                events.append(record)
    return events


def verify(events, recovered):
    expected = ["increment_accepted", "increment_rejected",
                "increment_accepted" if recovered else "increment_rejected"]
    assert [e["event"] for e in events] == expected, events
    assert [e["step"] for e in events] == [1, 2, 2]
    assert all(e["steps"] == 2 for e in events)
    assert [e["accepted_increments"] for e in events] == [1, 1, 2 if recovered else 1]
    assert [e["accepted_load_factor"] for e in events] == [0.1, 0.1, 1 if recovered else 0.1]
    rejected = [e for e in events if e["event"] == "increment_rejected"]
    assert all(e["trial_load_factor"] != e["accepted_load_factor"] for e in rejected)
    assert [e["reason"] for e in rejected] == (["iteration_limit"] if recovered else ["geometry", "geometry"])
    assert all(e["message"] for e in rejected)


def cli(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    for name, job, recovered in cases():
        source = write(output / f"{name}.job.json", job)
        snapshot = output / f"{name}.chk.json"
        run(executable, output, name, [source, output / f"{name}.json", "--checkpoint", snapshot],
            None if recovered else "Prescribed increment inverted an element")
        events = events_from_log((output / f"{name}.log").read_text())
        verify(events, recovered)
        saved = json.loads(snapshot.read_text())
        assert saved["accepted_increments"] == events[-1]["accepted_increments"]
        assert saved["load_factor"] == events[-1]["accepted_load_factor"]
        write(output / f"{name}.events.json", events, indent=2)
    print("PASS CLI rejected attempts preserve the prior committed load")


def gui(executable, output):
    import FreeCAD as App
    import FreeCADGui as Gui
    import Fem
    import ObjectsFem
    from PySide import QtCore

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
    from mfem_freecad import gui as addon_gui
    from mfem_freecad.model import make_solver

    class Probe(addon_gui.SolverPanel):
        def __init__(self, solver):
            super().__init__(solver)
            self.observed = []

        def progress_event(self, event):
            before = (self.progress.value(), self.accepted_load_label.text())
            super().progress_event(event)
            if isinstance(event, dict) and event.get("event") in ("increment_accepted", "increment_rejected"):
                after = (self.progress.value(), self.accepted_load_label.text())
                self.observed.append(dict(event=event, before=before, after=after))

    export = addon_gui.export_job
    try:
        for name, job, recovered in cases():
            directory = output / name
            directory.mkdir(parents=True, exist_ok=True)
            doc = App.newDocument(f"IncrementProgress_{name}")
            try:
                analysis = ObjectsFem.makeAnalysis(doc)
                mesh = doc.addObject("Fem::FemMeshObject", "Volume")
                fm = Fem.FemMesh()
                ids = list(range(1, len(job["nodes"]) + 1))
                for node, xyz in zip(ids, job["nodes"], strict=True):
                    fm.addNode(*xyz, node)
                for element in job["elements"]:
                    fm.addVolume([i + 1 for i in element])
                mesh.FemMesh = fm
                analysis.addObject(mesh)
                solver = make_solver(doc, analysis, mesh)
                solver.Device, solver.Executable, solver.OutputDirectory = "cpu", str(executable), str(directory)
                doc.recompute()
                # The advanced controls are CLI settings. Run the same input through the real panel process.
                addon_gui.export_job = lambda _: (deepcopy(job), ids)
                panel = Probe(solver)
                panel.auto_results.setChecked(False)
                Gui.Control.showDialog(panel)
                try:
                    panel.run.click()
                    assert panel.process is not None, panel.log.toPlainText()
                    loop = QtCore.QEventLoop()
                    timer = QtCore.QTimer()
                    timer.setSingleShot(True)
                    timer.timeout.connect(loop.quit)
                    panel.process.finished.connect(loop.quit)
                    if panel.process.state() != panel.process.ProcessState.NotRunning:
                        timer.start(60000)
                        loop.exec()
                    timer.stop()
                    (directory / "panel.log").write_text(panel.log.toPlainText())
                    verify([entry["event"] for entry in panel.observed], recovered)
                    for entry in panel.observed:
                        event = entry["event"]
                        if event["event"] == "increment_rejected":
                            assert entry["before"] == entry["after"] == (50, "Accepted load factor 0.1")
                        else:
                            assert entry["after"][0] == 50 * event["accepted_increments"]
                    assert panel.progress.value() == (100 if recovered else 50)
                    assert hasattr(panel, "result_object") == recovered
                    assert "Increment 2 rejected" in panel.log.toPlainText()
                    write(directory / "observed.json", panel.observed, indent=2)
                finally:
                    Gui.Control.closeDialog()
            finally:
                App.closeDocument(doc.Name)
    finally:
        addon_gui.export_job = export
        sys.path.pop(0)
    print("PASS FreeCAD shows rejection and advances only on committed increments")


if __name__ == "__main__":
    cli(*(Path(arg).resolve() for arg in sys.argv[1:]))
