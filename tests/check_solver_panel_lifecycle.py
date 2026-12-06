"""Native FreeCAD panel regression with a gated, real CPU solver process."""

import json
import shlex
from pathlib import Path
import sys

import FreeCAD as App
from PySide import QtCore

from mfem_freecad.example import create
from mfem_freecad.gui import SolverPanel


def check(executable, output):
    def script(name, text):
        path = output / name
        path.write_text(text)
        path.chmod(0o700)
        return str(path)

    gated = script("gated-solver", f"""#!/usr/bin/env bash
set -e
{shlex.quote(str(executable))} "$@"
touch "$2.ready"
while [[ ! -f "$2.release" ]]; do sleep .02; done
""")
    malformed = script("malformed-solver", "#!/bin/sh\nprintf 'invalid JSON\\n' > \"$2\"\n")
    broken = script("missing-interpreter", "#!/no/such/interpreter\n")

    def wait_for(predicate):
        loop = QtCore.QEventLoop()
        timer = QtCore.QTimer()
        timer.timeout.connect(lambda: loop.quit() if predicate() else None)
        if not predicate():
            timer.start(10)
            QtCore.QTimer.singleShot(5000, loop.quit)
            loop.exec()
            timer.stop()
        assert predicate(), panel.log.toPlainText()

    def start(path):
        panel.exe.setText(str(path))
        panel.run.click()

    def complete():
        wait_for(lambda: not panel.running)

    def hold():
        start(gated)
        wait_for(lambda: panel.output.with_suffix(".json.ready").is_file())
        assert panel.running
        assert json.loads(panel.output.read_text())["status"] == "converged"
        return panel.output

    def release(path):
        path.with_suffix(".json.release").touch()
        complete()

    def verify_prior(message):
        assert message in panel.log.toPlainText(), panel.log.toPlainText()
        assert solver.LastResult == prior_path
        assert solver.LastResultObject is prior_obj and panel.result_button.isEnabled()
        assert set(o.Name for o in doc.Objects) == prior_names

    solver = create()
    doc = solver.Document
    solver.OutputDirectory = str(output / "runs")
    panel = SolverPanel(solver)
    panel.auto_results.setChecked(False)
    start(executable)
    complete()
    prior_path, prior_obj = solver.LastResult, solver.LastResultObject
    prior_names = {o.Name for o in doc.Objects}
    assert prior_path and prior_obj and panel.progress.value() == 100

    held = hold()
    old_process = panel.process
    panel.start()
    assert panel.process is old_process and panel.output == held
    panel.cancel.click()
    complete()
    verify_prior("Cancelled. No result imported.")
    assert panel.run.isEnabled()
    (output / "cancelled.log").write_text(panel.log.toPlainText())

    start(broken)
    complete()
    verify_prior("Process error:")
    start(malformed)
    complete()
    verify_prior("Result not imported:")

    held = hold()
    solver.LoadSteps += 1
    release(held)
    verify_prior("changed during the solve")
    (output / "edited.log").write_text(panel.log.toPlainText())

    # A retry uses a fresh run and may replace the accepted-result link.
    panel.steps.setValue(solver.LoadSteps)
    start(executable)
    complete()
    assert panel.progress.value() == 100
    assert solver.LastResult != prior_path and solver.LastResultObject is not prior_obj
    saved = output / "Accepted.FCStd"
    doc.saveAs(str(saved))

    held = hold()
    doc_name = doc.Name
    App.closeDocument(doc_name)
    replacement = create()
    assert replacement.Document.Name == doc_name and replacement.Name == panel.solver_name
    release(held)
    assert "document was closed" in panel.log.toPlainText(), panel.log.toPlainText()
    assert not replacement.LastResult and not hasattr(replacement, "LastResultObject")
    (output / "closed.log").write_text(panel.log.toPlainText())
    panel.form.deleteLater()
    App.closeDocument(replacement.Document.Name)

    reopened = App.openDocument(str(saved))
    restored = reopened.SolverMFEM
    panel = SolverPanel(restored)
    assert panel.result_button.isEnabled() and restored.LastResultObject
    restored_path = restored.LastResult
    held = hold()
    try:
        panel.form.deleteLater()
        QtCore.QCoreApplication.sendPostedEvents(panel.form, QtCore.QEvent.DeferredDelete)
        assert not panel.form_alive
    finally:
        release(held)
    assert not panel.form_alive and restored.LastResult == restored_path
    App.closeDocument(reopened.Name)
    print("PASS FreeCAD panel cancellation, failed launch, malformed output, edit/close, retry and accepted result",
          flush=True)


if __name__ == "__main__":
    check(*(Path(arg).resolve() for arg in sys.argv[1:]))
