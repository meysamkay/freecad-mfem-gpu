"""Check nonlinear Tet10 increment settings through the Qt solver panel."""

import json
from pathlib import Path
import sys

import FreeCAD as App
from PySide import QtWidgets

from check_nonlinear_mode_panel import check as check_analysis_mode
from mfem_freecad.gui import SolverPanel


def check(output):
    check_analysis_mode(output)
    doc = App.openDocument(str(output / "AnalysisMode.FCStd"))
    panel = None
    # Exercise a bound below typical spin-box precision that FCStd can store exactly.
    bounds = {"min_increment": 1.23456789e-8, "max_increment": 0.375, "growth_factor": 1.75}
    try:
        solver = doc.SolverMFEM
        panel = SolverPanel(solver)
        assert not panel.nonlinear_controls.isHidden()
        assert not panel.adaptive_increments.isChecked()
        assert not panel.min_increment.isEnabled()
        assert panel.max_cutbacks.isEnabled()
        panel.adaptive_increments.click()
        assert all(field.isEnabled() for field in (
            panel.min_increment, panel.max_increment, panel.increment_growth
        ))

        def reject(message):
            for button in (panel.check, panel.run):
                panel.log.clear()
                button.click()
                assert message in panel.log.toPlainText(), panel.log.toPlainText()
                assert panel.process is None and not panel.running
                assert not (output / "runs").exists()

        bounds_error = "0 < minimum increment ≤ maximum increment ≤ 1"
        panel.min_increment.setText("0")
        reject(bounds_error)
        panel.min_increment.setText("0.5")
        panel.max_increment.setText("0.25")
        reject(bounds_error)
        panel.max_increment.setText("1.01")
        assert not panel.max_increment.hasAcceptableInput()
        reject(bounds_error)
        panel.min_increment.setText(str(bounds["min_increment"]))
        panel.max_increment.setText(str(bounds["max_increment"]))

        for value in ("0.99", "1e309"):
            panel.increment_growth.setText(value)
            assert not panel.increment_growth.hasAcceptableInput()
            reject("Increment growth factor must be a finite number of at least 1.")
        panel.increment_growth.setText(str(bounds["growth_factor"]))
        for value in ("-1", "1.5", "2147483648"):
            panel.max_cutbacks.setText(value)
            assert not panel.max_cutbacks.hasAcceptableInput()
            reject("Maximum cutbacks must be a whole number from 0 to 2147483647.")

        panel.max_cutbacks.setText("4")
        panel.record_accepted_subincrements.click()
        panel.check.click()
        assert "Model check passed" in panel.log.toPlainText(), panel.log.toPlainText()
        expected, _ = panel.checked_job()
        settings = expected["solver"]
        assert settings["adaptive"] == bounds
        assert settings["max_cutbacks"] == 4 and settings["record_accepted_subincrements"] is True

        # Exercise the panel's job-file path with a no-op process.
        panel.exe.setText("/bin/true")
        panel.run.click()
        assert panel.process is not None, panel.log.toPlainText()
        if panel.running:
            assert panel.process.waitForFinished(5000)
        assert not panel.running and panel.process.exitCode() == 0
        job_path = panel.directory / "job.json"
        assert json.loads(job_path.read_text()) == expected

        path = output / "NonlinearControls.FCStd"
        doc.saveAs(str(path))
        panel.form.close()
        panel = None
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(path))
        panel = SolverPanel(doc.SolverMFEM)
        assert panel.adaptive_increments.isChecked()
        assert float(panel.min_increment.text()) == bounds["min_increment"]
        assert float(panel.max_increment.text()) == bounds["max_increment"]
        assert float(panel.increment_growth.text()) == bounds["growth_factor"]
        assert panel.max_cutbacks.text() == "4" and panel.record_accepted_subincrements.isChecked()
        assert panel.checked_job()[0] == expected

        panel.adaptive_increments.click()
        assert not panel.min_increment.isEnabled()
        settings = panel.checked_job()[0]["solver"]
        assert "adaptive" not in settings
        assert settings["max_cutbacks"] == 4 and settings["record_accepted_subincrements"] is True
        panel.analysis_mode.setCurrentText("Default")
        assert panel.nonlinear_controls.isHidden()
        settings = panel.checked_job()[0]["solver"]
        assert not {"adaptive", "max_cutbacks", "record_accepted_subincrements"} & settings.keys()
        print(f"PASS nonlinear increment ranges, pre-launch diagnostics, job.json and FCStd round trip: {job_path}",
              flush=True)
    finally:
        if panel is not None:
            panel.form.close()
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    check(Path(sys.argv[1]).resolve())
