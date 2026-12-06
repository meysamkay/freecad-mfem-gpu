# SPDX-License-Identifier: MIT
"""Persistent FreeCAD setup for the forming and fatigue reference executable."""

import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from .model import prop
from .package_runtime import default_executable


def make_step(doc, job, executable=None):
    if (not isinstance(job, dict) or job.get("schema") != "mfem_forming_fatigue_v1"
            or job.get("analysis") not in ("forming", "fatigue")):
        raise ValueError("Expected a version 1 MFEM forming or fatigue job.")
    content = json.dumps(job, allow_nan=False)
    if executable is None:
        mode = "cuda" if job.get("backend") == "cuda" else "cpu"
        executable = default_executable("mfem-forming-fatigue", mode)
    step = doc.addObject("App::FeaturePython", "MFEMFormingFatigue")
    step.Label = f"MFEM {job['analysis']}"
    prop(step, "String", "JobJSON", content, "Setup")
    prop(step, "File", "WorkflowExecutable", str(Path(executable).resolve()), "Setup")
    for name in ("ResultBackend", "ResultSummary", "ResultJSON"):
        prop(step, "String", name, "", "Results")
        step.setEditorMode(name, 1)
    doc.recompute()
    return step


def solve_step(step):
    executable = Path(step.WorkflowExecutable).expanduser().resolve()
    if not executable.is_file():
        raise ValueError(f"Select the mfem-forming-fatigue executable. Missing {executable}")
    job = json.loads(step.JobJSON)
    with TemporaryDirectory(prefix="mfem-forming-fatigue-") as output:
        job_path = Path(output) / "job.json"
        result_path = Path(output) / "result.json"
        job_path.write_text(step.JobJSON, encoding="utf8")
        run = subprocess.run([str(executable), str(job_path), str(result_path)],
                             capture_output=True, text=True)
        if run.returncode:
            raise RuntimeError(run.stderr.strip() or f"Solver exited with status {run.returncode}.")
        content = result_path.read_text(encoding="utf8")
    result = json.loads(content)
    if (result.get("schema") != "mfem_forming_fatigue_result_v1"
            or result.get("backend") != job.get("backend", "cpu")
            or result.get("analysis") != job["analysis"]):
        raise ValueError("Unexpected forming or fatigue result metadata.")
    if result["analysis"] == "forming":
        curvature = result["stages"][-1]["curvature_per_mm"]
        summary = f"Released curvature {curvature:.9g} 1/mm"
    else:
        summary = f"Miner damage {result['total_damage']:.9g}"

    doc = step.Document
    doc.openTransaction("Import MFEM forming or fatigue history")
    try:
        step.ResultJSON = content
        step.ResultBackend = result["backend"]
        step.ResultSummary = summary
        doc.recompute()
        doc.commitTransaction()
    except Exception:
        doc.abortTransaction()
        raise
    return result


class FormingFatigueCommand:
    def GetResources(self):
        return dict(MenuText="Forming and fatigue",
                    ToolTip="Import a forming or fatigue JSON job, or run the selected step")

    def IsActive(self):
        import FreeCAD as App
        return App.ActiveDocument is not None

    def Activated(self):
        import FreeCAD as App
        import FreeCADGui as Gui
        from PySide import QtWidgets

        try:
            selection = Gui.Selection.getSelection()
            if len(selection) == 1 and hasattr(selection[0], "WorkflowExecutable"):
                solve_step(selection[0])
                return
            path, _ = QtWidgets.QFileDialog.getOpenFileName(
                None, "Import MFEM forming or fatigue job", "", "JSON (*.json)")
            if path:
                job = json.loads(Path(path).read_text(encoding="utf8"))
                step = make_step(App.ActiveDocument, job)
                Gui.Selection.clearSelection()
                Gui.Selection.addSelection(step)
        except Exception as exc:
            App.Console.PrintError(f"MFEM forming/fatigue: {exc}\n")
