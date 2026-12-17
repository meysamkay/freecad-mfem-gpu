# SPDX-License-Identifier: MIT
"""Shared run files and result checks for FEM Run Solver and MFEM Job Control."""
import json
import os
from pathlib import Path
import uuid

import FreeCAD as App

from .bridge import analysis_for, export_job, import_result
from .model import prop
from .package_runtime import solid_executable


def working_directory(solver, framework_directory=None):
    """Honor explicit locations, then the FEM temporary/beside/custom preference."""
    custom = getattr(solver, "WorkingDirectory", "") or solver.OutputDirectory
    if not custom and not framework_directory:
        from femsolver import run

        framework_directory = run.getMachine(solver).directory
    return Path(custom or framework_directory).expanduser().resolve()


def _replace_results(solver, analysis):
    """Apply the FEM rerun preference only to unshared results owned by this solver."""
    prefs = App.ParamGet("User parameter:BaseApp/Preferences/Mod/Fem/General")
    if prefs.GetBool("KeepResultsOnReRun", False):
        return
    doc = solver.Document
    for old in list(solver.Results):
        if (old not in analysis.Group or not hasattr(old, "SolverDiagnostics")
                or any(owner not in (solver, analysis) for owner in old.InList)):
            continue
        mesh = old.Mesh
        if mesh and any(owner not in (old, analysis) for owner in mesh.InList):
            continue
        doc.removeObject(old.Name)
        if mesh and getattr(getattr(mesh, "Proxy", None), "Type", None) == "Fem::MeshResult":
            doc.removeObject(mesh.Name)


class Run:
    """Snapshot a job on the document thread. Only file/process work can run elsewhere."""

    def __init__(self, solver, job, ids, framework_directory=None):
        self.solver = solver
        self.document = solver.Document
        self.document_name = self.document.Name
        self.solver_name = solver.Name
        self.mesh = solver.Mesh
        self.analysis = analysis_for(solver)
        self.job, self.ids = job, ids
        self.override = solver.Executable
        self.directory = working_directory(solver, framework_directory) / ("run-" + uuid.uuid4().hex[:12])
        self.input = self.directory / "job.json"
        self.output = self.directory / "result.json"
        self.log = self.directory / "solver.log"

    def prepare(self):
        self.executable = solid_executable(self.job["device"], self.override)
        if not self.executable.is_file() or not os.access(self.executable, os.X_OK):
            raise ValueError(
                f"Cannot run {self.executable}. Choose an executable under Advanced or "
                f"install the {self.job['device'].upper()} solver."
            )
        self.directory.mkdir(parents=True)
        self.input.write_text(json.dumps(self.job, allow_nan=False), encoding="utf-8")

    def read_result(self, code):
        if not self.output.is_file():
            raise ValueError(f"Solver exited {code} without a result. Check {self.log}.")
        try:
            result = json.loads(self.output.read_text(encoding="utf-8"))
        except (UnicodeError, json.JSONDecodeError) as error:
            raise ValueError(f"The solver wrote an unreadable result. Check {self.log}.") from error
        if not isinstance(result, dict):
            raise ValueError("Expected a JSON result object.")
        if code != 0 or result.get("status") != "converged":
            raise ValueError(result.get("error", f"Solver did not converge (exit code {code})."))
        if (result.get("schema_version") != self.job["schema_version"]
                or result.get("device") != self.job["device"]
                or result.get("nodes") != len(self.job["nodes"])
                or result.get("elements") != len(self.job["elements"])):
            raise ValueError("Solver output does not match the requested schema, backend or mesh size.")
        return result

    def accept(self, result, exporter=export_job):
        doc, solver = self.document, self.solver
        if (App.listDocuments().get(self.document_name) is not doc
                or doc.getObject(self.solver_name) is not solver):
            raise ValueError("The document was closed or its solver removed.")
        doc.recompute()
        current, ids = exporter(solver)
        if (solver.Mesh is not self.mesh or analysis_for(solver) is not self.analysis
                or ids != self.ids or current != self.job):
            raise ValueError("The model or solver settings changed during the solve. Run again.")
        doc.openTransaction("Import MFEM result")
        try:
            accepted = import_result(solver, result, self.ids)
            if "LastResultObject" not in solver.PropertiesList:
                prop(solver, "Link", "LastResultObject", None, "Results")
                solver.setEditorMode("LastResultObject", 1)
            solver.LastResultObject = accepted
            solver.LastResult = str(self.output)
            if "Results" in solver.PropertiesList:
                _replace_results(solver, self.analysis)
                solver.Results = [*solver.Results, accepted]
            doc.recompute()
        except Exception:
            doc.abortTransaction()
            raise
        doc.commitTransaction()
        return accepted
