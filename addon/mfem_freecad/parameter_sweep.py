# SPDX-License-Identifier: MIT
"""Ordered forming parameter sweeps for headless runs and FreeCAD."""

import argparse
from itertools import product
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


PARAMETERS = ("width_mm", "imposed_curvature_per_mm")


def encode(value):
    return json.dumps(value, indent=2, allow_nan=False) + "\n"


def _number(value, name):
    if type(value) in (int, float):
        try:
            if math.isfinite(value):
                return value
        except OverflowError:
            pass
    raise ValueError(f"{name} must be a finite number.")


def _parameter(name, value):
    value = _number(value, name)
    if name == "width_mm" and value <= 0:
        raise ValueError("Sweep width_mm must be positive.")
    return value


def _inputs(sweep):
    if not isinstance(sweep, dict) or sweep.get("schema") != "mfem_parameter_sweep_v1":
        raise ValueError("Expected a version 1 MFEM parameter sweep.")
    base = sweep.get("base_job")
    if (not isinstance(base, dict) or base.get("schema") != "mfem_forming_fatigue_v1"
            or base.get("analysis") != "forming" or base.get("backend", "cpu") != "cpu"):
        raise ValueError("Parameter sweeps require a CPU forming base job.")
    vary = sweep.get("vary")
    if not isinstance(vary, dict) or not vary or set(vary).difference(PARAMETERS):
        raise ValueError("Vary width_mm or imposed_curvature_per_mm, or both.")
    axes = []
    for name in PARAMETERS:
        baseline = _parameter(name, base.get(name))
        values = vary.get(name, [baseline])
        if not isinstance(values, list) or not values:
            raise ValueError(f"Sweep axis {name} requires a nonempty list.")
        values = [_parameter(name, value) for value in values]
        if len(set(values)) != len(values):
            raise ValueError(f"Sweep axis {name} contains duplicate values.")
        axes.append(values)
    return base, axes


def _metrics(result):
    if (result.get("schema") != "mfem_forming_fatigue_result_v1"
            or result.get("analysis") != "forming" or result.get("backend") != "cpu"):
        raise ValueError("Unexpected CPU forming result metadata.")
    formed, transferred, released = result["stages"]
    if [stage["stage"] for stage in (formed, transferred, released)] != [
            "formed", "transferred", "released"]:
        raise ValueError("Unexpected forming stage sequence.")
    return {
        "forming_moment_N_mm": _number(formed["moment_N_mm"], "Forming moment"),
        "released_curvature_per_mm": _number(released["curvature_per_mm"], "Released curvature"),
    }


def run_sweep(sweep, executable):
    """Run every case and return an ordered result table with metric ranges."""
    base, axes = _inputs(sweep)
    executable = Path(executable).expanduser().resolve()
    if not executable.is_file():
        raise ValueError(f"Select the mfem-forming-fatigue executable. Missing {executable}")
    cases = []
    with TemporaryDirectory(prefix="mfem-sweep-") as directory:
        for index, values in enumerate(product(*axes), 1):
            case_id = f"case-{index:03d}"
            params = dict(zip(PARAMETERS, values))
            job = Path(directory) / f"{case_id}.job.json"
            output = Path(directory) / f"{case_id}.result.json"
            job.write_text(encode({**base, **params}), encoding="utf-8")
            try:
                run = subprocess.run([str(executable), str(job), str(output)],
                                     capture_output=True, text=True)
                if run.returncode:
                    raise RuntimeError(run.stderr.strip() or f"Solver exited with status {run.returncode}.")
                response = _metrics(json.loads(output.read_text(encoding="utf-8")))
            except (OSError, AttributeError, KeyError, TypeError, ValueError, RuntimeError) as error:
                raise RuntimeError(f"Sweep {case_id} failed. {error}") from error
            cases.append({"id": case_id, "parameters": params, "metrics": response})

    summary = {}
    for name in cases[0]["metrics"]:
        values = [case["metrics"][name] for case in cases]
        summary[name] = {"min": min(values), "max": max(values)}
    return {"schema": "mfem_parameter_sweep_result_v1", "analysis": "forming", "backend": "cpu",
            "case_count": len(cases), "cases": cases, "summary": summary}


def make_sweep(doc, sweep, executable=None):
    from .model import prop
    from .package_runtime import default_executable

    _inputs(sweep)
    content = encode(sweep)
    if executable is None:
        executable = default_executable("mfem-forming-fatigue", "cpu")
    step = doc.addObject("App::FeaturePython", "MFEMParameterSweep")
    step.Label = "MFEM forming parameter sweep"
    prop(step, "String", "SweepJSON", content, "Setup")
    prop(step, "File", "SweepExecutable", str(Path(executable).expanduser().resolve()), "Setup")
    for name in ("SweepResultJSON", "SweepSummary"):
        prop(step, "String", name, "", "Results")
        step.setEditorMode(name, 1)
    doc.recompute()
    return step


def run_sweep_step(step):
    result = run_sweep(json.loads(step.SweepJSON), step.SweepExecutable)
    bounds = result["summary"]["released_curvature_per_mm"]
    doc = step.Document
    doc.openTransaction("Store MFEM parameter sweep results")
    try:
        step.SweepResultJSON = encode(result)
        step.SweepSummary = (f"{result['case_count']} CPU cases, released curvature "
                             f"{bounds['min']:.6g} to {bounds['max']:.6g} 1/mm")
        doc.recompute()
        doc.commitTransaction()
    except Exception:
        doc.abortTransaction()
        raise
    return result


class ParameterSweepCommand:
    def GetResources(self):
        return dict(MenuText="Forming parameter sweep",
                    ToolTip="Import a forming sweep JSON file or run the selected sweep")

    def IsActive(self):
        import FreeCAD as App
        return App.ActiveDocument is not None

    def Activated(self):
        import FreeCAD as App
        import FreeCADGui as Gui
        from PySide import QtWidgets

        try:
            selection = Gui.Selection.getSelection()
            if len(selection) == 1 and hasattr(selection[0], "SweepExecutable"):
                run_sweep_step(selection[0])
                return
            path, _ = QtWidgets.QFileDialog.getOpenFileName(
                None, "Import MFEM forming parameter sweep", "", "JSON (*.json)")
            if path:
                step = make_sweep(App.ActiveDocument, json.loads(Path(path).read_text(encoding="utf-8")))
                Gui.Selection.clearSelection()
                Gui.Selection.addSelection(step)
        except (OSError, ValueError, RuntimeError) as error:
            App.Console.PrintError(f"MFEM parameter sweep. {error}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("sweep", type=Path)
    args = parser.parse_args()
    try:
        sweep = json.loads(args.sweep.read_text(encoding="utf-8"))
        print(encode(run_sweep(sweep, args.executable)), end="")
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, f"MFEM parameter sweep. {error}\n")


if __name__ == "__main__":
    main()
