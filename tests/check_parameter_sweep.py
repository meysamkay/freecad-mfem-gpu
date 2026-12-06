# SPDX-License-Identifier: MIT
"""Check the forming sweep against the strip solution and repeat it in live FreeCAD."""

import argparse
from copy import deepcopy
from itertools import product
import json
import math
import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]


def check_headless(executable, base_job, output):
    sweep = {
        "schema": "mfem_parameter_sweep_v1",
        "base_job": json.loads(base_job.read_text(encoding="utf-8")),
        "vary": {"imposed_curvature_per_mm": [.001, .005, -.005], "width_mm": [2, 4]},
    }
    command = [sys.executable, "-m", "mfem_freecad.parameter_sweep", str(executable)]
    env = {**os.environ, "PYTHONPATH": str(ROOT / "addon"), "PYTHONDONTWRITEBYTECODE": "1"}

    def launch(name, job):
        path = output / f"{name}.json"
        path.write_text(json.dumps(job, indent=2) + "\n", encoding="utf-8")
        return subprocess.run([*command, str(path)], env=env, capture_output=True, text=True)

    first = launch("sweep", sweep)
    second = launch("sweep-repeat", sweep)
    assert first.returncode == second.returncode == 0, (first.stderr, second.stderr)
    assert first.stdout == second.stdout
    result = json.loads(first.stdout)
    assert result["schema"] == "mfem_parameter_sweep_result_v1"
    assert result["backend"] == "cpu" and result["analysis"] == "forming"
    assert result["case_count"] == len(result["cases"]) == 6
    young = sweep["base_job"]["material"]["young_MPa"]
    yield_stress = sweep["base_job"]["material"]["yield_MPa"]

    for index, (case, (width, curvature)) in enumerate(
            zip(result["cases"], product([2, 4], [.001, .005, -.005])), 1):
        assert case["id"] == f"case-{index:03d}"
        assert case["parameters"] == {"width_mm": width, "imposed_curvature_per_mm": curvature}
        # Independent rectangular 2 mm strip reference, with elastic-perfectly plastic stress.
        ei = young * width * 2**3 / 12
        elastic_radius = yield_stress / (young * abs(curvature))
        if elastic_radius >= 1:
            expected_moment, tolerance = ei * curvature, 1e-12
        else:
            expected_moment = (math.copysign(1, curvature) * width * yield_stress
                               * (1 - elastic_radius**2 / 3))
            tolerance = 1e-6
        expected_release = curvature - expected_moment / ei
        metrics = case["metrics"]
        assert abs(metrics["forming_moment_N_mm"] - expected_moment) < ei * tolerance
        error = abs(metrics["released_curvature_per_mm"] - expected_release)
        assert error < tolerance
        print(f"{case['id']}: width {width} mm, imposed {curvature:g} 1/mm, "
              f"moment {metrics['forming_moment_N_mm']:.9g} N mm, "
              f"released {metrics['released_curvature_per_mm']:.9g} 1/mm, error {error:.3g} 1/mm")
    for metric, limits in result["summary"].items():
        values = [case["metrics"][metric] for case in result["cases"]]
        assert limits == {"min": min(values), "max": max(values)}

    single = launch("single-axis", {**sweep, "vary": {"width_mm": [2, 4]}})
    assert single.returncode == 0, single.stderr
    assert [case["parameters"] for case in json.loads(single.stdout)["cases"]] == [
        {"width_mm": width, "imposed_curvature_per_mm": sweep["base_job"]["imposed_curvature_per_mm"]}
        for width in (2, 4)]

    invalid = deepcopy(sweep)
    invalid["vary"]["width_mm"] = [2.0, 2]
    rejected = launch("repeated-axis", invalid)
    assert rejected.returncode == 1 and not rejected.stdout and "duplicate values" in rejected.stderr
    invalid = deepcopy(sweep)
    invalid["base_job"]["target_edges_mm"][-1] += .125
    failed = launch("invalid-base", invalid)
    assert failed.returncode == 1 and not failed.stdout and "case-001" in failed.stderr
    (output / "headless.json").write_text(first.stdout, encoding="utf-8")
    print("PASS reproducible headless six-case sweep, analytical strip comparison and failure handling")


def check_gui(executable, output):
    import FreeCAD as App
    import FreeCADGui as Gui
    import runpy
    from mfem_freecad.parameter_sweep import ParameterSweepCommand, make_sweep, run_sweep_step

    sweep = json.loads((output / "sweep.json").read_text(encoding="utf-8"))
    reference = (output / "headless.json").read_text(encoding="utf-8")
    workbench = "MFEMWorkbench"
    command = "MFEM_ParameterSweep"
    previous = Gui.activeWorkbench().name()
    previous_doc = App.ActiveDocument
    doc = App.newDocument("FormingSweepQualification")
    setup = output / "SweepSetup.FCStd"
    saved = output / "SweepResults.FCStd"
    try:
        if workbench not in Gui.listWorkbenches():
            runpy.run_path(str(ROOT / "addon" / "InitGui.py"))
        Gui.activateWorkbench(workbench)
        if command not in Gui.listCommands():
            Gui.addCommand(command, ParameterSweepCommand())
            print("Registered the new command in the already initialized live workbench session")
        name = make_sweep(doc, sweep, executable).Name
        doc.saveAs(str(setup))
        App.closeDocument(doc.Name)
        doc = None
        doc = App.openDocument(str(setup))
        step = doc.getObject(name)
        assert json.loads(step.SweepJSON) == sweep and Path(step.SweepExecutable) == executable
        assert not step.SweepResultJSON
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(step)
        Gui.runCommand(command)
        assert step.SweepResultJSON == reference and "6 CPU cases" in step.SweepSummary
        doc.saveAs(str(saved))
        App.closeDocument(doc.Name)
        doc = None
        doc = App.openDocument(str(saved))
        step = doc.getObject(name)
        assert step.SweepResultJSON == reference
        original = step.SweepJSON
        step.SweepJSON = (output / "invalid-base.json").read_text(encoding="utf-8")
        try:
            run_sweep_step(step)
        except RuntimeError as error:
            assert "case-001" in str(error)
        else:
            raise AssertionError("Invalid FreeCAD sweep did not fail")
        assert step.SweepResultJSON == reference
        step.SweepJSON = original
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(step)
        Gui.runCommand(command)
        assert step.SweepResultJSON == reference and "6 CPU cases" in step.SweepSummary
        doc.save()
        (output / "freecad.json").write_text(step.SweepResultJSON, encoding="utf-8")
        print(f"PASS FreeCAD {'.'.join(App.Version()[:3])} save/reopen and rerun, byte-identical report")
    finally:
        if doc is not None:
            App.closeDocument(doc.Name)
        if previous_doc is not None:
            App.setActiveDocument(previous_doc.Name)
        Gui.activateWorkbench(previous)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("executable", "base_job", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    check_headless(args.executable.resolve(), args.base_job.resolve(), args.output.resolve())
