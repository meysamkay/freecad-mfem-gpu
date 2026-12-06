# SPDX-License-Identifier: MIT
"""Qualify the CPU script and the selected-step command in live FreeCAD."""

import argparse
import json
import math
from pathlib import Path
import subprocess


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def run(executable, output, name, analysis, **inputs):
    job = {"schema": "mfem_forming_fatigue_v1", "analysis": analysis, **inputs}
    job_path = output / f"{name}.job.json"
    result_path = output / f"{name}.result.json"
    job_path.write_text(json.dumps(job, indent=2) + "\n", encoding="utf8")
    subprocess.run([str(executable), str(job_path), str(result_path)], check=True)
    result = read(result_path)
    assert result["schema"] == "mfem_forming_fatigue_result_v1"
    assert result["analysis"] == analysis and result["backend"] == inputs.get("backend", "cpu")
    return result


def check_script(executable, output):
    errors = []
    for n in (8, 16, 32, 64):
        m = 3 * n // 2 + 1
        result = run(executable, output, f"forming-{n}", "forming",
                     material={"young_MPa": 210000, "yield_MPa": 350},
                     width_mm=3, imposed_curvature_per_mm=0.005,
                     source_edges_mm=[-1 + 2 * i / n for i in range(n + 1)],
                     target_edges_mm=[-1 + 2 * (i / m) ** 1.2 for i in range(m + 1)])
        formed, transferred, released = result["stages"]
        assert [row["stage"] for row in result["stages"]] == ["formed", "transferred", "released"]
        assert len(result["formed_state"]["layers"]) == n
        assert len(result["transferred_state"]["layers"]) == m
        for key in ("plastic_integral_mm", "plastic_first_moment_mm2"):
            assert abs(formed[key] - transferred[key]) < 1e-14
        for key in ("force_N", "moment_N_mm"):
            assert abs(formed[key] - transferred[key]) < 1e-10
            assert abs(released[key]) < 1e-10
        assert formed["moment_N_mm"] > 0
        # Integrate the elastic-perfectly plastic stress over the symmetric section.
        elastic_radius = 350 / (210000 * 0.005)
        reference = 0.005 - 350 / 210000 * (3 - elastic_radius**2) / 2
        errors.append(abs(released["curvature_per_mm"] - reference))
        print(f"forming {n}/{m} layers: retained {released['curvature_per_mm']:.10g} 1/mm, "
              f"error {errors[-1]:.3g} 1/mm, released force {released['force_N']:.3g} N, "
              f"moment {released['moment_N_mm']:.3g} N mm")
    assert all(a > b for a, b in zip(errors, errors[1:])) and errors[-1] < 1e-6

    material = {"young_MPa": 202000, "strength_MPa": 948, "ductility": 0.26, "b": -0.092, "c": -0.445}
    scale = 2 ** -12
    result = run(executable, output, "fatigue-rainflow", "fatigue", material=material,
                 strain_history=[scale * i for i in [-2, 1, -3, 5, -1, 3, -4, 4, -2]])
    tally = sorted((row["strain_range"] / scale, row["mean_strain"] / scale, row["count"])
                   for row in result["cycles"])
    assert tally == [(3, -.5, .5), (4, -1, .5), (4, 1, 1), (6, 1, .5),
                     (8, 0, .5), (8, 1, .5), (9, .5, .5)]
    print("rainflow: exact ASTM E1049 tally of 7 events, 4 equivalent cycles")

    examples = [(0.0024, 189.9, 2.135e7), (0.0024, 239.1, 8.012e6), (0.0055, 321.1, 1.614e5)]
    result = run(executable, output, "fatigue-swt", "fatigue", material=material, correction="swt",
                 cycles=[{"strain_range": strain, "maximum_stress_MPa": stress, "count": 1}
                         for strain, stress, _ in examples])
    assert len(result["cycles"]) == len(examples)
    damage, max_error = 0, 0
    for row, (strain, stress, reference_reversals) in zip(result["cycles"], examples):
        assert (row["strain_range"], row["maximum_stress_MPa"]) == (strain, stress)
        life = row["cycles_to_failure"]
        max_error = max(max_error, abs(2 * life / reference_reversals - 1))
        assert abs(row["damage"] - 1 / life) < 1e-15
        damage += row["damage"]
        assert abs(row["cumulative_damage"] - damage) < 1e-15
    assert max_error < 0.005
    assert abs(result["total_damage"] - damage) < 1e-15 and abs(damage / 1.273e-5 - 1) < .005
    print(f"fatigue SAE 1045 SWT: Miner damage {damage:.10g}, max life error {max_error:.3%}")
    print("PASS CPU forming and fatigue script histories")


FORMING_CASES = tuple(f"forming-{n}" for n in (8, 16, 32, 64))
FATIGUE_CASES = ("fatigue-rainflow", "fatigue-swt")


def check_cuda(executable, output, reference_dir):
    assert output != reference_dir, "Write CUDA histories separately from the saved CPU references"
    for case in (*FORMING_CASES, *FATIGUE_CASES):
        job = read(reference_dir / f"{case}.job.json")
        cpu = read(reference_dir / f"{case}.result.json")
        assert cpu["backend"] == "cpu"
        analysis = job.pop("analysis")
        job.pop("schema")
        layers = analysis == "forming"
        cuda = run(executable, output, case, analysis, backend="cuda", **job)
        count = len(cpu["formed_state"]["layers"] if layers else cpu["cycles"])
        assert count > 0
        assert cuda["cuda"] == {"kernel_launches": 1, "processed_items": count, "device_storage": True}
        errors = {}

        def compare(name, got, expected, absolute=0.0, relative=0.0):
            assert math.isclose(got, expected, abs_tol=absolute, rel_tol=relative), (case, name, got, expected)
            errors[name] = max(errors.get(name, 0.0), abs(got - expected))

        if layers:
            assert cuda["stage_backend"] == {"layer_update": "cuda", "remap": "cpu", "release": "cpu",
                                             "section_resultants_output": "cpu"}
            assert len(cuda["stages"]) == len(cpu["stages"]) == 3
            for got, expected in zip(cuda["stages"], cpu["stages"]):
                assert got["stage"] == expected["stage"]
                for field in ("axial_strain", "curvature_per_mm", "force_N", "moment_N_mm",
                              "plastic_integral_mm", "plastic_first_moment_mm2"):
                    tolerance = 1e-10 if field in ("force_N", "moment_N_mm") else 1e-12
                    compare(field, got[field], expected[field], absolute=tolerance)
            for state in ("formed_state", "transferred_state"):
                assert cuda[state]["edges_mm"] == cpu[state]["edges_mm"]
                assert len(cuda[state]["layers"]) == len(cpu[state]["layers"])
                for got, expected in zip(cuda[state]["layers"], cpu[state]["layers"]):
                    for field in ("plastic_strain", "slope_per_mm"):
                        compare(field, got[field], expected[field], absolute=1e-12)
        else:
            rainflow = case == "fatigue-rainflow"
            assert cuda["stage_backend"] == {"rainflow": "cpu" if rainflow else "unused",
                                             "cycle_life_damage": "cuda", "cumulative_damage_output": "cpu"}
            assert cuda["correction"] == cpu["correction"]
            assert len(cuda["cycles"]) == count == (7 if rainflow else 3)
            for got, expected in zip(cuda["cycles"], cpu["cycles"]):
                for field in ("strain_range", "mean_strain", "count", "maximum_stress_MPa"):
                    assert got.get(field) == expected.get(field)
                compare("cycles_to_failure", got["cycles_to_failure"], expected["cycles_to_failure"],
                        relative=1e-11)
                for field in ("damage", "cumulative_damage"):
                    compare(field, got[field], expected[field], absolute=1e-18, relative=1e-11)
            compare("total_damage", cuda["total_damage"], cpu["total_damage"],
                    absolute=1e-18, relative=1e-11)
        print(f"{case}: {cuda['stage_backend']}, {count} items in device storage, "
              f"max absolute CPU/CUDA differences {errors}")

    # A history without cycles cannot complete a positive CUDA batch.
    empty_job = read(reference_dir / "fatigue-rainflow.job.json")
    empty_job.update(backend="cuda", strain_history=[0.0, 0.0])
    empty_path = output / "fatigue-empty.job.json"
    empty_result = output / "fatigue-empty.result.json"
    empty_path.write_text(json.dumps(empty_job), encoding="utf8")
    rejected = subprocess.run([str(executable), str(empty_path), str(empty_result)],
                              capture_output=True, text=True)
    assert rejected.returncode != 0 and "nonempty batch" in rejected.stderr and not empty_result.exists()
    print("PASS native CUDA forming and fatigue histories, device work, and empty batch rejection")


def check_gui(executable, output, backend="cpu"):
    import FreeCAD as App
    import FreeCADGui as Gui
    from mfem_freecad.forming_fatigue import FormingFatigueCommand, make_step

    workbench = "MFEMWorkbench"
    load_workbench = workbench not in Gui.listWorkbenches()
    previous_workbench = Gui.activeWorkbench().name()
    previous_doc = App.ActiveDocument
    cases = (*(FORMING_CASES if backend == "cuda" else FORMING_CASES[-1:]), *FATIGUE_CASES)
    jobs = [read(output / f"{case}.job.json") for case in cases]
    references = [read(output / f"{case}.result.json") for case in cases]
    assert all(result["backend"] == backend for result in references)
    doc = App.newDocument("FormingFatigueQualification")
    setup = output / "forming-fatigue-setup.FCStd"
    saved = output / "forming-fatigue-results.FCStd"
    try:
        if load_workbench:
            import runpy
            runpy.run_path(str(Path(__file__).resolve().parents[1] / "addon" / "InitGui.py"))
        Gui.activateWorkbench(workbench)
        if "MFEM_FormingFatigue" not in Gui.listCommands():
            # The running FreeCAD instance may have initialized the workbench before this change.
            Gui.addCommand("MFEM_FormingFatigue", FormingFatigueCommand())
            print("Registered updated command in the already initialized workbench session")
        names = [make_step(doc, job, executable).Name for job in jobs]
        doc.saveAs(str(setup))
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(setup))
        for name, job, reference in zip(names, jobs, references):
            step = doc.getObject(name)
            assert json.loads(step.JobJSON) == job and Path(step.WorkflowExecutable) == executable
            assert not step.ResultJSON
            Gui.Selection.clearSelection()
            Gui.Selection.addSelection(step)
            Gui.runCommand("MFEM_FormingFatigue")
            assert step.ResultBackend == backend and step.ResultSummary
            assert json.loads(step.ResultJSON) == reference
            print(f"GUI {step.Label}: {step.ResultSummary}, exact script history")
        doc.saveAs(str(saved))
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(saved))
        for name, reference in zip(names, references):
            step = doc.getObject(name)
            assert step.ResultBackend == backend and json.loads(step.ResultJSON) == reference
        print(f"PASS FreeCAD {'.'.join(App.Version()[:3])} {backend} command and save/reopen")
    finally:
        if doc.Name in App.listDocuments():
            App.closeDocument(doc.Name)
        if previous_doc is not None:
            App.setActiveDocument(previous_doc.Name)
        Gui.activateWorkbench(previous_workbench)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cuda-reference", type=Path, help="Replay the saved CPU qualification files on CUDA")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.cuda_reference is None:
        check_script(args.executable.resolve(), args.output.resolve())
    else:
        check_cuda(args.executable.resolve(), args.output.resolve(), args.cuda_reference.resolve())
