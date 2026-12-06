"""Solve a saved Tet4 named Coulomb pair through the installed MFEM panel."""

import json
import math
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import FreeCAD as App
from PySide import QtWidgets

FACTORS = (0.5, 0.99, 0.5)
SLIP_TOL_MM = 1e-12
FORCE_TOL_N = 1e-10


def check_reversal(result, pair_id):
    accepted = [row for row in result["history"] if "contact_interfaces" in row]
    assert [row["load_factor"] for row in accepted] == list(FACTORS)
    area = 0.5 * 0.5 / 2
    pressure = [20 * (0.12 * factor - 0.05) for factor in FACTORS]
    yield_slip = [0.5 * p / 512 for p in pressure]
    motion = 0.04 * (FACTORS[1] - FACTORS[0])
    expected_slip = (0, motion - yield_slip[1], 2 * (motion - yield_slip[1]) - yield_slip[2])
    slip_error = force_error = balance = 0.0
    rows = []
    for step, p, shear, slip in zip(accepted, pressure, (0, -0.5 * pressure[1], 0.5 * pressure[2]),
                                    expected_slip, strict=True):
        row, = step["contact_interfaces"]
        assert row["id"] == pair_id and row["active_points"] == 3
        assert abs(row["max_pressure_MPa"] - p) <= 1e-10
        slip_error = max(slip_error, abs(row["max_slip_mm"] - slip))
        slave = row["slave_force_N"]
        force_error = max(force_error, math.dist(slave, (-area * p, area * shear, 0)))
        balance = max(balance, math.dist(slave, [-v for v in row["master_force_N"]]))
        rows.append(dict(factor=step["load_factor"], slip_mm=row["max_slip_mm"], shear_N=slave[1]))
    assert rows[1]["shear_N"] < 0 < rows[2]["shear_N"]
    assert slip_error <= SLIP_TOL_MM and max(force_error, balance) <= FORCE_TOL_N, rows

    reactions = {(row["node"], row["component"]): row["value"] for row in result["reactions"]}
    final = accepted[-1]["contact_interfaces"][0]
    for body, field in ((range(4), "slave_force_N"), (range(4, 8), "master_force_N")):
        reaction = [math.fsum(reactions[node, component] for node in body) for component in range(3)]
        balance = max(balance, math.dist(reaction, [-v for v in final[field]]))
    balance = max(balance, math.hypot(*result["support_reaction_N"]))
    assert balance <= FORCE_TOL_N
    return dict(increments=rows, slip_error_mm=slip_error, force_error_N=force_error, balance_error_N=balance)


def check(package, setup, output, *, native=True):
    if native:
        import FreeCADGui as Gui

        assert App.GuiUp and "MFEMWorkbench" in Gui.listWorkbenches()
        Gui.activateWorkbench("MFEMWorkbench")
        assert "MFEM_Run" in Gui.listCommands()
    else:
        sys.path.insert(0, str(package))
    from mfem_freecad import gui as commands
    from mfem_freecad.general_contact import definitions
    from mfem_freecad.model import make_boundary
    from mfem_freecad.package_runtime import MANIFEST, PROJECT
    from mfem_freecad.result_data import latest_result, saved_history

    assert PROJECT == package and MANIFEST.is_file()
    executable = package / "runtime/cpu/bin/mfem-solid"
    doc = App.openDocument(str(setup))
    panel = None
    try:
        solver = doc.SolverMFEM
        assert not solver.Executable
        pair, = definitions(doc.Analysis, "Pair")
        assert str(pair.FrictionLaw) == "Coulomb"
        pair_id = pair.Name
        pair.NormalPenalty, pair.FrictionCoefficient, pair.TangentialStiffness = 20, 0.5, 512
        pair.SearchDistance = "0.1 mm"
        slider = make_boundary(doc, doc.Analysis, "Displacement", node_ids=list(range(1, 5)))
        slider.Displacement = App.Vector(0.12, 0.04, 0)
        make_boundary(doc, doc.Analysis, "Displacement", node_ids=list(range(5, 9)))
        schedule = [dict(increments=1, curve=[[0, start], [1, end]])
                    for start, end in zip((0, *FACTORS[:-1]), FACTORS, strict=True)]
        solver.LoadSchedule = json.dumps(schedule)
        solver.OutputDirectory = str(output / "runs")
        doc.recompute()

        if native:
            panels = []
            factory = commands.SolverPanel

            def capture(obj):
                panels.append(factory(obj))
                return panels[-1]

            Gui.Selection.clearSelection()
            with patch.object(commands, "SolverPanel", side_effect=capture):
                Gui.runCommand("MFEM_Run")
            panel, = panels
        else:
            panel = commands.SolverPanel(solver)
        panel.auto_results.setChecked(False)
        panel.device.setCurrentText("cuda")
        for button in (panel.check, panel.run):
            panel.log.clear()
            button.click()
            diagnostic = panel.log.toPlainText()
            assert "general surface-pair solving requires CPU Tet4" in diagnostic, diagnostic
            assert "Select CPU" in diagnostic and pair.Label in diagnostic, diagnostic
            assert panel.process is None and not (output / "runs").exists()
        (output / "cuda-rejection.log").write_text(diagnostic + "\n")

        panel.device.setCurrentText("cpu")
        panel.run.click()
        assert panel.process is not None, panel.log.toPlainText()
        assert Path(panel.process.program()).samefile(executable)
        if panel.running:
            assert panel.process.waitForFinished(30000)
        (output / "panel.log").write_text(panel.log.toPlainText())
        assert not panel.running and panel.progress.value() == 100, panel.log.toPlainText()
        assert solver.LastResultObject is not None and latest_result(solver) is solver.LastResultObject
        result_path = Path(solver.LastResult)
        assert result_path == panel.output
        job_path = result_path.with_name("job.json")
        job = json.loads(job_path.read_text())
        result = json.loads(result_path.read_text())
        assert job["schema_version"] == 1 and job["load_steps"] == schedule and job["device"] == "cpu"
        assert job["contact"]["pairs"][0]["friction"] == {
            "coefficient": 0.5, "tangential_stiffness_MPa_per_mm": 512,
        }
        assert result["status"] == "converged" and result["device"] == "cpu"
        assert result["stage_backends"]["coulomb_residual"] == "cpu"
        report = check_reversal(result, pair_id)
        cli_path = output / "cli-result.json"
        with (output / "cli.log").open("w") as log:
            subprocess.run([executable, job_path, cli_path], check=True, timeout=30,
                           stdout=log, stderr=subprocess.STDOUT)
        cli = json.loads(cli_path.read_text())
        assert {key: value for key, value in result.items() if key != "wall_seconds"} == {
            key: value for key, value in cli.items() if key != "wall_seconds"
        }
        saved = output / "Tet4CoulombSolved.FCStd"
        doc.saveAs(str(saved))
    finally:
        if panel is not None:
            if native:
                Gui.Control.closeDialog()
            else:
                panel.form.close()
        App.closeDocument(doc.Name)

    doc = App.openDocument(str(saved))
    try:
        solver = doc.SolverMFEM
        imported = latest_result(solver)
        assert imported is not None and imported is solver.LastResultObject
        assert Path(solver.LastResult) == result_path and json.loads(solver.LoadSchedule) == schedule
        assert imported.NodeNumbers == list(range(1, 9))
        reopen_error = max(math.dist(a, b) for a, b in zip(
            imported.DisplacementVectors, result["displacement"], strict=True))
        assert reopen_error <= 1e-12
        assert imported.SolverHistory and saved_history(solver, imported)["history"] == result["history"]
        assert json.loads(imported.SolverDiagnostics)["device"] == "cpu"
    finally:
        App.closeDocument(doc.Name)
    report.update(reopen_displacement_error_mm=reopen_error, cpu_cli_parity="exact excluding wall_seconds")
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    scope = "registered workbench command" if native else "offscreen Qt panel"
    print(f"PASS packaged Tet4 Coulomb reversal, CLI parity and FCStd reopen ({scope})", flush=True)


if __name__ == "__main__":
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    check(*(Path(arg).resolve() for arg in sys.argv[1:]), native=False)
