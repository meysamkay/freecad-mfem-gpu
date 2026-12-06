"""Run the saved W44D1 Hex8 model using each installed package's Qt Solver panel."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

import FreeCAD as App
import Fem
from PySide import QtWidgets

from check_hex8_device_parity import compare
from check_hex8_freecad_export import make_model
from check_tet10_solve_parity import STAGES, max_error

REOPEN_TOL_MM = 1e-12


def make_setup(output):
    doc = App.newDocument("PackagedHex8")
    try:
        solver = make_model(doc)
        original = solver.Mesh.FemMesh
        dense = Fem.FemMesh()
        # Normalize sparse IDs before FCStd/UNV save so both solves use stable IDs.
        ids = {old: new for new, old in enumerate(sorted(original.Nodes), 1)}
        for old, new in ids.items():
            dense.addNode(*original.Nodes[old], new)
        for new, old in enumerate(sorted(original.Volumes), 1):
            dense.addVolume([ids[node] for node in original.getElementNodes(old)], new)
        solver.Mesh.FemMesh = dense
        doc.recompute()
        setup = output / "Hex8Setup.FCStd"
        doc.saveAs(str(setup))
        return setup
    finally:
        App.closeDocument(doc.Name)


def check(package, output, device, *, setup=None, cpu_reference=None):
    sys.path.insert(0, str(package))
    from mfem_freecad.gui import SolverPanel
    from mfem_freecad.package_runtime import MANIFEST, PROJECT
    from mfem_freecad.result_data import latest_result

    assert PROJECT == package and MANIFEST.is_file()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["backends"] == (["cpu"] if device == "cpu" else ["cpu", "cuda"])
    executable = package / "runtime" / device / "bin/mfem-solid"
    probe = subprocess.check_output([executable, "--capabilities"], text=True, timeout=10)
    (output / "capabilities.json").write_text(probe)
    if device == "cuda":
        assert manifest["cuda_architecture"] == 86
        caps = json.loads(probe)
        architectures = caps["cuda_device_architectures"]
        if not caps["hex8_cuda_compiled"] or architectures[:1] != [86]:
            raise RuntimeError(f"Native SM86 Hex8 CUDA unavailable: {caps['cuda_discovery']} "
                               f"(visible architectures: {architectures})")
    if setup is None:
        setup = make_setup(output)

    expected_operator = "cpu_assembled" if device == "cpu" else "cuda_matrix_free"
    doc = App.openDocument(str(setup))
    panel = None
    try:
        solver = doc.SolverMFEM
        assert not solver.Executable and solver.AnalysisMode == "Default"
        panel = SolverPanel(solver)
        panel.device.setCurrentText(device)
        panel.auto_results.setChecked(False)
        panel.folder.setText(str(output / "runs"))
        panel.run.click()
        assert panel.process, panel.log.toPlainText()
        assert Path(panel.process.program()).samefile(executable)
        if panel.running:
            assert panel.process.waitForFinished(30000)
        (output / "panel.log").write_text(panel.log.toPlainText())
        assert not panel.running and panel.progress.value() == 100 and solver.LastResult, panel.log.toPlainText()
        raw = Path(solver.LastResult)
        job_text, result_text = raw.with_name("job.json").read_text(), raw.read_text()
        job, result = json.loads(job_text), json.loads(result_text)
        (output / "job.json").write_text(job_text)
        (output / "result.json").write_text(result_text)
        assert job["schema_version"] == result["schema_version"] == 2 and "analysis" not in job
        assert job["device"] == result["device"] == device and result["status"] == "converged"
        assert result["element_type"] == "hex8" and result["operator_backend"] == expected_operator
        assert result["stage_backend"] == {
            stage: "cpu" if stage in ("operator_setup", "postprocess") else device for stage in STAGES
        }
        assert set(result["stage_seconds"]) == set(STAGES)
        assert all(math.isfinite(t) and t > 0.0 for t in result["stage_seconds"].values())
        assert result["linear_iterations"] > 0 and 0 <= result["linear_residual_N"] <= 1e-8
        assert result["node_ids"] == job["node_ids"] == list(range(1, 13))
        assert result["element_connectivity"] == [element["nodes"] for element in job["elements"]]
        assert result["element_regions"] == [2, 1]
        saved = output / f"Hex8-{device}.FCStd"
        doc.saveAs(str(saved))
    finally:
        if panel is not None:
            panel.form.close()
        App.closeDocument(doc.Name)

    doc = App.openDocument(str(saved))
    try:
        solver = doc.SolverMFEM
        native = latest_result(solver)
        assert native is not None and native is solver.LastResultObject
        assert solver.Device == device and not solver.Executable
        diagnostics = json.loads(native.SolverDiagnostics)
        assert diagnostics["device"] == device and diagnostics["operator_backend"] == expected_operator
        assert diagnostics["stage_backend"] == result["stage_backend"]
        assert native.NodeNumbers == result["node_ids"]
        source, imported = solver.Mesh.FemMesh, native.Mesh.FemMesh
        assert imported.Volumes == source.Volumes and imported.Nodes == source.Nodes
        assert all(imported.getElementNodes(i) == source.getElementNodes(i) for i in source.Volumes)
        reopen_error = max_error(native.DisplacementVectors, result["displacement"])
        assert reopen_error <= REOPEN_TOL_MM
    finally:
        App.closeDocument(doc.Name)

    report = dict(freecad=".".join(App.Version()[:3]), package=manifest, device=device,
                  stage_backend=result["stage_backend"], stage_seconds=result["stage_seconds"],
                  iterations=result["linear_iterations"], reopen_displacement_max_mm=reopen_error,
                  tolerances=dict(displacement_mm=1e-10, reaction_N=1e-8, force_balance_N=1e-8,
                                  free_residual_N=1e-8, reopen_displacement_mm=REOPEN_TOL_MM))
    if device == "cpu":
        affine_error = max(math.dist(u, (0.01 * min(x, 1) + 0.005 * max(x - 1, 0), 0, 0))
                           for u, (x, _, _) in zip(result["displacement"], job["nodes"], strict=True))
        reaction_error = math.dist(result["support_reaction_N"], (-10, 0, 0))
        assert affine_error <= 1e-11 and reaction_error <= 1e-9
        report.update(affine_displacement_max_mm=affine_error, affine_reaction_error_N=reaction_error)
    else:
        cpu_job = json.loads((cpu_reference / "job.json").read_text())
        cpu_result = json.loads((cpu_reference / "result.json").read_text())
        assert dict(cpu_job, device="cuda") == job, "Exported jobs differ beyond the requested backend"
        report["parity"] = compare(job, cpu_result, result, device)
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"PASS packaged Hex8 {device} solver panel, native import and FCStd reopen", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("device", choices=("cpu", "cuda"))
    parser.add_argument("--setup", type=Path)
    parser.add_argument("--cpu-reference", type=Path)
    args = parser.parse_args()
    if args.device == "cuda" and not (args.setup and args.cpu_reference):
        parser.error("CUDA requires the saved setup and CPU evidence directory")
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    try:
        check(args.package.resolve(), args.output.resolve(), args.device,
              setup=args.setup, cpu_reference=args.cpu_reference)
    except RuntimeError as error:
        print(error, file=sys.stderr)
        sys.exit(2)
