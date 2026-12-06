"""Replay one saved FreeCAD linear Tet10 model through the packaged CPU and SM86 solvers."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

import FreeCAD as App
import ObjectsFem
from femmesh.gmshtools import GmshTools
from PySide import QtWidgets

from check_tet10_solve_parity import STAGES, TOLERANCES, compare, max_error

REOPEN_DISPLACEMENT_MM = 1e-12
REOPEN_STRESS_MPA = 1e-10


def make_setup(gmsh, output, make_solver):
    App.ParamGet("User parameter:BaseApp/Preferences/Mod/Fem/Gmsh").SetString(
        "gmshBinaryPath", str(gmsh)
    )
    work = output / "gmsh"
    work.mkdir()
    doc = App.newDocument("PackagedLinearTet10")
    try:
        cylinder = doc.addObject("Part::Cylinder", "Cylinder")
        cylinder.Radius, cylinder.Height = 1, 3
        analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
        mesh = ObjectsFem.makeMeshGmsh(doc, "QuadraticMesh")
        mesh.Shape = cylinder
        mesh.WorkingDirectory = str(work)
        mesh.CharacteristicLengthMin = "0.65 mm"
        mesh.CharacteristicLengthMax = "0.85 mm"
        mesh.ElementOrder, mesh.SecondOrderLinear = "2nd", False
        analysis.addObject(mesh)
        doc.recompute()
        GmshTools(mesh).create_mesh()
        volumes = mesh.FemMesh.Volumes
        assert volumes and all(len(mesh.FemMesh.getElementNodes(i)) == 10 for i in volumes)

        def end(z):
            return next(f"Face{i}" for i, face in enumerate(cylinder.Shape.Faces, 1)
                        if math.isclose(face.CenterOfMass.z, z, abs_tol=1e-9))

        fixed = ObjectsFem.makeConstraintFixed(doc, "FixedEnd")
        fixed.References = [(cylinder, [end(0)])]
        moved = ObjectsFem.makeConstraintDisplacement(doc, "MovedEnd")
        moved.References = [(cylinder, [end(3)])]
        moved.xFree, moved.yFree, moved.zFree = True, True, False
        moved.zDisplacement = "0.03 mm"
        for constraint in (fixed, moved):
            analysis.addObject(constraint)
        solver = make_solver(doc, analysis, mesh)
        solver.RelativeTolerance = 1e-12
        solver.AbsoluteTolerance = 1e-11
        doc.recompute()
        path = output / "LinearTet10Setup.FCStd"
        doc.saveAs(str(path))
        return path
    finally:
        App.closeDocument(doc.Name)


def check(package, output, *, gmsh=None, setup=None, cpu_only=False):
    sys.path.insert(0, str(package))
    from mfem_freecad.gui import SolverPanel
    from mfem_freecad.model import make_solver
    from mfem_freecad.package_runtime import MANIFEST, PROJECT
    from mfem_freecad.result_data import latest_result

    assert PROJECT == package and MANIFEST.is_file()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["backends"] == ["cpu", "cuda"] and manifest["cuda_architecture"] == 86
    if setup is None:
        setup = make_setup(gmsh, output, make_solver)

    def run_panel(backend):
        executable = package / "runtime" / backend / "bin/mfem-solid"
        doc = App.openDocument(str(setup))
        panel = None
        try:
            solver = doc.SolverMFEM
            assert not solver.Executable and solver.AnalysisMode == "Default"
            panel = SolverPanel(solver)
            panel.device.setCurrentText(backend)
            panel.auto_results.setChecked(False)
            panel.folder.setText(str(output / f"{backend}-runs"))
            panel.run.click()
            assert panel.process, panel.log.toPlainText()
            assert Path(panel.process.program()).samefile(executable)
            if panel.running:
                assert panel.process.waitForFinished(30000)
            (output / f"{backend}-panel.log").write_text(panel.log.toPlainText())
            assert not panel.running and panel.progress.value() == 100 and solver.LastResult, panel.log.toPlainText()
            raw = Path(solver.LastResult)
            job = json.loads(raw.with_name("job.json").read_text())
            result = json.loads(raw.read_text())
            expected_operator = "cuda_matrix_free" if backend == "cuda" else "cpu_assembled"
            assert job["schema_version"] == result["schema_version"] == 2 and "analysis" not in job
            assert job["device"] == result["device"] == backend and result["status"] == "converged"
            assert result["element_type"] == "tet10" and result["operator_backend"] == expected_operator
            assert result["stage_backend"] == {
                stage: "cpu" if stage in ("operator_setup", "postprocess") else backend for stage in STAGES
            }
            assert set(result["stage_seconds"]) == set(STAGES)
            assert all(math.isfinite(t) and t > 0.0 for t in result["stage_seconds"].values())
            assert result["linear_iterations"] > 0
            assert 0 <= result["linear_residual_N"] <= TOLERANCES["free_residual_N"]
            balance = math.hypot(*(a + b for a, b in zip(result["support_reaction_N"],
                                                       result["applied_force_N"], strict=True)))
            assert balance <= TOLERANCES["force_balance_N"]
            saved = output / f"LinearTet10-{backend}.FCStd"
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
            assert solver.Device == backend and not solver.Executable
            diagnostics = json.loads(native.SolverDiagnostics)
            assert diagnostics["device"] == backend and diagnostics["operator_backend"] == expected_operator
            assert native.NodeNumbers == result["node_ids"]
            assert native.Mesh.FemMesh.VolumeCount == result["elements"]
            displacement_error = max_error(native.DisplacementVectors, result["displacement"])
            stress_rows = zip(*(getattr(native, "NodeStress" + component)
                                for component in ("XX", "YY", "ZZ", "XY", "XZ", "YZ")), strict=True)
            stress_error = max_error(stress_rows, result["nodal_cauchy_stress_MPa"])
            assert displacement_error <= REOPEN_DISPLACEMENT_MM and stress_error <= REOPEN_STRESS_MPA
            assert len(native.vonMises) == result["nodes"] and max(native.vonMises) > 1
        finally:
            App.closeDocument(doc.Name)
        record = {
            "job": str(raw.with_name("job.json")), "result": str(raw), "saved_document": str(saved),
            "nodes": result["nodes"], "tet10_elements": result["elements"], "force_balance_N": balance,
            "operator_backend": expected_operator, "stage_backend": result["stage_backend"],
            "stage_seconds": result["stage_seconds"], "iterations": result["linear_iterations"],
            "free_residual_N": result["linear_residual_N"],
            "reopen_displacement_error_mm": displacement_error, "reopen_stress_error_MPa": stress_error,
        }
        (output / f"{backend}-report.json").write_text(json.dumps(record, indent=2) + "\n")
        print(f"PASS packaged linear Tet10 {backend} panel solve and native FCStd reopen", flush=True)
        return job, result

    cpu_job, cpu = run_panel("cpu")
    if cpu_only:
        return
    probe = subprocess.check_output([package / "runtime/cuda/bin/mfem-solid", "--capabilities"],
                                    text=True, timeout=10)
    (output / "cuda-capabilities.json").write_text(probe)
    capabilities = json.loads(probe)
    architectures = capabilities["cuda_device_architectures"]
    if not capabilities["tet10_cuda_compiled"] or architectures[:1] != [86]:
        raise RuntimeError(f"Native SM86 CUDA unavailable: {capabilities['cuda_discovery']} "
                           f"(visible architectures: {architectures})")
    cuda_job, cuda = run_panel("cuda")
    assert dict(cpu_job, device="cuda") == cuda_job, "Exported jobs differ beyond the requested backend"
    errors = compare(cpu, cuda)
    report = {"freecad": ".".join(App.Version()[:3]), "package": manifest,
              "tolerances": dict(TOLERANCES, reopen_displacement_mm=REOPEN_DISPLACEMENT_MM,
                                 reopen_stress_MPa=REOPEN_STRESS_MPA), "max_absolute_errors": errors}
    (output / "parity.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS packaged linear Tet10 CPU/SM86 CUDA parity and native FCStd reopen", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    parser.add_argument("output", type=Path)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--gmsh", type=Path)
    source.add_argument("--setup", type=Path)
    parser.add_argument("--cpu-only", action="store_true")
    args = parser.parse_args()
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    try:
        check(args.package.resolve(), args.output.resolve(), cpu_only=args.cpu_only,
              gmsh=args.gmsh.resolve() if args.gmsh else None, setup=args.setup.resolve() if args.setup else None)
    except RuntimeError as error:
        print(error, file=sys.stderr)
        sys.exit(2)
