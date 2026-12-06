"""Check opt-in LOR and linear diagnostics on the finest W07D4 Hex27 job."""

import json
import math
from pathlib import Path
import subprocess
import sys

from check_hex27_convergence import manufactured
from check_tet10_cli import run
from check_tet10_solve_parity import max_error


def solve(executable, output, job, backend, name):
    source = output / f"{name}.job.json"
    target = output / f"{name}.result.json"
    source.write_text(json.dumps(dict(job, device=backend)))
    proc = subprocess.run([executable, source, target], capture_output=True, text=True, timeout=120)
    (output / f"{name}.log").write_text(proc.stdout + proc.stderr)
    if proc.returncode:
        raise RuntimeError(target.read_text() if target.exists() else proc.stderr)
    result = json.loads(target.read_text())
    assert result["schema_version"] == 2 and result["status"] == "converged"
    assert result["device"] == backend
    assert result["operator_backend"] == ("cpu_assembled" if backend == "cpu" else "cuda_matrix_free")
    assert result["linear_method"] == "cg" and result["linear_preconditioner"] == name
    assert result["linear_iterations"] > 0
    residual, limit = result["linear_residual_N"], result["linear_force_tolerance_N"]
    assert math.isfinite(limit) and 0 <= residual <= limit < 1e-8, (name, residual, limit)
    assert all(result["displacement"][d["node"]][d["component"]] == d["value"]
               for d in job["dirichlet"])
    return result


def main(executable, output, backend):
    if backend not in ("cpu", "cuda"):
        raise ValueError("backend must be cpu or cuda")
    output.mkdir(parents=True, exist_ok=True)
    job, _, _ = manufactured(2, 8)
    baseline = solve(executable, output, job, backend, "jacobi")
    refined = solve(executable, output, dict(job, solver={"preconditioner": "lor"}), backend, "lor")
    assert "lor_assembly" not in baseline["stage_backend"]
    assert refined["stage_backend"]["lor_assembly"] == "cpu"
    assert refined["stage_backend"]["preconditioner"] == ("cpu+cuda" if backend == "cuda" else "cpu")
    assert refined["stage_backend"]["linear_solve"] == backend
    assert refined["linear_iterations"] < baseline["linear_iterations"]
    displacement_error = max_error(baseline["displacement"], refined["displacement"])
    reaction_error = math.dist(baseline["support_reaction_N"], refined["support_reaction_N"])
    assert displacement_error <= 1e-10 and reaction_error <= 1e-8

    if backend == "cpu":
        fixture = Path(__file__).with_name("fixtures") / "curved_tet10_v2.json"
        tet10 = json.loads(fixture.read_text())
        run(executable, output, "unsupported", dict(tet10, solver={"preconditioner": "lor"}),
            "lor requires a Hex27 job")
        run(executable, output, "invalid", dict(tet10, solver={"preconditioner": "unknown"}),
            "solver.preconditioner must be jacobi or lor")
    fields = ("linear_method", "linear_preconditioner", "linear_iterations",
              "linear_residual_N", "linear_force_tolerance_N", "stage_backend", "stage_seconds")
    report = dict(dofs=3 * refined["nodes"], displacement_max_mm=displacement_error,
                  support_reaction_error_N=reaction_error)
    for result in (baseline, refined):
        report[result["linear_preconditioner"]] = {field: result[field] for field in fields}
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"PASS {backend} Hex27 CLI preconditioner diagnostics", json.dumps(report))


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), sys.argv[3])
