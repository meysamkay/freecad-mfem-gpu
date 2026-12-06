"""Run the same curved Tet10 problem through the assembled CPU and CUDA CLI paths."""

import json
import math
from pathlib import Path
import subprocess
import sys

from check_tet10_cli import manufactured_job, quadrature

STAGES = ("operator_setup", "constraints", "preconditioner", "linear_solve", "equilibrium",
          "postprocess")
TOLERANCES = {"displacement_mm": 1e-10, "reaction_N": 1e-8, "stress_MPa": 1e-7,
              "force_balance_N": 1e-8, "free_residual_N": 1e-8}


def solve(executable, directory, job, backend):
    source = directory / f"{backend}.job.json"
    target = directory / f"{backend}.result.json"
    source.write_text(json.dumps(dict(job, device=backend)))
    process = subprocess.run([executable, source, target], capture_output=True, text=True, timeout=120)
    (directory / f"{backend}.log").write_text(process.stdout + process.stderr)
    if not target.is_file():
        raise RuntimeError(f"{backend} solve returned {process.returncode} without a result: {process.stderr.strip()}")
    result = json.loads(target.read_text())
    if process.returncode != 0:
        raise RuntimeError(f"{backend} solve failed: {result['error']}")
    expected_operator = "cpu_assembled" if backend == "cpu" else "cuda_matrix_free"
    assert result["status"] == "converged" and result["schema_version"] == 2
    assert result["device"] == backend and result["operator_backend"] == expected_operator, result
    assert result["stage_backend"] == {
        stage: "cpu" if stage in ("operator_setup", "postprocess") else backend for stage in STAGES
    }, result["stage_backend"]
    assert set(result["stage_seconds"]) == set(STAGES)
    assert all(math.isfinite(t) and t > 0.0 for t in result["stage_seconds"].values())
    assert result["linear_iterations"] > 0
    assert 0.0 <= result["linear_residual_N"] <= TOLERANCES["free_residual_N"]
    for entry in job["dirichlet"]:
        assert result["displacement"][entry["node"]][entry["component"]] == entry["value"]
    balance = math.hypot(*(a + b for a, b in zip(result["support_reaction_N"], result["applied_force_N"])))
    assert balance <= TOLERANCES["force_balance_N"], balance
    print(json.dumps({"device": backend, "operator_backend": expected_operator,
                      "stage_backend": result["stage_backend"], "stage_seconds": result["stage_seconds"],
                      "iterations": result["linear_iterations"], "force_balance_N": balance,
                      "free_residual_N": result["linear_residual_N"]}), flush=True)
    return result


def max_error(left, right):
    return max(abs(a - b) for x, y in zip(left, right, strict=True) for a, b in zip(x, y, strict=True))


def compare(cpu, cuda):
    for key in ("node_ids", "element_type", "element_connectivity", "element_regions"):
        assert cpu[key] == cuda[key], key
    for a, b in zip(cpu["reactions"], cuda["reactions"], strict=True):
        assert (a["node"], a["component"]) == (b["node"], b["component"])
    errors = {
        "displacement_mm": max_error(cpu["displacement"], cuda["displacement"]),
        "reaction_N": max(max(abs(a["value"] - b["value"])
                              for a, b in zip(cpu["reactions"], cuda["reactions"], strict=True)),
                          max_error([cpu["support_reaction_N"]], [cuda["support_reaction_N"]])),
        "stress_MPa": max(max_error(cpu[key], cuda[key]) for key in
                          ("element_cauchy_stress_MPa", "nodal_cauchy_stress_MPa")),
    }
    assert all(value <= TOLERANCES[key] for key, value in errors.items()), errors
    return errors


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    rule = list(quadrature())
    mass = [[sum(weight * shape[i] * shape[j] for weight, shape in rule) for j in range(10)]
            for i in range(10)]
    job = manufactured_job(4, mass)
    cpu = solve(executable, directory, job, "cpu")
    cuda = solve(executable, directory, job, "cuda")
    report = dict(tolerances=TOLERANCES, max_absolute_errors=compare(cpu, cuda))
    (directory / "parity.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS Tet10 CPU/CUDA solve parity", json.dumps(report))


if __name__ == "__main__":
    try:
        main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
    except RuntimeError as error:
        print(error, file=sys.stderr)
        sys.exit(2)
