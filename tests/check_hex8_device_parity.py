"""Compare Hex8 matrix-free actions and solves against assembled CPU results."""

import json
import math
from pathlib import Path
import subprocess
import sys

from check_hex8_cli import patch_job
from check_tet10_solve_parity import max_error, solve


def compare(job, assembled, actual, backend):
    assert actual["status"] == "converged" and actual["schema_version"] == 2
    assert actual["device"] == backend and actual["operator_backend"] == backend + "_matrix_free"
    assert actual["linear_iterations"] > 0
    for key in ("node_ids", "element_type", "element_connectivity", "element_regions"):
        assert assembled[key] == actual[key], key
    for entry in job["dirichlet"]:
        assert actual["displacement"][entry["node"]][entry["component"]] == entry["value"]
    reaction_error = 0.0
    for a, b in zip(assembled["reactions"], actual["reactions"], strict=True):
        assert (a["node"], a["component"]) == (b["node"], b["component"])
        reaction_error = max(reaction_error, abs(a["value"] - b["value"]))
    reaction_error = max(reaction_error, math.dist(assembled["support_reaction_N"],
                                                    actual["support_reaction_N"]))
    displacement_error = max_error(assembled["displacement"], actual["displacement"])
    balance = math.hypot(*(a + b for a, b in zip(actual["applied_force_N"],
                                               actual["support_reaction_N"], strict=True)))
    assert displacement_error <= 1e-10
    assert max(reaction_error, balance, actual["linear_residual_N"]) <= 1e-8
    return dict(displacement_max_mm=displacement_error, reaction_max_N=reaction_error,
                force_balance_N=balance, free_residual_N=actual["linear_residual_N"])


def main(executable, checker, directory, backend):
    if backend not in ("cpu", "cuda"):
        raise ValueError("backend must be cpu or cuda")
    report = {}
    for model in ("isotropic", "mixed"):
        case = directory / model
        case.mkdir(parents=True, exist_ok=True)
        job = patch_job()
        for entry in job["dirichlet"]:
            if entry["component"] == 0:
                entry["value"] = 0.001
        job["elements"][1]["region"] = 11
        second = dict(region=11, young_modulus=1400, poisson_ratio=0.23)
        if model == "mixed":
            second = dict(region=11, model="orthotropic", young_moduli=[1400, 900, 500],
                          poisson_ratios=[0.2, 0.15, 0.1], shear_moduli=[350, 220, 170],
                          axes=[[0.6, 0.8, 0], [-0.8, 0.6, 0], [0, 0, 1]])
        job["region_materials"].append(second)
        assembled = solve(executable, case, job, "cpu")
        matrix_free_output = case / "matrix-free.result.json"
        process = subprocess.run([checker, case / "cpu.job.json", backend, matrix_free_output],
                                 capture_output=True, text=True, timeout=120)
        output = process.stdout + process.stderr
        (case / "operator.log").write_text(output)
        if process.returncode:
            raise RuntimeError(output.strip())
        print(output, end="")
        actual = json.loads(matrix_free_output.read_text())
        report[model] = compare(job, assembled, actual, backend)
        if backend == "cuda":
            cuda_cli = solve(executable, case, job, "cuda")
            report[model]["cuda_cli"] = compare(job, assembled, cuda_cli, backend)
    (directory / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"PASS Hex8 {backend} matrix-free parity", json.dumps(report))


if __name__ == "__main__":
    try:
        main(*(Path(arg).resolve() for arg in sys.argv[1:4]), sys.argv[4])
    except RuntimeError as error:
        print(error, file=sys.stderr)
        sys.exit(2)
