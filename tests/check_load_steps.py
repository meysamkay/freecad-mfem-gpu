"""Check nonlinear step-local ramp, hold and reversal with an analytic block."""

from copy import deepcopy
from itertools import combinations
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
from generate import block


FORCE_N, MU_MPA, SIDE_DISPLACEMENT_MM = 25.0, 500.0, 0.02
FACTORS = [0.375, 0.75, 0.875, 1.0, 1.0, 1.0, 0.25, -0.5]


def make_job():
    job = block(1, mode="none")
    job["material"]["poisson_ratio"] = 0.0
    for row, (x, y, _) in enumerate(job["nodes"]):
        job["dirichlet"].extend((dict(node=row, component=1, value=SIDE_DISPLACEMENT_MM * y),
                                 dict(node=row, component=2, value=0.0)))
        if x == 0:
            job["dirichlet"].append(dict(node=row, component=0, value=0.0))
    for tet in job["elements"]:
        for face in combinations(tet, 3):
            if all(job["nodes"][row][0] == 1 for row in face):
                # Each end triangle has area 1/2 and distributes constant traction equally.
                job["loads"].extend(dict(node=row, component=0, value=FORCE_N / 6) for row in face)
    job["load_steps"] = [
        dict(increments=4, curve=[[0, 0], [0.5, 0.75], [1, 1]]),
        dict(increments=4, curve=[[0, 1], [0.5, 1], [1, -0.5]]),
    ]
    job["solver"]["verify_tangent"] = True
    return job


def solve(executable, directory, name, job, error=None):
    source = directory / f"{name}.job.json"
    target = directory / f"{name}.result.json"
    source.write_text(json.dumps(job))
    proc = subprocess.run([executable, source, target], capture_output=True, text=True, timeout=60)
    (directory / f"{name}.log").write_text(proc.stdout + proc.stderr)
    result = json.loads(target.read_text())
    if error:
        assert proc.returncode == 2 and result["status"] == "failed" and error in result["error"], result
    else:
        assert proc.returncode == 0 and result["status"] == "converged", result
    return result


def stretch(factor):
    # With nu=0 the axial first Piola stress is mu(s - 1/s). The reference face area is 1 mm².
    a = factor * FORCE_N / MU_MPA
    return (a + math.hypot(a, 2.0)) / 2


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    job = make_job()
    result = solve(executable, directory, "ramp-hold-reversal", job)
    completed = {entry["step"]: entry for entry in result["history"]}
    assert list(completed) == list(range(1, 9))
    jacobian_error = 0.0
    for step, factor in enumerate(FACTORS, 1):
        entry = completed[step]
        stage, offset = divmod(step - 1, 4)
        assert entry["steps"] == 8 and entry["load_step"] == stage + 1
        assert entry["increment"] == offset + 1
        assert entry["step_fraction"] == (offset + 1) / 4
        assert entry["load_factor"] == factor
        expected_j = stretch(factor) * (1 + SIDE_DISPLACEMENT_MM * factor)
        jacobian_error = max(jacobian_error, abs(entry["min_J"] - expected_j))
    hold_start = next(entry for entry in result["history"] if entry["step"] == 5)
    assert hold_start["iteration"] == 0
    assert abs(hold_start["min_J"] - completed[4]["min_J"]) <= 1e-10
    assert hold_start["residual_N"] <= 1e-7

    last = FACTORS[-1]
    displacement_error = max(
        math.dist(u, ((stretch(last) - 1) * x, SIDE_DISPLACEMENT_MM * last * y, 0))
        for u, (x, y, _) in zip(result["displacement"], job["nodes"], strict=True))
    force_error = math.dist(result["applied_force_N"], (FORCE_N * last, 0, 0))
    reaction_error = math.dist(result["support_reaction_N"], (-FORCE_N * last, 0, 0))
    assert jacobian_error <= 1e-10 and displacement_error <= 1e-10
    assert force_error <= 1e-10 and reaction_error <= 1e-7
    assert result["tangent_relative_error"] <= 1e-7

    cases = [
        ("empty", [], "load_steps must be a nonempty array"),
        ("noninteger", [dict(increments=1.5, curve=[[0, 0], [1, 1]])], "expected a positive integer"),
        ("excess", [dict(increments=10001, curve=[[0, 0], [1, 1]])], "total increment count"),
        ("unordered", [dict(increments=2, curve=[[0, 0], [0, 0.1], [1, 1]])], "strictly increasing"),
        ("missing-end", [dict(increments=2, curve=[[0, 0], [0.7, 1]])], "must span 0 to 1"),
        ("bad-start", [dict(increments=2, curve=[[0, 1], [1, 1]])], "starting factor"),
        ("non-numeric", [dict(increments=2, curve=[[0, 0], [1, None]])], "expected numeric"),
    ]
    discontinuous = deepcopy(job["load_steps"])
    discontinuous[1]["curve"][0][1] = 0.9
    cases.append(("discontinuous", discontinuous, "load_steps[1].curve: starting factor"))
    for name, schedule, error in cases:
        solve(executable, directory, name, dict(job, load_steps=schedule), error)
    v2 = json.loads((Path(__file__).with_name("fixtures") / "curved_tet10_v2.json").read_text())
    solve(executable, directory, "v2-unsupported", dict(v2, load_steps=job["load_steps"]),
          "load_steps requires the nonlinear Tet4 solver")

    report = dict(factors=FACTORS, jacobian_max_error=jacobian_error,
                  displacement_max_error_mm=displacement_error, applied_force_error_N=force_error,
                  reaction_l2_error_N=reaction_error, tangent_relative_error=result["tangent_relative_error"])
    (directory / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS nonlinear ramp, hold and reversal across steps", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
