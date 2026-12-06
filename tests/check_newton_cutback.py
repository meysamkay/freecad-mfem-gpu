"""Recover a failed nonlinear Tet4 increment by cutting back its local load fraction."""

from copy import deepcopy
import json
import math
from pathlib import Path
import sys

from check_checkpoint_identity import run, write
from check_load_steps import FORCE_N, SIDE_DISPLACEMENT_MM, make_job, stretch


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    job = make_job()
    job["solver"].update(max_newton=2, relative_tolerance=1e-6)
    job["load_steps"] = [
        dict(increments=1, curve=[[0, 0], [1, 0]]),
        dict(increments=1, curve=[[0, 0], [0.5, 0.4], [1, 1]]),
    ]
    fixed = write(directory / "fixed.job.json", job)
    run(executable, directory, "fixed", [fixed, directory / "fixed.json"], "Newton iteration limit reached")
    assert "Newton cutback" not in (directory / "fixed.log").read_text()

    adaptive = deepcopy(job)
    adaptive["solver"]["max_cutbacks"] = 1
    source = write(directory / "adaptive.job.json", adaptive)
    result_path, saved = directory / "adaptive.json", directory / "adaptive.chk.json"
    run(executable, directory, "adaptive", [source, result_path, "--checkpoint", saved])
    diagnostic = "Newton cutback at increment 2 (iteration_limit): fraction 0 -> 1, retry 0.5 (factor 0.4)"
    text = (directory / "adaptive.log").read_text()
    assert text.count("Newton cutback") == 1 and diagnostic in text, text
    result = json.loads(result_path.read_text())
    assert result["status"] == "converged" and result["history"][-1]["load_factor"] == 1
    last_by_step = {event["step"]: event for event in result["history"]}
    assert list(last_by_step) == [1, 2]
    assert last_by_step[2]["step_fraction"] == 1
    displacement = max(math.dist(u, ((stretch(1) - 1) * x, SIDE_DISPLACEMENT_MM * y, 0))
                       for u, (x, y, _) in zip(result["displacement"], job["nodes"], strict=True))
    reaction = math.dist(result["support_reaction_N"], (-FORCE_N, 0, 0))
    assert displacement <= 1e-7 and reaction <= 1e-4, (displacement, reaction)
    checkpoint = json.loads(saved.read_text())
    assert (checkpoint["accepted_increments"], checkpoint["load_factor"]) == (2, 1)
    assert checkpoint["history"] == result["history"]
    run(executable, directory, "validate", ["--check-restart", source, saved])
    resumed = directory / "resumed.json"
    run(executable, directory, "resumed", [source, resumed, "--restart", saved])
    restored = json.loads(resumed.read_text())
    assert restored["history"] == result["history"] and restored["displacement"] == result["displacement"]

    # No viable endpoint exists beyond the inversion. An exhausted retry leaves the prior checkpoint.
    impossible = deepcopy(adaptive)
    impossible["load_steps"][1]["curve"] = [[0, 0], [0.5, 0.1], [1, -200]]
    invalid = write(directory / "inverted.job.json", impossible)
    failed_snapshot = directory / "last-accepted.chk.json"
    run(executable, directory, "inverted", [invalid, directory / "failed.json", "--checkpoint", failed_snapshot],
        "Prescribed increment inverted an element")
    assert "(geometry): fraction 0 -> 1, retry 0.5 (factor 0.1)" in (directory / "inverted.log").read_text()
    remaining = json.loads(failed_snapshot.read_text())
    assert (remaining["accepted_increments"], remaining["load_factor"]) == (1, 0)
    assert all(value == 0 for value in remaining["displacement"])

    bad = deepcopy(adaptive)
    bad["solver"]["max_cutbacks"] = -1
    invalid = write(directory / "invalid-budget.job.json", bad)
    run(executable, directory, "invalid-budget", [invalid, directory / "invalid-budget.json"],
        "solver.max_cutbacks must be")
    report = dict(cutbacks=1, retry_fraction=0.5, retry_factor=0.4, final_factor=1,
                  displacement_max_mm=displacement, reaction_l2_error_N=reaction)
    write(directory / "report.json", report, indent=2)
    print("PASS controlled Newton cutback reaches the original nominal endpoint", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
