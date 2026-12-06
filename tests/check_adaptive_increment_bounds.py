"""Check bounded cutback, growth and exact completion of a nonlinear Tet4 run."""

from copy import deepcopy
import json
import math
from pathlib import Path
import re
import sys

from check_checkpoint_identity import run, write
from check_load_steps import FORCE_N, SIDE_DISPLACEMENT_MM, make_job, stretch


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    job = make_job()
    job["solver"].update(max_newton=2, relative_tolerance=1e-6, max_cutbacks=1)
    bounds = dict(min_increment=0.05, max_increment=0.9, growth_factor=1.2)
    job["solver"]["adaptive"] = bounds
    job["load_steps"] = [
        dict(increments=1, curve=[[0, 0], [1, 0]]),
        dict(increments=1, curve=[[0, 0], [0.5, 0.4], [1, 1]]),
    ]
    source = write(directory / "adaptive.job.json", job)
    target, checkpoint = directory / "adaptive.json", directory / "latest.chk.json"
    stdout = run(executable, directory, "adaptive", [source, target, "--checkpoint", checkpoint])
    cutback = "Newton cutback at increment 2 (iteration_limit): fraction 0 -> 0.9, retry 0.45 (factor 0.36)"
    assert stdout.count("Newton cutback") == 1 and cutback in stdout, stdout
    accepted = re.findall(r"Adaptive subincrement at increment (\d+): fraction ([\d.]+) -> ([\d.]+), size ([\d.]+)",
                          stdout)
    assert accepted
    for _, start, end, size in accepted:
        actual = float(end) - float(start)
        assert math.isclose(actual, float(size), abs_tol=1e-12)
        assert bounds["min_increment"] - 1e-12 <= actual <= bounds["max_increment"] + 1e-12
    recovery = [(float(start), float(end), float(size)) for step, start, end, size in accepted if step == "2"]
    assert recovery == [(0.0, 0.45, 0.45), (0.45, 0.95, 0.5), (0.95, 1.0, 0.05)], recovery
    assert recovery[0][2] < recovery[1][2] <= recovery[0][2] * bounds["growth_factor"]

    result = json.loads(target.read_text())
    assert result["history"][-1]["step_fraction"] == result["history"][-1]["load_factor"] == 1
    assert result["applied_force_N"] == [FORCE_N, 0, 0]
    error = max(math.dist(u, ((stretch(1) - 1) * x, SIDE_DISPLACEMENT_MM * y, 0))
                for u, (x, y, _) in zip(result["displacement"], job["nodes"], strict=True))
    reaction = math.dist(result["support_reaction_N"], (-FORCE_N, 0, 0))
    assert error <= 1e-7 and reaction <= 1e-4
    run(executable, directory, "validate", ["--check-restart", source, checkpoint])

    infeasible = deepcopy(job)
    infeasible["solver"]["adaptive"] = dict(min_increment=0.6, max_increment=0.7, growth_factor=1.2)
    source = write(directory / "infeasible.job.json", infeasible)
    run(executable, directory, "infeasible", [source, directory / "infeasible.json"],
        "Adaptive increment bounds cannot reach the nominal endpoint")
    stalled = deepcopy(job)
    stalled["solver"].update(max_newton=1, max_cutbacks=2,
                             adaptive=dict(min_increment=0.45, max_increment=0.6, growth_factor=1.2))
    source = write(directory / "minimum.job.json", stalled)
    previous = directory / "previous.chk.json"
    run(executable, directory, "minimum", [source, directory / "minimum.json", "--checkpoint", previous],
        "Adaptive minimum increment reached")
    log = (directory / "minimum.log").read_text()
    assert log.count("Newton cutback") == 1 and "retry 0.45" in log
    state = json.loads(previous.read_text())
    assert state["accepted_increments"] == 1 and state["load_factor"] == 0

    report = dict(bounds=bounds, recovered_sizes=[step[2] for step in recovery], final_factor=1,
                  displacement_max_mm=error, reaction_l2_error_N=reaction)
    write(directory / "report.json", report, indent=2)
    print("PASS accepted-step growth and bounded final increment", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
