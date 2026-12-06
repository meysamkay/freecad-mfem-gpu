"""Detect force-only false convergence in a deliberately stalled Tet4 solve."""

from copy import deepcopy
import json
import math
from pathlib import Path
import sys

from check_checkpoint_identity import run, write
from check_load_steps import FORCE_N, SIDE_DISPLACEMENT_MM, make_job


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    job = make_job()
    load, young = 1e-4, 1e-3
    job["material"]["young_modulus"] = young
    for entry in job["loads"]:
        entry["value"] *= load / FORCE_N
    job["load_steps"] = [dict(increments=1, curve=[[0, 0], [1, 0]]),
                         dict(increments=1, curve=[[0, 0], [1, 1]])]
    job["solver"].update(max_newton=1, absolute_tolerance=1e-3, verify_tangent=False)
    a = load / (young / 2)
    stretch = (a + math.hypot(a, 2)) / 2

    def displacement_error(result):
        return max(math.dist(u, ((stretch - 1) * x, SIDE_DISPLACEMENT_MM * y, 0))
                   for u, (x, y, _) in zip(result["displacement"], job["nodes"], strict=True))

    source = write(directory / "force-only.job.json", job)
    output = directory / "force-only.json"
    run(executable, directory, "force-only", [source, output])
    legacy = json.loads(output.read_text())
    legacy_error = displacement_error(legacy)
    assert legacy["history"][-1]["iteration"] == 0 and legacy_error > 0.1

    strict = dict(displacement_tolerance_mm=1e-8, energy_tolerance_N_mm=1e-10)
    checked = deepcopy(job)
    final_checks = {}
    for name, criteria, expected in (
        ("stalled", strict, (False, False)),
        ("displacement-gate", dict(strict, energy_tolerance_N_mm=1), (False, True)),
        ("energy-gate", dict(strict, displacement_tolerance_mm=1), (True, False)),
    ):
        checked["solver"]["convergence"] = criteria
        source = write(directory / f"{name}.job.json", checked)
        snapshot = directory / f"{name}.chk.json"
        run(executable, directory, name, [source, directory / f"{name}.json", "--checkpoint", snapshot],
            "Newton iteration limit reached; displacement or energy convergence failed")
        events = [json.loads(line) for line in (directory / f"{name}.log").read_text().splitlines()
                  if line.startswith("{") and '"iteration"' in line]
        final = events[-1]
        assert (final["step"], final["iteration"]) == (2, 1)
        checks = final["convergence"]
        assert checks["force_met"] and final["residual_N"] < checks["force_tolerance_N"]
        assert (checks["displacement_met"], checks["energy_met"]) == expected
        last_accepted = json.loads(snapshot.read_text())
        assert (last_accepted["accepted_increments"], last_accepted["load_factor"]) == (1, 0)
        final_checks[name] = checks

    checked["solver"].update(convergence=strict, max_newton=8)
    source = write(directory / "converged.job.json", checked)
    output = directory / "converged.json"
    run(executable, directory, "converged", [source, output])
    recovered = json.loads(output.read_text())
    checks = recovered["history"][-1]["convergence"]
    assert all(checks[key] for key in ("force_met", "displacement_met", "energy_met"))
    error = displacement_error(recovered)
    reaction = math.dist(recovered["support_reaction_N"], (-load, 0, 0))
    assert error <= 1e-8 and reaction <= 1e-11
    report = dict(force_only_displacement_error_mm=legacy_error, stalled=final_checks["stalled"],
                  converged=checks, displacement_error_mm=error, reaction_error_N=reaction)
    write(directory / "report.json", report, indent=2)
    print("PASS force, displacement and energy convergence checks", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
