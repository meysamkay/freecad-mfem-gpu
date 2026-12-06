"""Exercise rejected increments through the nonlinear Tet4 CLI."""

import json
from pathlib import Path
import sys

from check_load_steps import make_job, solve


def progress(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line.startswith("{")
            and '"iteration"' in line]


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    job = make_job()
    job["load_steps"] = [dict(increments=1, curve=[[0, 0], [1, 0.5]])]
    accepted = solve(executable, output, "accepted", job)
    job["load_steps"].append(dict(increments=1, curve=[[0, 0.5], [1, -100]]))
    failure = solve(executable, output, "inverted", job, "Prescribed increment inverted an element")
    assert set(failure) == {"schema_version", "status", "error"}
    events = progress(output / "inverted.log")
    fields = ("iteration", "load_factor", "min_J", "residual_N")
    assert events and all(event["step"] == 1 for event in events)
    assert all(events[-1][field] == accepted["history"][-1][field] for field in fields)

    job["solver"]["max_newton"] = 1
    job["load_steps"] = [
        dict(increments=1, curve=[[0, 0], [1, 0]]),
        dict(increments=1, curve=[[0, 0], [1, 1]]),
    ]
    failure = solve(executable, output, "unconverged", job, "Newton iteration limit reached")
    assert set(failure) == {"schema_version", "status", "error"}
    events = progress(output / "unconverged.log")
    assert [(e["step"], e["iteration"]) for e in events] == [(1, 0), (2, 0), (2, 1)]
    assert events[0]["min_J"] == 1 and events[-1]["min_J"] > 1
    assert 1e-7 < events[-1]["residual_N"] < events[1]["residual_N"]
    print("PASS CLI rejects inverted prescriptions and unconverged Newton trials after an accepted increment")


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
