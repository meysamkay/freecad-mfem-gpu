"""Interrupt a Tet4 solve and compare the resumed result with the full solve."""

import json
import math
from pathlib import Path
import subprocess
import sys

from check_checkpoint_identity import run, write
from check_load_steps import make_job


def interrupt(executable, job, output, checkpoint, directory):
    with (directory / "interrupted.log").open("w") as stdout, (directory / "interrupted.err").open("w") as stderr:
        with subprocess.Popen([executable, job, output, "--checkpoint", checkpoint],
                              stdout=subprocess.PIPE, stderr=stderr, text=True) as process:
            for line in process.stdout:
                stdout.write(line)
                if line.startswith("{") and json.loads(line)["step"] >= 7:
                    process.terminate()
                    break
            tail, _ = process.communicate(timeout=60)
            stdout.write(tail)
            assert process.returncode == 2
    assert json.loads(output.read_text())["status"] == "cancelled"
    return json.loads(checkpoint.read_text())


def max_component_error(a, b):
    return max(abs(x - y) for row_a, row_b in zip(a, b, strict=True)
               for x, y in zip(row_a, row_b, strict=True))


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    job = make_job()
    job["load_steps"][1]["increments"] = 96
    source = write(directory / "job.json", job)
    reference_file, reference_checkpoint = directory / "reference.json", directory / "reference.chk.json"
    run(executable, directory, "reference",
        [source, reference_file, "--checkpoint", reference_checkpoint])
    reference = json.loads(reference_file.read_text())

    saved, failure = directory / "interrupted.chk.json", directory / "interrupted.json"
    stopped = interrupt(executable, source, failure, saved, directory)
    accepted = stopped["accepted_increments"]
    assert 4 < accepted < 100
    reference_prefix = [event for event in reference["history"] if event["step"] <= accepted]
    assert stopped["history"] == reference_prefix
    saved_bytes = saved.read_bytes()

    resumed_file, resumed_checkpoint = directory / "resumed.json", directory / "resumed.chk.json"
    resumed_stdout = run(executable, directory, "resumed",
                         [source, resumed_file, "--restart", saved, "--checkpoint", resumed_checkpoint])
    assert saved.read_bytes() == saved_bytes
    first = next(json.loads(line) for line in resumed_stdout.splitlines() if line.startswith("{"))
    assert first["step"] == accepted + 1 and first["iteration"] == 0
    resumed = json.loads(resumed_file.read_text())
    assert reference["history"] == resumed["history"]
    assert reference_checkpoint.read_bytes() == resumed_checkpoint.read_bytes()
    displacement = max_component_error(reference["displacement"], resumed["displacement"])
    reactions = 0.0
    for expected, actual in zip(reference["reactions"], resumed["reactions"], strict=True):
        assert (expected["node"], expected["component"]) == (actual["node"], actual["component"])
        reactions = max(reactions, abs(expected["value"] - actual["value"]))
    stress = max_component_error(reference["element_cauchy_stress_MPa"], resumed["element_cauchy_stress_MPa"])
    assert math.dist(reference["support_reaction_N"], resumed["support_reaction_N"]) <= 1e-8
    assert reference["applied_force_N"] == resumed["applied_force_N"]
    assert displacement <= 1e-11 and reactions <= 1e-8 and stress <= 1e-7

    complete = directory / "already-complete.json"
    stdout = run(executable, directory, "already-complete", [source, complete, "--restart", resumed_checkpoint])
    assert not any(line.startswith("{") for line in stdout.splitlines())
    assert json.loads(complete.read_text())["history"] == reference["history"]
    assert json.loads(complete.read_text())["displacement"] == reference["displacement"]
    legacy = {key: value for key, value in stopped.items() if key not in ("displacement", "history")}
    legacy_file = write(directory / "metadata-only.json", dict(legacy, checkpoint_version=1))
    run(executable, directory, "legacy-check", ["--check-restart", source, legacy_file])
    run(executable, directory, "legacy-restart", [source, directory / "legacy-out.json", "--restart", legacy_file],
        "Metadata-only checkpoint cannot restore committed state")
    invalid = write(directory / "short.json", dict(stopped, displacement=stopped["displacement"][1:]))
    run(executable, directory, "short", [source, directory / "short-out.json", "--restart", invalid],
        "Checkpoint displacement size")
    invalid = write(directory / "bad-history.json", dict(stopped, history=stopped["history"][1:]))
    run(executable, directory, "bad-history", [source, directory / "history-out.json", "--restart", invalid],
        "Checkpoint history does not match the accepted steps")
    report = dict(interrupted_after=accepted, total_increments=100, exact_history=True,
                  displacement_max_mm=displacement, reaction_max_N=reactions, stress_max_MPa=stress)
    write(directory / "report.json", report, indent=2)
    print("PASS interrupted and uninterrupted Tet4 restart parity", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
