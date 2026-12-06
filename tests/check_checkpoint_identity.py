"""Exercise persistent checkpoint identity and validation-only restart preflight."""

from copy import deepcopy
import json
from os.path import relpath
from pathlib import Path
import re
import subprocess
import sys

from check_load_steps import make_job


def write(path, data, **options):
    path.write_text(json.dumps(data, **options) + "\n")
    return path


def run(executable, directory, name, args, error=None):
    proc = subprocess.run([executable, *args], capture_output=True, text=True, timeout=60)
    (directory / f"{name}.log").write_text(proc.stdout + proc.stderr)
    if error:
        assert proc.returncode == 2 and error in json.loads(proc.stderr)["error"], proc
    else:
        assert proc.returncode == 0, proc
    return proc.stdout


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    job = make_job()
    original = write(output / "model.json", job)
    saved = output / "latest.json"
    run(executable, output, "solve", [original, output / "result.json", "--checkpoint", saved])
    checkpoint = json.loads(saved.read_text())
    assert checkpoint["checkpoint_version"] == 2
    assert checkpoint["accepted_increments"] == 8 and checkpoint["load_factor"] == -0.5
    for key in ("mesh_hash", "model_hash"):
        assert re.fullmatch(r"[0-9a-f]{32}", checkpoint[key])
    assert checkpoint["checkpoint_id"] == f'{checkpoint["model_hash"]}:8'
    for tag, path in (
        ("match", original),
        ("reformatted", write(output / "reformatted.json", job, indent=2, sort_keys=True)),
        ("device", write(output / "other-device.json", dict(job, device="cuda"))),
    ):
        payload = json.loads(run(executable, output, tag, ["--check-restart", path, saved]))
        metadata = {key: value for key, value in checkpoint.items() if key not in ("displacement", "history")}
        assert payload == dict(metadata, status="compatible")
    repeat = output / "repeat.json"
    run(executable, output, "repeat", [original, output / "repeat-result.json", "--checkpoint", repeat])
    assert repeat.read_bytes() == saved.read_bytes()

    changed = deepcopy(job)
    changed["nodes"][1][0] += 0.001
    alternate = write(output / "changed-nodes.json", changed)
    run(executable, output, "changed-nodes", ["--check-restart", alternate, saved], "mesh hash")
    changed = deepcopy(job)
    changed["elements"][0].reverse()
    alternate = write(output / "changed-connectivity.json", changed)
    run(executable, output, "changed-connectivity", ["--check-restart", alternate, saved], "mesh hash")
    changed = deepcopy(job)
    changed["material"]["young_modulus"] = 1100
    alternate = write(output / "changed-material.json", changed)
    run(executable, output, "changed-material", ["--check-restart", alternate, saved], "model hash")
    changed = deepcopy(job)
    changed["load_steps"][-1]["curve"][-1][1] = -0.25
    alternate = write(output / "changed-schedule.json", changed)
    run(executable, output, "changed-schedule", ["--check-restart", alternate, saved], "model hash")
    tampered = write(output / "tampered.json", dict(checkpoint, load_factor=1))
    run(executable, output, "tampered", ["--check-restart", original, tampered], "ID or load factor")
    malformed = output / "malformed.json"
    malformed.write_bytes(saved.read_bytes() + b"junk")
    run(executable, output, "malformed", ["--check-restart", original, malformed], "parse error")

    # An inversion after the first equilibrium must leave the accepted checkpoint readable.
    failing = deepcopy(job)
    failing["load_steps"] = [dict(increments=1, curve=[[0, 0], [1, 0.5]]),
                             dict(increments=1, curve=[[0, 0.5], [1, -100]])]
    failure_input = write(output / "inversion.json", failing)
    previous = output / "last-accepted.json"
    run(executable, output, "inversion", [failure_input, output / "failed.json", "--checkpoint", previous],
        "Prescribed increment inverted an element")
    accepted = json.loads(run(executable, output, "last-accepted", ["--check-restart", failure_input, previous]))
    assert accepted["accepted_increments"] == 1 and accepted["load_factor"] == 0.5
    before = saved.read_bytes()
    run(executable, output, "aliased-output", [original, saved, "--checkpoint", saved], "must differ")
    assert saved.read_bytes() == before
    new_output = output / "aliased-new.json"
    run(executable, output, "aliased-new-output", [original, new_output, "--checkpoint", relpath(new_output)],
        "must differ")
    assert not new_output.exists()
    run(executable, output, "bad-arguments", ["--check-restart", saved], "Usage:")
    assert saved.read_bytes() == before
    assert not list(output.glob("*.tmp.*"))
    print("PASS stable checkpoint ID, compatible model, mesh mismatch and accepted-only persistence")


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
