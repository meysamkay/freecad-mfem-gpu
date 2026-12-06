"""Check committed Tet4 contact histories across a real cutback and interruption."""

from itertools import permutations
import json
import math
from pathlib import Path
import subprocess
import sys

from check_checkpoint_identity import run, write
from check_load_steps import make_job


def add_tet(job, nodes):
    a, b, c, d = (job["nodes"][i] for i in nodes)
    u, v, w = ([p[j] - a[j] for j in range(3)] for p in (b, c, d))
    det = sum(u[j] * (v[(j + 1) % 3] * w[(j + 2) % 3] -
                      v[(j + 2) % 3] * w[(j + 1) % 3]) for j in range(3))
    assert det != 0
    if det < 0:
        nodes[1], nodes[2] = nodes[2], nodes[1]
    job["elements"].append(nodes)
    return len(job["elements"]) - 1


def prescribe(job, node, dz, free=False):
    for component in range(2 if free else 3):
        job["dirichlet"].append(dict(node=node, component=component, value=dz if component == 2 else 0))


def add_pair(job, name, x, free):
    contact = job["contact"]
    for slave in (False, True):
        z = 0.045 if slave else 0
        xy = [(0.15, 0.15), (0.7, 0.15), (0.15, 0.7)] if slave else [(0, 0), (1, 0), (0, 1)]
        nodes = [(x + a, b, z) for a, b in xy] + [(x + 0.25, 0.25, z + (1 if slave else -1))]
        start = len(job["nodes"])
        job["nodes"].extend(nodes)
        for i in range(4):
            prescribe(job, start + i, -0.12 if slave else 0, slave and free and i == 0)
        row = add_tet(job, list(range(start, start + 4)))
        role = "slave" if slave else "master"
        contact["surfaces"].append(dict(id=f"{name}-{role}", faces=[dict(element=row, face=3)]))
    contact["pairs"].append(dict(id=name, slave=f"{name}-slave", master=f"{name}-master",
                                 penalty_N_per_mm3=20, search_distance_mm=0.2))
    return start


def add_fold(job):
    # Two wings share a solid return column with conforming Tet4 cells.
    grid = ([11, 12, 13], [0, 1], [-1, 0, 0.04, 1.04])
    nodes = {}
    faces = {1: [], 2: []}
    for i, k in [(0, 0), (0, 2), (1, 0), (1, 1), (1, 2)]:
        for order in permutations(range(3)):
            index = [i, 0, k]
            rows = []
            for axis in (None, *order):
                if axis is not None:
                    index[axis] += 1
                key = tuple(index)
                if key not in nodes:
                    nodes[key] = len(job["nodes"])
                    job["nodes"].append([grid[d][key[d]] for d in range(3)])
                    prescribe(job, nodes[key], -0.12 if key[0] == 0 and key[2] >= 2 else 0)
                rows.append(nodes[key])
            row = add_tet(job, rows)
            if i == 0:
                level = 1 if k == 0 else 2
                for opposite in range(4):
                    if all(job["nodes"][node][2] == grid[2][level]
                           for a, node in enumerate(rows) if a != opposite):
                        faces[level].append(dict(element=row, face=opposite))
    assert len(faces[1]) == len(faces[2]) == 2
    # Upper wing is slave for the one-sided residual. Its normal stays opposed.
    job["contact"]["surfaces"].append(dict(id="fold", faces=faces[2] + faces[1]))
    job["contact"]["pairs"].append(dict(id="self", slave="fold", master="fold", self_contact=True,
                                        penalty_N_per_mm3=20, search_distance_mm=0.2))


def interrupt(executable, source, output, snapshot, directory, tag, trigger):
    with ((directory / f"{tag}.log").open("w") as log,
          (directory / f"{tag}.err").open("w") as err):
        with subprocess.Popen([executable, source, output, "--checkpoint", snapshot],
                              stdout=subprocess.PIPE, stderr=err, text=True) as proc:
            for line in proc.stdout:
                log.write(line)
                if line.startswith("{"):
                    event = json.loads(line)
                    if event.get("event") == trigger and event["step"] == 2:
                        proc.terminate()
                        break
            tail, _ = proc.communicate(timeout=60)
            log.write(tail)
            assert proc.returncode == 2
    assert read(output)["status"] == "cancelled"
    return read(snapshot)


def read(path):
    return json.loads(path.read_text())


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    job = make_job()
    job["contact"] = dict(type="surface_pairs", surfaces=[], pairs=[])
    free = add_pair(job, "pair-a", 5, True)
    add_pair(job, "pair-b", 8, False)
    add_fold(job)
    job["solver"].update(max_newton=2, relative_tolerance=5e-7, max_cutbacks=4, verify_tangent=False)
    job["load_steps"] = [
        dict(increments=1, curve=[[0, 0], [1, 0]]),
        dict(increments=1, curve=[[0, 0], [0.5, 0.4], [1, 1]]),
        dict(increments=64, curve=[[0, 1], [1, 0]]),
    ]
    source = write(directory / "job.json", job)
    result, saved = directory / "reference.json", directory / "reference.chk.json"
    stdout = run(executable, directory, "reference", [source, result, "--checkpoint", saved])
    assert "Newton cutback at increment 2" in stdout
    baseline = read(result)
    history = baseline["history"]
    summary = {row["step"]: row["contact_interfaces"] for row in history if "contact_interfaces" in row}
    assert len(summary) == 66 and all(p["active_points"] == 0 for p in summary[1] + summary[66])
    closed = summary[2]
    assert [p["id"] for p in closed] == ["pair-a", "pair-b", "self"]
    assert all(p["active_points"] > 0 and p["min_gap_mm"] < 0 and p["max_pressure_MPa"] > 0
               and math.dist(p["slave_force_N"], [0, 0, 0]) > 0
               and p["slave_force_N"] == [-x for x in p["master_force_N"]] for p in closed)

    # Hold the closed configuration in a second solve to inspect a free contact DOF.
    closed_job = dict(job, load_steps=job["load_steps"][:2])
    closed_source = write(directory / "closed.job.json", closed_job)
    closed_result = directory / "closed.json"
    run(executable, directory, "closed", [closed_source, closed_result])
    assert read(closed_result)["displacement"][free][2] > -0.12 + 1e-5

    # Exhaust the cutback budget on the same first rejected endpoint.
    failed_job = dict(job, solver=dict(job["solver"], max_cutbacks=0))
    failed_source = write(directory / "no-cutback.job.json", failed_job)
    failed_state = directory / "failed.chk.json"
    run(executable, directory, "no-cutback",
        [failed_source, directory / "failed.json", "--checkpoint", failed_state],
        "Newton iteration limit reached")
    failed = read(failed_state)
    assert failed["accepted_increments"] == 1 and failed["load_factor"] == 0
    assert failed["history"] == [row for row in history if row["step"] == 1]
    changed_pairs = [dict(pair, initial_gap_offset_mm=0.005) for pair in job["contact"]["pairs"]]
    changed = dict(job, contact=dict(job["contact"], pairs=changed_pairs))
    changed_source = write(directory / "changed-contact.job.json", changed)
    run(executable, directory, "changed-contact",
        ["--check-restart", changed_source, saved], "Checkpoint model hash does not match")

    baseline.pop("wall_seconds")
    interruptions = {}
    for tag, trigger in [("rejected", "increment_rejected"), ("closed-contact", "increment_accepted")]:
        stopped = directory / f"{tag}.chk.json"
        snapshot = interrupt(executable, source, directory / f"{tag}.json", stopped, directory, tag, trigger)
        accepted = snapshot["accepted_increments"]
        assert 1 <= accepted < 66
        if tag == "closed-contact":
            assert accepted >= 2 and any(p["active_points"] for p in summary[accepted])
        assert snapshot["history"] == [row for row in history if row["step"] <= accepted]
        stopped_bytes = stopped.read_bytes()
        restored, resumed = directory / f"{tag}.resumed.json", directory / f"{tag}.resumed.chk.json"
        run(executable, directory, f"{tag}-resume", [source, restored, "--restart", stopped, "--checkpoint", resumed])
        assert stopped.read_bytes() == stopped_bytes and resumed.read_bytes() == saved.read_bytes()
        replay = read(restored)
        replay.pop("wall_seconds")
        assert replay == baseline
        interruptions[tag] = accepted
    print("PASS multi-pair and self-contact restart with cutback", json.dumps(
        dict(interrupted_after=interruptions, increments=66, closed_active_points=[p["active_points"] for p in closed],
             exact_history=True, exact_checkpoint=True, rollback_step=failed["accepted_increments"])))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
