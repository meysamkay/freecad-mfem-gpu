"""Check the CPU curved Tri6 contact slice on the two-material Tet10 gate."""

from copy import deepcopy
import json
from math import dist
from pathlib import Path
import subprocess
import sys

from check_checkpoint_identity import run, write
from check_surface_contact_restart import read


def interfaces(result):
    return [row for row in result["history"] if "contact_interfaces" in row]


def contact(row):
    return row["contact_interfaces"][0]


def check_equilibrium(result):
    assert result["status"] == "converged" and result["device"] == "cpu"
    rows = interfaces(result)
    assert len(rows) == result["accepted_increments"]
    balance = max(max(dist(row["support_reaction_N"], (0, 0, 0)),
                      dist(contact(row)["slave_force_N"], [-v for v in contact(row)["master_force_N"]]))
                  for row in rows)
    for start, key in [(0, "master_force_N"), (10, "slave_force_N")]:
        reaction = [sum(r["value"] for r in result["reactions"]
                        if start <= r["node"] < start + 10 and r["component"] == d) for d in range(3)]
        balance = max(balance, dist(reaction, [-v for v in contact(result)[key]]))
    residual = max(row["residual_N"] for row in rows)
    assert balance <= 1e-7 and residual <= 1e-7, (balance, residual)
    return balance, residual


def check_restart(executable, directory, job):
    model = deepcopy(job)
    model.setdefault("solver", {})["record_accepted_subincrements"] = True
    # Keep a window for SIGTERM after forward sliding, before the reversal.
    model["load_steps"].insert(2, dict(increments=64, curve=[[0, 1], [1, 1]]))
    source = write(directory / "restart.job.json", model)
    reference, reference_state = directory / "restart-reference.json", directory / "restart-reference.chk.json"
    run(executable, directory, "restart-reference", [source, reference, "--checkpoint", reference_state])
    stopped, stopped_result = directory / "stopped.chk.json", directory / "stopped.json"
    with (directory / "stopped.err").open("w") as err:
        with subprocess.Popen([executable, source, stopped_result, "--checkpoint", stopped],
                              stdout=subprocess.PIPE, stderr=err, text=True) as process:
            for line in process.stdout:
                if line.startswith("{"):
                    event = json.loads(line)
                    if event["event"] == "increment_accepted" and event["step"] == 5:
                        process.terminate()
                        break
            process.communicate(timeout=30)
            assert process.returncode == 2
    assert read(stopped_result)["status"] == "cancelled"
    saved = stopped.read_bytes()
    snapshot = read(stopped)
    assert 5 <= snapshot["accepted_increments"] <= 69 and snapshot["load_factor"] == 1
    trace = snapshot["accepted_subincrements"]
    assert len(trace) == snapshot["accepted_increments"] and trace[-1]["displacement_mm"] == snapshot["displacement"]
    assert len(snapshot["contact_friction"]) == 25
    assert max(row["accumulated_slip_mm"] for row in snapshot["contact_friction"]) > 0
    assert all("anchor" in row for row in snapshot["contact_friction"])
    preflight = json.loads(run(executable, directory, "preflight", ["--check-restart", source, stopped]))
    assert preflight["status"] == "compatible" and preflight["checkpoint_id"] == snapshot["checkpoint_id"]
    assert "accepted_subincrements" not in preflight
    invalid = deepcopy(snapshot)
    invalid["contact_friction"][0]["anchor"]["uv"] = [-.1, .2]
    corrupt = write(directory / "invalid-anchor.chk.json", invalid)
    run(executable, directory, "invalid-anchor", ["--check-restart", source, corrupt],
        "Invalid checkpoint curved contact_friction state")
    resumed, resumed_state = directory / "resumed.json", directory / "resumed.chk.json"
    run(executable, directory, "resumed", [source, resumed, "--restart", stopped, "--checkpoint", resumed_state])
    expected, actual = read(reference), read(resumed)
    for value in (expected, actual):
        del value["wall_seconds"]
    assert expected == actual and reference_state.read_bytes() == resumed_state.read_bytes()
    assert saved == stopped.read_bytes()
    return snapshot["accepted_increments"]


def check_rejected_trial(executable, directory, job, compare_rollback=None):
    model = deepcopy(job)
    model["solver"] = dict(max_newton=2, absolute_tolerance=1e-4, relative_tolerance=1e-12,
                           record_accepted_subincrements=True)
    model["load_steps"] = [dict(increments=12, curve=[[0, 0], [1, .8]])]
    prefix = write(directory / "prefix.job.json", model)
    prefix_state = directory / "prefix.chk.json"
    run(executable, directory, "prefix", [prefix, directory / "prefix.json", "--checkpoint", prefix_state])
    model["load_steps"].append(dict(increments=1, curve=[[0, .8], [1, 1.6]]))
    failed_state = directory / "failed.chk.json"
    source = write(directory / "failed.job.json", model)
    run(executable, directory, "failed", [source, directory / "failed.json", "--checkpoint", failed_state],
        "Tet10 Newton iteration limit reached")
    before, after = read(prefix_state), read(failed_state)
    assert before["accepted_increments"] == after["accepted_increments"] == 12
    assert before["load_factor"] == after["load_factor"] == .8
    assert max(row["accumulated_slip_mm"] for row in before["contact_friction"]) > 0
    if compare_rollback is None:
        assert before["contact_friction"] == after["contact_friction"]
        assert before["displacement"] == after["displacement"]
    else:
        compare_rollback(before, after)
    assert len(after["accepted_subincrements"]) == 12
    assert after["accepted_subincrements"][-1]["load_factor"] == .8
    model["solver"]["max_cutbacks"] = 8
    recovered_source = write(directory / "recovered.job.json", model)
    recovered_result = directory / "recovered.json"
    stdout = run(executable, directory, "recovered", [recovered_source, recovered_result])
    events = [json.loads(line) for line in stdout.splitlines() if line.startswith("{")]
    rejected = [event for event in events if event["event"] == "increment_rejected"]
    assert rejected and all(event["accepted_increments"] == 12 and event["accepted_load_factor"] == .8
                            for event in rejected)
    assert read(recovered_result)["accepted_increments"] == 13
    return len(rejected)


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    fixture = Path(__file__).with_name("fixtures") / "curved_tet10_frictional_gate_v2.json"
    job = dict(read(fixture), analysis="nonlinear_neo_hookean")
    source = write(directory / "gate.job.json", job)
    output = directory / "gate.json"
    run(executable, directory, "gate", [source, output])
    result = read(output)
    balance, residual = check_equilibrium(result)
    rows = [contact(row) for row in interfaces(result)]
    assert len(rows) == 13 and rows[4]["active_points"] == rows[7]["active_points"] == 25
    forward, reverse = (rows[i]["tangential_slave_force_N"][0] for i in (4, 7))
    assert forward < -0.1 and reverse > 0.1
    assert rows[7]["max_slip_mm"] > rows[4]["max_slip_mm"] > 0
    assert rows[9]["active_points"] == 0 and rows[9]["slave_force_N"] == [0, 0, 0]
    assert rows[9]["max_slip_mm"] == rows[7]["max_slip_mm"]
    assert rows[11]["active_points"] > 0 and rows[11]["tangential_slave_force_N"] == [0, 0, 0]
    normal = deepcopy(job)
    normal["contact"]["pairs"][0].pop("friction")
    normal_source = write(directory / "normal.job.json", normal)
    normal_output = directory / "normal.json"
    run(executable, directory, "normal", [normal_source, normal_output])
    normal_result = read(normal_output)
    check_equilibrium(normal_result)
    effect = abs(normal_result["displacement"][17][0] - result["displacement"][17][0])
    assert effect > 1e-5, "friction did not change the free contact DOF"
    restart = check_restart(executable, directory, job)
    rejected = check_rejected_trial(executable, directory, job)
    print("PASS CPU curved Tet10 Coulomb equilibrium, reversal, rollback and restart", json.dumps(
        dict(max_force_balance_error_N=balance, max_free_residual_N=residual, forward_shear_N=forward,
             reverse_shear_N=reverse, free_dof_effect_mm=effect, restarted_from=restart, recovered_rejections=rejected)))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
