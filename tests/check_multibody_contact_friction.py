# SPDX-License-Identifier: MIT
"""Exercise Coulomb reversal, reactions and committed slip in the Tet4 CLI."""

from argparse import ArgumentParser
from copy import deepcopy
import json
from math import dist
from pathlib import Path

from check_checkpoint_identity import run, write
from check_load_steps import solve
from check_multibody_contact_regression import assembly, contact_balance, rotate, transformed, without_contact
from check_surface_contact_restart import interrupt, read


def schedule(*endpoints):
    return [dict(increments=1, curve=[[0, start], [1, end]])
            for start, end in zip((0, *endpoints), endpoints)]


def make_job():
    job = assembly()
    job["contact"]["pairs"][0]["friction"] = dict(coefficient=0.5, tangential_stiffness_MPa_per_mm=512)
    for row in job["dirichlet"]:
        if 4 <= row["node"] < 8 and row["component"] == 0:
            row["value"] = 0.04
    job["load_steps"] = schedule(0.5, 0.99, 0.5)
    return job


def accepted(result):
    return [entry["contact_interfaces"] for entry in result["history"] if "contact_interfaces" in entry]


def compare_results(reference, result):
    limits = dict(force_N=1e-9, gap_mm=1e-10, pressure_MPa=1e-9, slip_mm=1e-12, displacement_mm=1e-10)
    errors = dict.fromkeys(limits, 0.0)

    def check(key, error):
        assert error <= limits[key], (key, error, limits[key])
        errors[key] = max(errors[key], error)

    for expected, actual in zip(reference["displacement"], result["displacement"], strict=True):
        check("displacement_mm", dist(expected, actual))
    for key in ("support_reaction_N", "contact_force_N", "contact_master_force_N"):
        check("force_N", dist(reference[key], result[key]))
    for expected, actual in zip(reference["reactions"], result["reactions"], strict=True):
        assert (expected["node"], expected["component"]) == (actual["node"], actual["component"])
        check("force_N", abs(expected["value"] - actual["value"]))
    assert [row["load_factor"] for row in reference["history"] if "contact_interfaces" in row] == [
        row["load_factor"] for row in result["history"] if "contact_interfaces" in row]
    for reference_rows, result_rows in zip(accepted(reference), accepted(result), strict=True):
        for expected, actual in zip(reference_rows, result_rows, strict=True):
            assert expected["id"] == actual["id"] and expected["active_points"] == actual["active_points"]
            for key in ("slave_force_N", "master_force_N"):
                check("force_N", dist(expected[key], actual[key]))
            for field, key in (("min_gap_mm", "gap_mm"), ("max_penetration_mm", "gap_mm"),
                               ("max_pressure_MPa", "pressure_MPa"), ("max_slip_mm", "slip_mm")):
                a, b = expected.get(field), actual.get(field)
                if a is None or b is None:
                    assert a is None and b is None, (field, a, b)
                else:
                    check(key, abs(a - b))
    return errors


def compare_checkpoints(reference, result):
    for key in ("checkpoint_version", "checkpoint_id", "model_hash", "mesh_hash", "accepted_increments", "load_factor"):
        assert reference[key] == result[key], key
    assert dist(reference["displacement"], result["displacement"]) <= 1e-10
    for expected, actual in zip(reference["contact_friction"], result["contact_friction"], strict=True):
        assert expected["sample"] == actual["sample"]
        assert dist(expected["elastic_slip_mm"], actual["elastic_slip_mm"]) <= 1e-12
        assert abs(expected["accumulated_slip_mm"] - actual["accumulated_slip_mm"]) <= 1e-12
        a, b = expected.get("anchor"), actual.get("anchor")
        if a is None or b is None:
            assert a is None and b is None
        else:
            assert a["master"] == b["master"]
            assert dist(a["shape"], b["shape"]) <= 1e-10 and abs(a["gap_mm"] - b["gap_mm"]) <= 1e-10


def check_stages(result, device, free=False):
    assert result["device"] == device and result["contact_type"] == "surface_pairs"
    stages = result["stage_backends"]
    for key in ("candidate_search", "facet_projection", "normal_residual", "anchor_transport",
                "residual_scatter", "history_commit", "newton_control"):
        assert stages[key] == "cpu", stages
    assert stages["coulomb_residual"] == stages["bulk_residual"] == device, stages
    assert stages["coulomb_tangent_samples"] == (device if free else "not_run"), stages
    assert stages["bulk_tangent"] == stages["krylov_vectors"] == (device if free else "not_run"), stages
    for key in ("normal_tangent", "tangential_difference", "krylov_control"):
        assert stages[key] == ("cpu" if free else "not_run"), stages
    batches = result["contact_cuda_batches"]
    assert (batches["residual"] > 0) == (device == "cuda"), batches
    assert (batches["tangent_samples"] > 0) == (device == "cuda" and free), batches


def check_reversal(result):
    rows = [pairs[0] for pairs in accepted(result)]
    # The planar pair has constant area and gap at every quadrature point.
    # At first closure slip is zero. Both subsequent motions reach Coulomb yield.
    area = 0.55**2 / 2
    pressure = [20 * (0.12 * factor - 0.045) for factor in (0.5, 0.99, 0.5)]
    yield_slip = [0.5 * p / 512 for p in pressure]
    motion = 0.04 * (0.99 - 0.5)
    forward = motion - yield_slip[1]
    reversed_slip = forward + motion - yield_slip[1] - yield_slip[2]
    slip_errors, force_errors = [], []
    for row, p, shear, slip in zip(rows, pressure, (0, -0.5 * pressure[1], 0.5 * pressure[2]),
                                   (0, forward, reversed_slip), strict=True):
        assert row["active_points"] == 3 and row["id"] == "pair-a"
        slip_errors.append(abs(row["max_slip_mm"] - slip))
        force_errors.append(dist(row["slave_force_N"], (area * shear, 0, area * p)))
    assert max(slip_errors) <= 1e-12 and max(force_errors) <= 1e-10, rows
    return max(slip_errors), max(force_errors)


def check_rollback(executable, directory, job):
    failing = deepcopy(job)
    failing["load_steps"] = schedule(0.5, 0.99, 1.6)
    failing["solver"].update(max_cutbacks=1, adaptive=dict(min_increment=0.1, max_increment=1, growth_factor=2))
    for row in failing["dirichlet"]:
        if row["node"] == 15 and row["component"] == 2:
            row["value"] -= 0.72  # Only the final target inverts pair-b's slave.
    source = write(directory / "rollback.job.json", failing)
    accepted_checkpoint = directory / "rollback-before.chk.json"
    before_cutback = deepcopy(failing)
    before_cutback["solver"]["max_cutbacks"] = 0
    before_source = write(directory / "rollback-before.job.json", before_cutback)
    run(executable, directory, "rollback-before",
        [before_source, directory / "rollback-before.json", "--checkpoint", accepted_checkpoint],
        "Prescribed increment inverted an element")
    snapshot = read(accepted_checkpoint)
    assert snapshot["accepted_increments"] == 2
    assert snapshot["contact_friction"][0]["accumulated_slip_mm"] > 0
    checkpoint = directory / "rollback.chk.json"
    stdout = run(executable, directory, "rollback-failed",
                 [source, directory / "rollback-failed.json", "--checkpoint", checkpoint],
                 "Prescribed increment inverted an element")
    assert stdout.count('"event":"increment_rejected"') == 2
    assert "Adaptive subincrement at increment 3: fraction 0 -> 0.5" in stdout
    after = read(checkpoint)
    for field in ("accepted_increments", "load_factor", "displacement", "history", "contact_friction"):
        assert after[field] == snapshot[field]


def main(executable, directory, device, cpu_reference):
    directory.mkdir(parents=True, exist_ok=True)
    job = dict(make_job(), device=device)
    source = write(directory / "friction.job.json", job)
    result, checkpoint = directory / "friction.json", directory / "friction.chk.json"
    run(executable, directory, "friction", [source, result, "--checkpoint", checkpoint])
    base = read(result)
    check_stages(base, device)
    slip_error, shear_error = check_reversal(base)

    rotated = transformed(job)
    moved = solve(executable, directory, "rotated", rotated)
    check_stages(moved, device)
    rotation_error = 0.0
    for rows, rotated_rows in zip(accepted(base), accepted(moved), strict=True):
        for row, other in zip(rows, rotated_rows, strict=True):
            assert row["id"] == other["id"] and row["active_points"] == other["active_points"]
            if "max_slip_mm" in row:
                assert abs(row["max_slip_mm"] - other["max_slip_mm"]) <= 1e-12
            for field in ("slave_force_N", "master_force_N"):
                rotation_error = max(rotation_error, dist(rotate(row[field]), other[field]))
    assert rotation_error <= 1e-9
    assert base["contact_interfaces"][2]["active_points"] > 0
    assert all("max_slip_mm" not in row for row in base["contact_interfaces"][1:])
    balance = max(max(contact_balance(actual, solve(executable, directory, name, without_contact(model)),
                                      job["nodes"]))
                  for name, actual, model in (("bulk", base, job), ("bulk-rotated", moved, rotated)))
    assert balance <= 1e-9

    # Keep the subprocess alive beyond the interruption event using the
    # existing hold-increment pattern from the frictionless restart test.
    free = deepcopy(job)
    free["dirichlet"] = [row for row in free["dirichlet"] if (row["node"], row["component"]) != (4, 0)]
    hold = dict(increments=64, curve=[[0, 0.99], [1, 0.99]])
    history_job = dict(free, load_steps=[*job["load_steps"][:2], hold, job["load_steps"][-1]])
    history_source = write(directory / "history.job.json", history_job)
    history_result, history_checkpoint = directory / "history.json", directory / "history.chk.json"
    run(executable, directory, "history", [history_source, history_result, "--checkpoint", history_checkpoint])
    stopped = directory / "forward.chk.json"
    snapshot = interrupt(executable, history_source, directory / "stopped.json", stopped,
                         directory, "stopped", "increment_accepted")
    assert 2 <= snapshot["accepted_increments"] <= 66 and snapshot["load_factor"] == 0.99
    assert len(snapshot["contact_friction"]) == 3
    assert all(p["accumulated_slip_mm"] > 0 and "anchor" in p for p in snapshot["contact_friction"])
    run(executable, directory, "validate", ["--check-restart", history_source, stopped])
    missing = dict(snapshot)
    missing.pop("contact_friction")
    invalid = write(directory / "missing-slip.chk.json", missing)
    run(executable, directory, "validate-missing", ["--check-restart", history_source, invalid],
        "Checkpoint contact_friction state does not match the job")
    corrupt = deepcopy(snapshot)
    corrupt["contact_friction"][0]["anchor"]["master"] = 999
    invalid = write(directory / "invalid-anchor.chk.json", corrupt)
    run(executable, directory, "validate-anchor", ["--check-restart", history_source, invalid],
        "Invalid checkpoint contact_friction state")
    resumed, resumed_checkpoint = directory / "resumed.json", directory / "resumed.chk.json"
    stopped_bytes = stopped.read_bytes()
    run(executable, directory, "resume",
        [history_source, resumed, "--restart", stopped, "--checkpoint", resumed_checkpoint])
    reference, replay = read(history_result), read(resumed)
    check_stages(replay, device, free=True)
    if device == "cpu":
        for output in (reference, replay):
            del output["wall_seconds"]
        assert reference == replay and history_checkpoint.read_bytes() == resumed_checkpoint.read_bytes()
    else:
        compare_results(reference, replay)
        compare_checkpoints(read(history_checkpoint), read(resumed_checkpoint))
    assert stopped.read_bytes() == stopped_bytes
    check_rollback(executable, directory, job)

    opened = solve(executable, directory, "opening-reclosure", dict(job, load_steps=schedule(0.5, 0.99, 0.5, 0, 0.5)))
    reversal, opening, reclosure = [rows[0] for rows in accepted(opened)[2:]]
    assert opening["active_points"] == 0 and opening["slave_force_N"] == [0, 0, 0]
    assert abs(reclosure["slave_force_N"][0]) <= 1e-12
    assert reversal["max_slip_mm"] == opening["max_slip_mm"] == reclosure["max_slip_mm"]

    # A free tangential DOF makes GMRES exercise the assembled friction tangent.
    free_result = solve(executable, directory, "free-slip-dof", free)
    check_stages(free_result, device, free=True)
    normal_only = deepcopy(free)
    normal_only["contact"]["pairs"][0].pop("friction")
    normal_result = solve(executable, directory, "free-slip-frictionless", normal_only)
    if device == "cuda":
        assert normal_result["stage_backends"]["coulomb_residual"] == "not_run"
        assert normal_result["contact_cuda_batches"] == {"residual": 0, "tangent_samples": 0}
    effect = abs(free_result["displacement"][4][0] - normal_result["displacement"][4][0])
    assert effect > 1e-7 and any(row["iteration"] > 0 for row in free_result["history"])

    invalid = deepcopy(job)
    invalid["contact"]["pairs"][0]["friction"]["tangential_stiffness_MPa_per_mm"] = 0
    solve(executable, directory, "invalid-stiffness", invalid,
          "friction.tangential_stiffness_MPa_per_mm: expected a finite positive number")
    if cpu_reference:
        files = ("friction.json", "rotated.result.json", "free-slip-dof.result.json",
                 "history.json", "opening-reclosure.result.json", "free-slip-frictionless.result.json")
        parity = {}
        for path in files:
            expected = read(cpu_reference / path)
            assert expected["device"] == "cpu"
            parity[path] = compare_results(expected, read(directory / path))
        for path in ("friction.chk.json", "history.chk.json", "rollback.chk.json"):
            compare_checkpoints(read(cpu_reference / path), read(directory / path))
        if device == "cuda":
            result_from_cpu, checkpoint_from_cpu = directory / "from-cpu.json", directory / "from-cpu.chk.json"
            run(executable, directory, "restart-from-cpu",
                [history_source, result_from_cpu, "--restart", cpu_reference / "forward.chk.json",
                 "--checkpoint", checkpoint_from_cpu])
            check_stages(read(result_from_cpu), device, free=True)
            parity["restart_from_cpu"] = compare_results(read(cpu_reference / "history.json"), read(result_from_cpu))
            compare_checkpoints(read(cpu_reference / "history.chk.json"), read(checkpoint_from_cpu))
        print("CPU reference parity", json.dumps(parity))
    print("Free-DOF stage backends", json.dumps(free_result["stage_backends"]))
    print("Free-DOF CUDA batch counts", json.dumps(free_result["contact_cuda_batches"]))
    print(f"PASS integrated {device.upper()} Coulomb reversal, balance, objectivity, rollback and restart", json.dumps(
        dict(max_force_error_N=shear_error, max_slip_error_mm=slip_error, max_rotation_error_N=rotation_error,
             max_balance_error_N=balance, free_tangential_friction_effect_mm=effect)))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--cpu-reference", type=Path)
    args = parser.parse_args()
    if args.device == "cuda" and not args.cpu_reference:
        parser.error("--cpu-reference is required for CUDA parity")
    main(args.executable.resolve(), args.directory.resolve(), args.device, args.cpu_reference)
