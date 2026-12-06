"""Check the integrated Tet10 CUDA bulk slice against the adaptive CPU gate."""

import argparse
from copy import deepcopy
import json
from pathlib import Path
import subprocess

import numpy as np

from check_checkpoint_identity import run, write
from check_surface_contact_restart import read
from check_tet10_curved_contact_cli import check_rejected_trial
from check_tet10_gate_energy import audit, max_error


def histories(reference, actual, errors):
    def compare(name, a, b, tol):
        error = max_error(a, b)
        errors[name] = max(errors.get(name, 0), error)
        assert error <= tol, (name, error, tol)

    assert actual["status"] == reference["status"] == "converged"
    assert actual["accepted_increments"] == reference["accepted_increments"]
    assert actual["node_ids"] == reference["node_ids"] and actual["load_factor"] == reference["load_factor"]
    compare("final_displacement_mm", reference["displacement"], actual["displacement"], 1e-9)
    for a, b in zip(reference["reactions"], actual["reactions"], strict=True):
        assert (a["node"], a["component"]) == (b["node"], b["component"])
        compare("final_reaction_N", a["value"], b["value"], 1e-7)
    for a, b in zip(reference["accepted_subincrements"], actual["accepted_subincrements"], strict=True):
        for key in ("step", "load_step", "increment", "step_fraction", "load_factor"):
            assert a[key] == b[key], key
        compare("displacement_mm", a["displacement_mm"], b["displacement_mm"], 1e-9)
        assert [dof for dof, _ in a["reactions_N"]] == [dof for dof, _ in b["reactions_N"]]
        compare("reaction_N", [f for _, f in a["reactions_N"]], [f for _, f in b["reactions_N"]], 1e-7)
        compare("support_N", a["support_reaction_N"], b["support_reaction_N"], 1e-7)
        xa, = a["contact_interfaces"]
        xb, = b["contact_interfaces"]
        assert xa["id"] == xb["id"] and xa["active_points"] == xb["active_points"]
        for key in ("slave_force_N", "master_force_N", "tangential_slave_force_N"):
            compare(key, xa[key], xb[key], 1e-7)
        assert max_error(np.array(xb["slave_force_N"]) + xb["master_force_N"], (0, 0, 0)) <= 1e-7
        assert (xa["min_gap_mm"] is None) == (xb["min_gap_mm"] is None)
        if xa["min_gap_mm"] is not None:
            compare("min_gap_mm", xa["min_gap_mm"], xb["min_gap_mm"], 1e-9)
        compare("max_pressure_MPa", xa["max_pressure_MPa"], xb["max_pressure_MPa"], 1e-7)
        compare("max_slip_mm", xa["max_slip_mm"], xb["max_slip_mm"], 1e-9)


def interrupted(executable, directory, source, name):
    output, checkpoint = (directory / f"{name}-{suffix}.json" for suffix in ("result", "checkpoint"))
    with (directory / f"{name}.log").open("w") as log, (directory / f"{name}.err").open("w") as err:
        with subprocess.Popen([executable, source, output, "--checkpoint", checkpoint],
                              stdout=subprocess.PIPE, stderr=err, text=True) as proc:
            for line in proc.stdout:
                log.write(line)
                if line.startswith("{"):
                    event = json.loads(line)
                    if event["event"] == "increment_accepted" and event["step"] == 5:
                        proc.terminate()
                        break
            tail, _ = proc.communicate(timeout=60)
            log.write(tail)
            assert proc.returncode == 2, (name, proc.returncode)
    state = read(checkpoint)
    assert read(output)["status"] == "cancelled"
    assert 5 <= state["accepted_increments"] <= 37 and state["load_factor"] == 1
    assert len(state["contact_friction"]) == 25
    assert all("anchor" in row for row in state["contact_friction"])
    assert max(row["accumulated_slip_mm"] for row in state["contact_friction"]) > 0
    return checkpoint


def stages(result, backend, normal, coulomb):
    assert result["device"] == backend
    for key in ("bulk_residual", "bulk_tangent", "krylov_vectors"):
        assert result["stage_backends"][key] == backend
    for key in ("deformation_validation", "newton_krylov_control", "contact_search_projection",
                "contact_anchor_transport_scatter_commit"):
        assert result["stage_backends"][key] == "cpu"
    expected = backend if normal else "cpu"
    for key in ("contact_normal_residual", "contact_normal_tangent"):
        assert result["stage_backends"][key] == expected
    for key in ("contact_coulomb_residual", "contact_coulomb_tangent"):
        assert result["stage_backends"][key] == (backend if coulomb else "cpu")
    usage = dict(result["stage_usage"])
    if normal:
        assert usage.pop("host_normal_tangent_actions") == 0
        assert usage["normal_operator_residual_assemblies"] > 0 and usage["normal_operator_tangent_actions"] > 0
    if coulomb:
        assert usage.pop("host_coulomb_residual_batches") == usage.pop("host_coulomb_tangent_actions") == 0
        assert usage["coulomb_operator_residual_batches"] > 0
        plus = usage["coulomb_operator_positive_perturbation_batches"]
        minus = usage["coulomb_operator_negative_perturbation_batches"]
        assert plus > 0 and minus > 0 and usage["coulomb_operator_tangent_sample_batches"] == plus + minus
    assert all(value > 0 for value in usage.values()), usage


def compare_anchors(a, b):
    for x, y in zip(a["contact_friction"], b["contact_friction"], strict=True):
        assert x["sample"] == y["sample"] and ("anchor" in x) == ("anchor" in y)
        for key in ("elastic_slip_mm", "accumulated_slip_mm"):
            assert max_error(x[key], y[key]) <= 1e-9, (key, x, y)
        if "anchor" in x:
            for key in ("uv", "gap_mm"):
                assert max_error(x["anchor"][key], y["anchor"][key]) <= 1e-9, (key, x, y)


def compare_rollback(a, b):
    # These are two independent solves. Device scatter can sum in a different order.
    compare_anchors(a, b)
    assert max_error(a["displacement"], b["displacement"]) <= 1e-9


def solve(executable, out, name, source, restart=None):
    result, state = out / f"{name}.json", out / f"{name}.chk.json"
    arguments = [source, result, "--checkpoint", state]
    if restart:
        arguments += ["--restart", restart]
    run(executable, out, name, arguments)
    return read(result), read(state)


def main(executable, bundle, out, job_device, normal, coulomb):
    out.mkdir(parents=True, exist_ok=False)
    backend = "cuda" if job_device == "cuda" else "cpu"  # MFEM debug-device validation runs on CPU.
    gate = read(bundle / "gate.job.json")
    source = write(out / "gate.job.json", dict(gate, device=job_device))
    result, state = solve(executable, out, "gate", source)
    stages(result, backend, normal, coulomb)
    if normal:
        offset_job = deepcopy(gate)
        offset_job["device"] = job_device
        offset_job["contact"]["pairs"][0]["initial_gap_offset_mm"] = .01
        offset_source = write(out / "unsupported-offset.job.json", offset_job)
        run(executable, out, "unsupported-offset", [offset_source, out / "unsupported-offset.json"],
            "CUDA Tet10 normal contact requires zero initial gap offset")
    assert result["accepted_increments"] == 13 and len(result["accepted_subincrements"]) == 26
    assert state["accepted_subincrements"] == result["accepted_subincrements"]
    errors = {}
    histories(read(bundle / "cpu-gate.json"), result, errors)
    compare_anchors(read(bundle / "cpu-gate.chk.json"), state)
    if coulomb:
        frictionless = deepcopy(gate)
        frictionless["device"] = job_device
        frictionless["contact"]["pairs"][0].pop("friction")
        frictionless_source = write(out / "frictionless.job.json", frictionless)
        normal_only, normal_state = solve(executable, out, "frictionless", frictionless_source)
        assert normal_only["accepted_increments"] == 13
        assert normal_only["stage_backends"]["contact_normal_residual"] == backend
        assert normal_only["stage_backends"]["contact_normal_tangent"] == backend
        for key in ("contact_coulomb_residual", "contact_coulomb_tangent"):
            assert normal_only["stage_backends"][key] == "not_run"
        assert not any(key.startswith("coulomb_operator_") for key in normal_only["stage_usage"])
        assert "contact_friction" not in normal_state

    points = np.loadtxt(bundle / "quadrature.txt")
    tetra, triangle = points[points[:, 0] == 4], points[points[:, 0] == 2]
    assert len(tetra) and len(triangle) == 25
    energy = audit(gate, result, (tetra[:, 1:4], tetra[:, 4]), (triangle[:, 1:3], triangle[:, 4]))
    reference_energy = read(bundle / "cpu-energy.json")
    keys = ("bulk_energy_N_mm", "normal_energy_N_mm", "tangent_energy_N_mm",
            "friction_dissipation_N_mm", "reaction_work_N_mm", "external_work_N_mm",
            "corrected_remainder_N_mm")
    for key in keys:
        a, b = [[r[key] for r in rows] for rows in (energy, reference_energy)]
        errors[key] = max_error(a, b)
        assert errors[key] <= 1e-8 and abs(sum(a) - sum(b)) <= 1e-7, (key, errors[key])
    assert max(abs(row["corrected_remainder_N_mm"]) for row in energy) <= 5e-7
    assert abs(sum(row["corrected_remainder_N_mm"] for row in energy)) <= 2e-6
    write(out / "energy.json", energy, indent=2)

    restart_source = write(out / "restart.job.json", dict(read(bundle / "restart.job.json"), device=job_device))
    reference, reference_state = read(bundle / "cpu-restart.json"), read(bundle / "cpu-restart.chk.json")
    continuous, continuous_state = solve(executable, out, "continuous", restart_source)
    if coulomb:
        stages(continuous, backend, normal, coulomb)
    histories(reference, continuous, errors)
    compare_anchors(reference_state, continuous_state)
    partial = interrupted(executable, out, restart_source, "stopped")
    for tag, checkpoint in [("same-backend", partial), ("from-cpu", bundle / "cpu-interrupted-checkpoint.json")]:
        saved = checkpoint.read_bytes()
        resumed, resumed_state = solve(executable, out, tag, restart_source, checkpoint)
        if coulomb:
            stages(resumed, backend, normal, coulomb)
        prefix = read(checkpoint)["accepted_subincrements"]
        assert resumed["accepted_subincrements"][:len(prefix)] == prefix
        assert checkpoint.read_bytes() == saved
        histories(continuous, resumed, errors)
        compare_anchors(continuous_state, resumed_state)
    rejected = check_rejected_trial(executable, out, dict(deepcopy(gate), device=job_device),
                                    compare_rollback if normal else None)
    stage = "bulk, curved normal and Coulomb" if coulomb else "bulk and curved normal" if normal else "bulk"
    contact = "host geometry and history" if coulomb else "host Coulomb" if normal else "host curved contact"
    print(f"PASS integrated Tet10 {stage} {backend} with {contact}, energy, rollback and restart",
          json.dumps(dict(errors=errors, stage_backends=result["stage_backends"],
                          stage_usage=result["stage_usage"], recovered_rejections=rejected)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--debug-device", action="store_true", help="Use the separate CPU-only MFEM debug-device check")
    parser.add_argument("--normal", action="store_true", help="Require the integrated curved normal operator")
    parser.add_argument("--coulomb", action="store_true", help="Require both integrated contact operators")
    args = parser.parse_args()
    main(args.executable.resolve(), args.bundle.resolve(), args.output.resolve(),
         "debug" if args.debug_device else "cuda", args.normal or args.coulomb, args.coulomb)
