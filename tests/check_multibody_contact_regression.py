# SPDX-License-Identifier: MIT
"""Check Tet4 multi-body and self-contact under a common rigid transform."""

import json
from math import dist, fsum
from pathlib import Path
import sys

from check_load_steps import make_job, solve
from check_surface_contact_restart import add_fold, add_pair


def rotate(vector):
    x, y, z = vector
    return ((3 * x + 4 * z) / 5, y, (-4 * x + 3 * z) / 5)


def assembly():
    job = make_job()
    job.update(nodes=[], elements=[], dirichlet=[], loads=[],
               contact=dict(type="surface_pairs", surfaces=[], pairs=[]))
    add_pair(job, "pair-a", 5, False)
    add_pair(job, "pair-b", 8, False)
    add_fold(job)
    job["solver"].update(verify_tangent=False, relative_tolerance=1e-9)
    # The original full-load endpoint puts a fold sample at zero gap.
    # Stay off that switch when comparing discrete active counts.
    job["load_steps"] = [dict(increments=2, curve=[[0, 0], [1, 0.99]])]
    return job


def transformed(job):
    shift = (-2.25, 0.75, 3.5)
    nodes = [tuple(a + b for a, b in zip(rotate(node), shift)) for node in job["nodes"]]
    directions = [[0.0] * 3 for _ in nodes]
    for row in job["dirichlet"]:
        directions[row["node"]][row["component"]] = row["value"]
    constraints = [dict(node=node, component=d, value=value)
                   for node, direction in enumerate(directions) for d, value in enumerate(rotate(direction))]
    return dict(job, nodes=nodes, dirichlet=constraints)


def without_contact(job):
    return {key: value for key, value in job.items() if key != "contact"}


def contact_balance(result, reference, nodes):
    # Removing contact under identical prescribed motion cancels bulk forces.
    # Compare the resulting independently assembled support forces by side.
    expected = {(row["node"], row["component"]): row["value"] for row in reference["reactions"]}
    delta = {(row["node"], row["component"]): row["value"] - expected[row["node"], row["component"]]
             for row in result["reactions"]}
    fold_slave = [i for i in range(16, len(nodes)) if nodes[i][2] >= 0.04]
    fold_master = [i for i in range(16, len(nodes)) if nodes[i][2] <= 0]
    groups = ((range(4, 8), range(4)), (range(12, 16), range(8, 12)), (fold_slave, fold_master))
    error = 0.0
    for pair, (slave, master) in zip(result["contact_interfaces"], groups, strict=True):
        for side, rows in (("slave", slave), ("master", master)):
            net = [fsum(delta[node, d] for node in rows) for d in range(3)]
            error = max(error, dist(net, [-v for v in pair[f"{side}_force_N"]]))
    overall = [fsum(delta[node, d] for node in range(len(nodes))) for d in range(3)]
    return error, dist(overall, (0, 0, 0))


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    job = assembly()
    rotated = transformed(job)
    base = solve(executable, directory, "cpu", job)
    moved = solve(executable, directory, "cpu-rotated", rotated)
    assert all(result["device"] == "cpu" and result["contact_type"] == "surface_pairs"
               for result in (base, moved))
    disabled = solve(executable, directory, "cpu-no-contact", without_contact(job))
    disabled_moved = solve(executable, directory, "cpu-rotated-no-contact", without_contact(rotated))
    balances = [contact_balance(result, reference, job["nodes"])
                for result, reference in ((base, disabled), (moved, disabled_moved))]
    force_error = gap_error = pressure_error = 0.0
    active_points = {}
    for before, after in zip(base["contact_interfaces"], moved["contact_interfaces"], strict=True):
        assert before["id"] == after["id"]
        active_points[before["id"]] = [before["active_points"], after["active_points"]]
        assert dist(before["slave_force_N"], (0, 0, 0)) > 0
        gap_error = max(gap_error, abs(before["min_gap_mm"] - after["min_gap_mm"]))
        pressure_error = max(pressure_error, abs(before["max_pressure_MPa"] - after["max_pressure_MPa"]))
        for field in ("slave_force_N", "master_force_N"):
            force_error = max(force_error, dist(rotate(before[field]), after[field]))
    report = dict(actual_assembly_backend=base["device"],
                  active_points_base_rotated=active_points,
                  slave_force_magnitudes_N={p["id"]: dist(p["slave_force_N"], (0, 0, 0))
                                            for p in base["contact_interfaces"]},
                  max_side_balance_error_N=max(pair[0] for pair in balances),
                  max_assembly_balance_error_N=max(pair[1] for pair in balances),
                  max_rotated_force_error_N=force_error, max_rotated_gap_error_mm=gap_error,
                  max_rotated_pressure_error_MPa=pressure_error)
    print(json.dumps(report), flush=True)
    assert max(max(pair) for pair in balances) <= 1e-9, "assembled contact reactions fail balance"
    assert all(a == b and a > 0 for a, b in active_points.values()), "rigid transform changed active contacts"
    assert force_error <= 1e-9 and gap_error <= 1e-10 and pressure_error <= 1e-9, "contact is not objective"
    print("PASS CPU multi-body and self-contact balance and objectivity")


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
