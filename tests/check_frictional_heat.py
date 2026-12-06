# SPDX-License-Identifier: MIT
"""Verify work-to-heat conversion for stick, sliding, reversal and opening."""

import copy
import json
import math
from pathlib import Path
import sys

from check_thermal_contact import build, run, set_state

FIRST_FRACTION = 0.3
DT = 0.25
STORAGE_TOLERANCE_J = 1e-12


def benchmark(slab, conductive):
    job, _ = build(slab)
    job.update(time_step_s=DT, prescribed_rows=[], convection_tri6=[], convection_W_per_mm2_K=0.)
    pressure, friction, stiffness = 5., 0.4, 10.
    cap = friction * pressure
    elastic_slip = 0.
    states = []
    for motion in (0.1, 0.4, -0.8):
        trial = elastic_slip + motion
        elastic_slip = max(-cap / stiffness, min(cap / stiffness, trial))
        states.append(dict(gap_mm=0., pressure_MPa=pressure,
                           frictional_dissipation_N_mm_per_mm2=cap * abs(trial - elastic_slip)))
    states.append(dict(gap_mm=0.2, pressure_MPa=0.))
    for pair in job["thermal_contact"]:
        pair["first_heat_fraction"] = FIRST_FRACTION
        pair["law"].update(touching_W_per_mm2_K=0.004 if conductive else 0.,
                           slope_W_per_mm2_K_MPa=0.)
        for sample in pair["samples"]:
            sample["states"] = states
    return job


def stored_energy(job, cells, temperatures):
    # Exact integral of the quadratic field on the unit slab's affine
    # tetrahedra. Volumes are 1/6 mm³ and the Tet10 mean has signed weights.
    initial = job["initial_K"]
    return job["capacity_J_per_mm3_K"] * math.fsum(
        math.fsum((temperatures[i] - initial) * (-0.05 if j < 4 else 0.2)
                  for j, i in enumerate(cell)) / 6
        for cell in cells)


def verify(job, frames, cells_per_body, conductive):
    # Independent reference for unit-area Coulomb sliding. Tangential
    # traction is 2 MPa, with 0, 0.3 and 0.4 mm plastic slip before opening.
    expected = [0., 0.0006, 0.0008, 0.]
    assert len(frames) == len(expected)
    previous = (0., 0.)
    peak_partition_error = peak_balance = peak_total = peak_conduction = 0.
    for step, (frame, work) in enumerate(zip(frames, expected, strict=True), 1):
        assert frame["time_s"] == DT * step
        pairs = frame["thermal_contact"]
        t = frame["temperature_K"]
        stored = (stored_energy(job, job["tet10"][:cells_per_body], t),
                  stored_energy(job, job["tet10"][cells_per_body:], t))
        outward = tuple(math.fsum(pair[key] for pair in pairs)
                        for key in ("first_outward_W", "second_outward_W"))
        friction = tuple(math.fsum(pair[key] for pair in pairs)
                         for key in ("first_friction_heat_W", "second_friction_heat_W"))
        partition = (FIRST_FRACTION * work, (1. - FIRST_FRACTION) * work)
        peak_partition_error = max(peak_partition_error, *(abs(f * DT - q)
                                   for f, q in zip(friction, partition)))
        peak_balance = max(peak_balance, *(abs(now - before + loss * DT - generated)
                           for now, before, loss, generated in zip(stored, previous, outward, partition)))
        peak_total = max(peak_total, abs(sum(stored) - math.fsum(expected[:step])))
        peak_conduction = max(peak_conduction, abs(outward[0]))
        assert abs(sum(outward)) < 1e-14
        if work == 0.:
            assert friction == (0., 0.)
        if step == len(expected):
            assert outward == (0., 0.)
        previous = stored
    assert max(peak_partition_error, peak_balance, peak_total) < STORAGE_TOLERANCE_J
    assert peak_conduction > 1e-6 if conductive else peak_conduction == 0.
    if not conductive:
        assert abs(previous[0] - 0.00042) < STORAGE_TOLERANCE_J
        assert abs(previous[1] - 0.00098) < STORAGE_TOLERANCE_J
    return previous, peak_partition_error, peak_balance, peak_total


def main(exe, out):
    slab = json.loads((out / "first_reopen/thermal.job.json").read_text())
    for conductive in (False, True):
        job = benchmark(slab, conductive)
        name = "sliding-conductive" if conductive else "sliding-insulated"
        frames = run(exe, out, name, job)
        stored, partition, balance, total = verify(job, frames, len(slab["tet10"]), conductive)
        print(f"{name}: final stored heat {stored[0]:.9g}/{stored[1]:.9g} J; "
              f"max partition error {partition:.3g} J, "
              f"per-body balance {balance:.3g} J, total balance {total:.3g} J.")

    bad = set_state(job, 1)
    run(exe, out, "friction-heat-in-steady", bad, "needs compressed contact and a positive time step")
    bad = copy.deepcopy(job)
    sample = bad["thermal_contact"][0]["samples"][0]
    sample["states"][-1]["frictional_dissipation_N_mm_per_mm2"] = 0.6
    run(exe, out, "friction-heat-while-open", bad, "needs compressed contact and a positive time step")
    bad = copy.deepcopy(job)
    sample = bad["thermal_contact"][0]["samples"][0]
    sample["states"][1]["frictional_dissipation_N_mm_per_mm2"] = -0.6
    run(exe, out, "negative-dissipation", bad, "Frictional dissipation must be nonnegative")
    bad = copy.deepcopy(job)
    bad["thermal_contact"][0]["first_heat_fraction"] = 1.2
    run(exe, out, "invalid-heat-partition", bad, "first_heat_fraction must be between zero and one")
    print("PASS accepted forward/reverse sliding work converted to conservative partitioned heat")


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
