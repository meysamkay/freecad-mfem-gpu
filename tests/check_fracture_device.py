# SPDX-License-Identifier: MIT
"""Check fracture histories and compare native CUDA against staged CPU data."""

import copy
import json
import math
from pathlib import Path
import subprocess
import sys

SITES = 129
ENERGY_TOL = 1e-11
VALUE_TOLERANCE = {
    "traction_MPa": 1e-11,
    "tangent_MPa_per_mm": 1e-10,
    "damage": 1e-12,
    "max_opening_mm": 1e-12,
    "position_mm": 1e-12,
    "direction": 1e-12,
    "kink_rad": 1e-12,
    "hoop_intensity_MPa_sqrt_mm": 1e-11,
    "trial_stored_energy_N_mm": ENERGY_TOL,
    "trial_dissipated_energy_N_mm": ENERGY_TOL,
}


def job_data():
    zero = [[0., 0.]] * 3
    paths = [
        (True, 0., zero),
        (True, 0.012, [[39., 0.], [1., 1.], [1., -1.]]),
        (True, 0.17, [[45., 0.], [40., 40.], [40., -40.]]),
        (False, 0.5, [[55., 0.]] * 3),
        (True, 0.065, zero),
        (True, -0.02, zero),
        (True, 0.19, zero),
        (True, 0.4, [[40., 0.], [0., 0.], [0., 0.]]),
        (True, 0.05, zero),
    ]
    return dict(
        schema="mfem_fracture_batch_v1",
        cohesive=dict(stiffness_MPa_per_mm=1000., strength_MPa=12., fracture_energy_N_per_mm=2.4,
                      areas_mm2=[0.02 + (i % 7) * 0.001 for i in range(SITES)]),
        cracks=dict(toughness_MPa_sqrt_mm=40., step_mm=0.2,
                    tips=[dict(position_mm=[x, 0.], direction=[1., 0.]) for x in (0., 3., -3.)]),
        increments=[dict(accept=accept, stress_intensity_MPa_sqrt_mm=k,
                         openings_mm=[u + 0.002 * (i % 11) if u in (0.17, 0.065, 0.19) else u
                                      for i in range(SITES)])
                    for accept, u, k in paths],
    )


def run(exe, backend, source, target, problem=None):
    proc = subprocess.run([exe, backend, source, target], capture_output=True, text=True, timeout=60)
    if problem:
        assert proc.returncode == 1 and problem in proc.stderr and not target.exists(), proc.stderr
        return None
    if proc.returncode:
        raise RuntimeError(f"{backend} exited {proc.returncode}\n{proc.stderr}")
    result = json.loads(target.read_text())
    assert result["schema"] == "mfem_fracture_batch_result_v1" and result["backend"] == backend
    assert result["stage_backend"] == dict(cohesive_update=backend, crack_advance=backend,
                                           packing_commit_output="cpu")
    assert result["cohesive_batches"] == result["growth_batches"] == 9
    return result


def verify(job, result):
    frames = result["attempts"]
    assert len(frames) == 9
    assert [f["accepted_steps"] for f in frames] == [1, 2, 3, 3, 4, 5, 6, 7, 8]
    partial, rejected, unload, closure, _, failed, reopened = frames[2:]
    assert not rejected["accepted"] and all(f["accepted"] for i, f in enumerate(frames) if i != 3)
    assert [row["max_opening_mm"] for row in unload["trial_cohesive_sites"]] ==         job["increments"][2]["openings_mm"]
    assert all(row["damage"] == 1. for row in rejected["trial_cohesive_sites"])
    assert all(row["traction_MPa"] == 0. for row in closure["trial_cohesive_sites"])
    areas = job["cohesive"]["areas_mm2"]
    dissipated_ref = math.fsum(area * 2.4 * (opening - 0.012) / 0.388 for area, opening in
                               zip(areas, job["increments"][2]["openings_mm"], strict=True))
    for frame in (partial, unload, closure):
        assert abs(frame["trial_dissipated_energy_N_mm"] - dissipated_ref) < ENERGY_TOL
    for frame in (failed, reopened):
        assert frame["trial_stored_energy_N_mm"] == 0.
        assert abs(frame["trial_dissipated_energy_N_mm"] - math.fsum(areas) * 2.4) < ENERGY_TOL
        assert all(row["traction_MPa"] == 0. and row["damage"] == 1.
                   for row in frame["trial_cohesive_sites"])
    for trial_tip, restored_tip, committed_tip in zip(
            rejected["trial_crack_tips"], unload["trial_crack_tips"], partial["trial_crack_tips"], strict=True):
        assert trial_tip["advanced"] and not restored_tip["advanced"]
        assert trial_tip["position_mm"] != committed_tip["position_mm"]
        assert restored_tip["position_mm"] == committed_tip["position_mm"]
    final = failed["trial_crack_tips"]
    assert [r["advanced"] for r in final] == [True, False, False]
    endpoint_error = max(math.dist(tip["position_mm"], expected)
                         for tip, expected in zip(final, ((0.4, 0.), (3.12, -0.16), (-2.88, 0.16)), strict=True))
    assert endpoint_error < 1e-12
    return failed["trial_dissipated_energy_N_mm"], endpoint_error


def parity(device, cpu):
    errors = dict.fromkeys(VALUE_TOLERANCE, 0.)

    def compare(a, b, field=""):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for key in a:
                compare(a[key], b[key], key)
        elif isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                compare(x, y, field)
        elif field in errors:
            errors[field] = max(errors[field], abs(a - b))
        else:
            assert a == b, field

    compare(device["attempts"], cpu["attempts"])
    for field, tolerance in VALUE_TOLERANCE.items():
        assert errors[field] < tolerance, (field, errors[field], tolerance)
    print("CPU/CUDA max errors " + ", ".join(f"{key}={value:.3g}" for key, value in errors.items()))


def main(exe, backend, out):
    source = out / "fracture.job.json"
    job = job_data()
    if backend == "cpu":
        source.write_text(json.dumps(job, indent=2) + "\n")
    result = run(exe, backend, source, out / f"fracture.{backend}.json")
    energy, endpoint_error = verify(job, result)
    print(f"Dissipated {energy:.9g} N mm, maximum analytical crack-tip error {endpoint_error:.3g} mm.")
    print(f"Stage backends {result['stage_backend']}, cohesive and growth batches "
          f"{result['cohesive_batches']}/{result['growth_batches']}.")
    if backend == "cuda":
        parity(result, json.loads((out / "fracture.cpu.json").read_text()))
    else:
        bad = copy.deepcopy(job)
        bad["increments"][0]["stress_intensity_MPa_sqrt_mm"][1] = [-1., 0.]
        invalid = out / "invalid-fracture.job.json"
        invalid.write_text(json.dumps(bad))
        run(exe, backend, invalid, out / "invalid.result.json", "Invalid crack-growth trial")
    print(f"PASS {backend} cohesive energy and crack-tip result histories")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), sys.argv[2], Path(sys.argv[3]).resolve())
