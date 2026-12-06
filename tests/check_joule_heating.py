# SPDX-License-Identifier: MIT
"""Verify electrical current, Joule heating and thermal sinks on one Tet10 slab."""

import copy
import json
import math
from pathlib import Path
import subprocess
import sys

from check_thermal_contact import build

SIGMA = 0.002  # S/mm
AMBIENT = 293.15  # K
CURRENT_TOL = 1e-11  # A
POWER_TOL = 1e-11  # W
TEMPERATURE_TOL = 1e-8  # K


def run(exe, output, name, job, error=None):
    source, target = output / f"{name}.job.json", output / f"{name}.result.json"
    source.write_text(json.dumps(job))
    proc = subprocess.run([exe, source, target], capture_output=True, text=True, timeout=30)
    (output / f"{name}.log").write_text(proc.stdout + proc.stderr)
    if error is not None:
        assert proc.returncode == 1 and error in proc.stderr and not target.exists(), proc.stderr
        return None
    assert proc.returncode == 0, proc.stderr
    result = json.loads(target.read_text())
    assert result["backend"] == "cpu"
    return result


def slab_check(exe, output, slab, name, low, high):
    xyz = slab["nodes_mm"]
    cold_rows = [i for i, (x, _, _) in enumerate(xyz) if x == 0.]
    hot_rows = [i for i, (x, _, _) in enumerate(xyz) if x == 1.]
    job = dict(slab, prescribed_K=AMBIENT, ambient_K=AMBIENT, initial_K=AMBIENT,
               electrical=dict(conductivity_S_per_mm=SIGMA,
                               electrodes=[dict(voltage_V=low, rows=cold_rows),
                                           dict(voltage_V=high, rows=hot_rows)]))
    result = run(exe, output, name, job)
    electrical = result["electrical"]
    voltage_drop = high - low
    current = SIGMA * voltage_drop
    heat = current * voltage_drop  # W on this 1 mm³, 1 mm-long slab
    v_error = max(abs(value - (low + voltage_drop * p[0]))
                  for value, p in zip(electrical["potential_V"], xyz, strict=True))
    i_error = max(abs(electrical["electrodes"][0]["incoming_current_A"] + current),
                  abs(electrical["electrodes"][1]["incoming_current_A"] - current),
                  abs(electrical["current_balance_A"]))
    q_error = max(abs(electrical[field] - heat)
                  for field in ("input_power_W", "joule_heat_W", "deposited_heat_W"))
    assert v_error < 1e-9 and i_error < CURRENT_TOL and q_error < POWER_TOL

    k, h = job["conductivity_W_per_mm_K"], job["convection_W_per_mm2_K"]
    # Dirichlet at x=0, convection at x=1, unit cross section and uniform source.
    # T = ambient + C*x - heat*x²/(2*k), with k*T'(1) = -h*(T(1)-ambient).
    coefficient = heat * (1 + h / (2 * k)) / (k + h)
    temperature = result["frames"][0]["temperature_K"]
    t_error = max(abs(t - (AMBIENT + coefficient * p[0] - heat * p[0]**2 / (2 * k)))
                  for t, p in zip(temperature, xyz, strict=True))
    means = [math.fsum(t - AMBIENT for t, p in zip(temperature, xyz) if p[0] == x) /
             sum(p[0] == x for p in xyz) for x in (0., 0.5, 1.)]
    conduction_out = k * (-3 * means[0] + 4 * means[1] - means[2])
    convection_out = h * sum(0.5 / 3 * sum(temperature[i] - AMBIENT for i in face[3:])
                             for face in job["convection_tri6"])
    sink_error = abs(conduction_out + convection_out - heat)
    assert t_error < TEMPERATURE_TOL and sink_error < POWER_TOL
    if voltage_drop == 0.:
        assert electrical["joule_heat_W"] == 0.
    print(f"{name}: current {electrical['electrodes'][1]['incoming_current_A']:.9g} A, heat "
          f"{electrical['joule_heat_W']:.9g} W; errors {v_error:.3g} V, {i_error:.3g} A, "
          f"{q_error:.3g} W, {t_error:.3g} K; thermal sink error {sink_error:.3g} W.")
    return job, temperature


def main(exe, output):
    source = output / "first_reopen/thermal.job.json"
    slab = json.loads(source.read_text())
    job, baseline = slab_check(exe, output, slab, "biased", 0., 2.)
    _, reversed_field = slab_check(exe, output, slab, "reversed-shifted", 103., 101.)
    assert max(abs(a - b) for a, b in zip(baseline, reversed_field, strict=True)) < TEMPERATURE_TOL
    slab_check(exe, output, slab, "same-potential", 103., 103.)

    # Harmonic potential V=xy on a unit cube. Volume average of |grad V|² is 2/3.
    varied = copy.deepcopy(job)
    electrodes = {}
    for i, (x, y, z) in enumerate(varied["nodes_mm"]):
        if any(axis in (0., 1.) for axis in (x, y, z)):
            electrodes.setdefault(x * y, []).append(i)
    varied["electrical"]["electrodes"] = [dict(voltage_V=v, rows=rows) for v, rows in electrodes.items()]
    varied_result = run(exe, output, "nonuniform", varied)["electrical"]
    varied_v_error = max(abs(phi - p[0] * p[1])
                         for phi, p in zip(varied_result["potential_V"], varied["nodes_mm"], strict=True))
    varied_q_error = abs(varied_result["joule_heat_W"] - 2 * SIGMA / 3)
    assert varied_v_error < 1e-9 and varied_q_error < POWER_TOL
    print(f"nonuniform: error {varied_v_error:.3g} V, total Joule heat error {varied_q_error:.3g} W.")

    bad = copy.deepcopy(job)
    bad["electrical"]["electrodes"][1]["rows"].append(bad["electrical"]["electrodes"][0]["rows"][0])
    run(exe, output, "shared-electrode-node", bad, "Electrical electrode rows must be unique")
    disconnected, _ = build(slab)
    disconnected["electrical"] = job["electrical"]
    run(exe, output, "floating-conductor", disconnected, "Electrical component has no prescribed voltage")
    print("PASS electrical conduction, Joule deposition and analytical slab heat balance")


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
