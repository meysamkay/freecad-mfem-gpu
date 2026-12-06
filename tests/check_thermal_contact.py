# SPDX-License-Identifier: MIT
"""Drive the CPU thermal CLI through closing, compression and reopening."""

import copy
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
from mfem_freecad.gmsh_tet10 import OUTWARD_FACES

STATES = [
    dict(gap_mm=0.075, pressure_MPa=0.),
    dict(gap_mm=0., pressure_MPa=0.),
    dict(gap_mm=-0.01, pressure_MPa=2.),
    dict(gap_mm=0.15, pressure_MPa=0.),
]
EXPECTED_CONDUCTANCE = [0.0005, 0.002, 0.008, 0.]


def build(slab):
    count = len(slab["nodes_mm"])
    left = slab["nodes_mm"]
    right = [[x + 1.1, y, z] for x, y, z in left]
    cells = slab["tet10"]
    hot_faces = slab["convection_tri6"]
    cold_faces = [[cell[i] for i in slots] for cell in cells for slots in OUTWARD_FACES
                  if all(left[cell[i]][0] == 0. for i in slots[:3])]
    assert len(hot_faces) == len(cold_faces) == 2

    def key(face):
        return sorted(left[i][1:] for i in face[:3])

    # Three-point Gauss-Legendre under a Duffy map to each unit right
    # triangle. The face integration includes its 0.5 mm² physical area.
    gauss = [(0.5, 4 / 9), *[(0.5 + sign * math.sqrt(3 / 5) / 2, 5 / 18) for sign in (-1, 1)]]
    pairs = []
    for first in hot_faces:
        second = next(face for face in cold_faces if key(face) == key(first))
        samples = []
        for (a, wa), (b, wb) in itertools.product(gauss, repeat=2):
            u, v = a, (1 - a) * b
            bary = dict(zip((tuple(left[i][1:]) for i in first[:3]), (1 - u - v, u, v)))
            other_uv = [bary[tuple(left[i][1:])] for i in second[1:3]]
            samples.append(dict(first_uv=[u, v], second_uv=other_uv,
                                area_weight_mm2=(1 - a) * wa * wb, states=STATES))
        pairs.append(dict(first_tri6=first, second_tri6=[i + count for i in second], samples=samples,
                          law=dict(touching_W_per_mm2_K=0.002, cutoff_mm=0.1,
                                   slope_W_per_mm2_K_MPa=0.003)))
    job = dict(slab, nodes_mm=left + right, node_ids=list(range(1, 2 * count + 1)),
               tet10=cells + [[i + count for i in cell] for cell in cells],
               convection_tri6=[[i + count for i in face] for face in hot_faces],
               increments=len(STATES), time_step_s=1., thermal_contact=pairs)
    return job, count


def run(exe, out, name, job, error=None):
    source, target = out / f"{name}.job.json", out / f"{name}.result.json"
    source.write_text(json.dumps(job))
    process = subprocess.run([exe, source, target], capture_output=True, text=True, timeout=30)
    (out / f"{name}.log").write_text(process.stdout + process.stderr)
    if error is not None:
        assert process.returncode == 1 and error in process.stderr, process.stderr
        assert not target.exists()
        return None
    assert process.returncode == 0, process.stderr
    result = json.loads(target.read_text())
    assert result["backend"] == "cpu"
    return result["frames"]


def flow(frame):
    data = frame["thermal_contact"]
    return tuple(sum(pair[field] for pair in data)
                 for field in ("first_outward_W", "second_outward_W", "conductance_W_per_K"))


def set_state(job, index):
    steady = copy.deepcopy(job)
    steady.update(increments=1, time_step_s=0.)
    for pair in steady["thermal_contact"]:
        for sample in pair["samples"]:
            sample["states"] = [sample["states"][index]]
    return steady


def main(exe, out):
    slab = json.loads((out / "first_reopen/thermal.job.json").read_text())
    job, count = build(slab)
    frames = run(exe, out, "closing-opening", job)
    assert len(frames) == len(STATES)
    balance = 0.
    body_balance = 0.
    conductance_error = 0.
    flux_error = 0.
    previous = [job["initial_K"]] * count
    current_fluxes = []
    for step, (frame, g) in enumerate(zip(frames, EXPECTED_CONDUCTANCE, strict=True), 1):
        assert frame["time_s"] == step
        first, second, g_actual = flow(frame)
        current_fluxes.append(first)
        balance = max(balance, abs(first + second))
        conductance_error = max(conductance_error, abs(g_actual - g))
        # Independent integral of the cold-side storage and convection.
        # The affine Tet10 mean uses -1/20 at corners and 1/5 at midsides.
        t = frame["temperature_K"]
        cold = t[count:]
        storage = job["capacity_J_per_mm3_K"] * sum(
            sum((cold[i - count] - previous[i - count]) * (-0.05 if n < 4 else 0.2)
                for n, i in enumerate(cell)) / 6
            for cell in job["tet10"][len(slab["tet10"]):]) / job["time_step_s"]
        convection = job["convection_W_per_mm2_K"] * sum(
            (sum(t[i] - job["ambient_K"] for i in face[3:]) / 3) * 0.5
            for face in job["convection_tri6"])
        body_balance = max(body_balance, abs(storage + convection + second))
        previous = cold

        steady, = run(exe, out, f"steady-{step}", set_state(job, step - 1))
        steady_first, steady_second, _ = flow(steady)
        # Series resistances for the two 1 mm blocks, the interface,
        # and the terminal convection film, each with area 1 mm².
        exact = (job["prescribed_K"] - job["ambient_K"]) / (
            2 / job["conductivity_W_per_mm_K"] + 1 / g + 1 / job["convection_W_per_mm2_K"]) if g else 0.
        flux_error = max(flux_error, abs(steady_first - exact), abs(steady_second + exact))
    assert 0. < current_fluxes[0] < current_fluxes[1] < current_fluxes[2]
    assert current_fluxes[-1] == 0. and flow(frames[-1]) == (0., 0., 0.)
    assert balance < 1e-13 and body_balance < 1e-11 and flux_error < 1e-11 and conductance_error < 1e-14

    connected = set_state(job, 1)
    connected["convection_tri6"] = []
    connected["convection_W_per_mm2_K"] = 0.
    uniform, = run(exe, out, "connected-without-convection", connected)
    assert max(abs(t - job["prescribed_K"]) for t in uniform["temperature_K"]) < 1e-8
    disconnected = set_state(job, 3)
    disconnected["convection_tri6"] = []
    run(exe, out, "open-unanchored", disconnected, "Steady thermal component has no prescribed temperature")
    bad = copy.deepcopy(connected)
    bad["thermal_contact"][0]["samples"][0]["states"] = [dict(gap_mm=0.02, pressure_MPa=1.)]
    run(exe, out, "pressure-at-open-gap", bad, "pressure must be compressive and zero at a positive gap")
    bad = copy.deepcopy(connected)
    bad["thermal_contact"][0]["samples"][0]["states"] *= 2
    run(exe, out, "wrong-state-count", bad, "one state or one state per increment")

    print("Closing, touching, compression, reopening heat rates (W): "
          + ", ".join(f"{q:.9g}" for q in current_fluxes))
    print(f"Max interface imbalance {balance:.3g} W; cold-body energy balance {body_balance:.3g} W; "
          f"steady analytical flux error {flux_error:.3g} W; conductance error {conductance_error:.3g} W/K.")
    print("PASS pressure/gap-dependent thermal contact and opening/closing heat balance")


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
