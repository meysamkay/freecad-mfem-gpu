# SPDX-License-Identifier: MIT
"""Check drained Biot consolidation against the confined Terzaghi series."""

import copy
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples"))
from generate import block

EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
YOUNG, POISSON = 1000., 0.25
MODULUS = YOUNG * (1 - POISSON) / ((1 + POISSON) * (1 - 2 * POISSON))
LOAD, MOBILITY = 12., 0.00025  # MPa, mm²/(MPa s)
WIDTH = 0.125  # mm
MAX_ERROR = 0.018  # fine-grid error relative to undrained pressure or final settlement
BALANCE_TOL = 1e-10  # mm³
PARITY_TOL = {"pressure_MPa": 1e-8, "displacement_mm": 1e-10, "drained_total_mm3": 1e-10}


def column(layers, dt, alpha=1., storage=0.):
    cube = block(1, mode="none")
    xyz = [[WIDTH * x, WIDTH * y, z / layers] for z in range(layers + 1)
           for y in range(2) for x in range(2)]
    ids = [100 + 3 * row for row in range(len(xyz))]
    midpoints, cells = {}, []
    for k in range(layers):
        for cell in cube["elements"]:
            corners = [i + 4 * k for i in cell]
            tet = corners[:]
            for a, b in EDGES:
                edge = tuple(sorted((corners[a], corners[b])))
                if edge not in midpoints:
                    midpoints[edge] = len(xyz)
                    xyz.append([(u + v) / 2 for u, v in zip(xyz[edge[0]], xyz[edge[1]])])
                    ids.append(100 + 3 * len(ids))
                tet.append(midpoints[edge])
            cells.append(dict(type="tet10", nodes=tet, region=7))

    # Each top Tri6 carries pressure on half the cross section. For constant traction
    # the P2 corner integrals vanish and each midside receives one third.
    top = [i for i, p in enumerate(xyz) if p[2] == 1.]
    loads = []
    for cell in cells[-6:]:
        tet = cell["nodes"]
        corners = [i for i in range(4) if tet[i] in top]
        if len(corners) == 3:
            loads.extend(dict(node=tet[4 + slot], component=2, value=-LOAD * WIDTH**2 / 6)
                         for slot, (a, b) in enumerate(EDGES) if a in corners and b in corners)
    assert math.isclose(math.fsum(row["value"] for row in loads), -LOAD * WIDTH**2)
    pressure = alpha * LOAD / (MODULUS * storage + alpha**2)
    return dict(
        schema_version=2, units="mm_N_MPa", nodes=xyz, node_ids=ids, elements=cells,
        material=dict(young_modulus=YOUNG, poisson_ratio=POISSON), loads=loads,
        dirichlet=[dict(node=i, component=d, value=0.) for i, p in enumerate(xyz)
                   for d in range(3) if d < 2 or p[2] == 0.],
        consolidation=dict(biot_coefficient=alpha, storage_per_MPa=storage,
                           mobility_mm2_per_MPa_s=MOBILITY, time_step_s=dt,
                           increments=round(0.6 / dt), initial_pressure_MPa=pressure,
                           drained_rows=list(range(4 * layers, 4 * layers + 4))),
    )


def fixture_jobs():
    return {"terzaghi-coarse": column(8, 0.02),
            "terzaghi-fine": column(16, 0.01),
            "terzaghi-storage": column(16, 0.01, alpha=0.8, storage=0.0004)}


def run(exe, backend, out, name, error=None):
    source, target = out / f"{name}.job.json", out / f"{name}.{backend}.json"
    proc = subprocess.run([exe, backend, source, target], capture_output=True, text=True, timeout=120)
    if error is not None:
        assert proc.returncode == 1 and error in proc.stderr, proc.stderr
        return None
    if proc.returncode:
        raise RuntimeError(f"{name} {backend} exited {proc.returncode}\n{proc.stderr}")
    result = json.loads(target.read_text())
    assert result["backend"] == backend
    assert result["stage_backend"] == dict(assembly_and_constraints="cpu", state_and_output="cpu",
                                           block_action=backend, history_action=backend,
                                           linear_solve="cpu+cuda" if backend == "cuda" else "cpu")
    return result


def exact(z, t, diffusivity):
    """Normalized pressure and depth average for an impermeable base and drained top."""
    if t == 0.:
        return 1., 1.
    terms = [(2 * k + 1, math.exp(-((2 * k + 1) * math.pi / 2)**2 * diffusivity * t))
             for k in range(30)]
    pressure = 4 / math.pi * math.fsum((-1)**k * math.cos(m * math.pi * z / 2) * term / m
                                      for k, (m, term) in enumerate(terms))
    mean = 8 / math.pi**2 * math.fsum(term / m**2 for m, term in terms)
    return pressure, mean


def verify(job, result, tolerance):
    props = job["consolidation"]
    alpha, storage = props["biot_coefficient"], props["storage_per_MPa"]
    initial = props["initial_pressure_MPa"]
    diffusivity = MOBILITY / (storage + alpha**2 / MODULUS)
    z = {i: p[2] for i, p in zip(job["node_ids"], job["nodes"], strict=True)}
    pressure_ids = result["pressure_node_ids"]
    pressure_rows = {i: row for row, i in enumerate(pressure_ids)}
    corners = {job["node_ids"][i] for cell in job["elements"] for i in cell["nodes"][:4]}
    local_pressure = [[pressure_rows[job["node_ids"][i]] for i in cell["nodes"][:4]]
                      for cell in job["elements"]]
    assert set(pressure_ids) == corners and len(pressure_ids) == len(corners)
    assert result["node_ids"] == job["node_ids"]
    pe = se = balance = 0.
    area = WIDTH**2
    assert len(result["frames"]) == props["increments"] + 1
    assert all(p == initial for p in result["frames"][0]["pressure_MPa"])
    for step, frame in enumerate(result["frames"]):
        t = frame["time_s"]
        assert t == step * props["time_step_s"]
        ux = frame["displacement_mm"]
        # The analytically integrated surface loads also give the surface
        # average of the settlement. P1 means are the four corner values.
        actual = math.fsum(row["value"] * ux[row["node"]][2] for row in job["loads"]) / (LOAD * area)
        if step == 0:
            initial_settlement = actual
        pressure = frame["pressure_MPa"]
        average = math.fsum(pressure[i] for cell in local_pressure for i in cell) / (4 * len(local_pressure))
        expelled = area * (alpha * (actual - initial_settlement) + storage * (initial - average))
        balance = max(balance, abs(frame["fluid_balance_mm3"]), abs(expelled - frame["drained_total_mm3"]))
        if step:
            assert all(p == 0. for i, p in zip(pressure_ids, frame["pressure_MPa"]) if z[i] == 1.)
            assert frame["drained_increment_mm3"] >= -1e-12
        if t != 0. and t + 1e-10 < 0.12:
            continue
        mean = exact(0., t, diffusivity)[1]
        reference_settlement = (LOAD - alpha * initial * mean) / MODULUS
        pe = max(pe, *(abs(p / initial - exact(z[pid], t, diffusivity)[0])
                       for pid, p in zip(pressure_ids, frame["pressure_MPa"], strict=True)))
        se = max(se, abs(actual - reference_settlement) / (LOAD / MODULUS))
    assert pe < tolerance and se < tolerance and balance < BALANCE_TOL, (pe, se, balance)
    return pe, se, balance, actual, reference_settlement


def parity(native, cpu):
    assert native["node_ids"] == cpu["node_ids"] and native["pressure_node_ids"] == cpu["pressure_node_ids"]
    dp = du = dq = 0.
    for a, b in zip(native["frames"], cpu["frames"], strict=True):
        assert a["time_s"] == b["time_s"]
        dp = max(dp, *(abs(p - q) for p, q in zip(a["pressure_MPa"], b["pressure_MPa"], strict=True)))
        du = max(du, *(abs(x - y) for u, v in zip(a["displacement_mm"], b["displacement_mm"], strict=True)
                       for x, y in zip(u, v, strict=True)))
        dq = max(dq, abs(a["drained_total_mm3"] - b["drained_total_mm3"]))
    for (field, limit), error in zip(PARITY_TOL.items(), (dp, du, dq), strict=True):
        assert error < limit, (field, error, limit)
    print(f"CPU/CUDA differences {dp:.3g} MPa, {du:.3g} mm, {dq:.3g} mm³")


def main(exe, backend, out):
    errors = []
    for name, job in fixture_jobs().items():
        if backend == "cpu":
            (out / f"{name}.job.json").write_text(json.dumps(job, indent=2) + "\n")
        result = run(exe, backend, out, name)
        pe, se, mass_error, settlement, reference = verify(job, result, 0.035 if name.endswith("coarse") else MAX_ERROR)
        print(f"{name} {backend}: pressure/settlement errors {pe:.4%}/{se:.4%}, "
              f"fluid balance {mass_error:.3g} mm³, final settlement {settlement:.9g} mm "
              f"(reference {reference:.9g} mm); stages {result['stage_backend']}.", flush=True)
        errors.append((pe, se))
        if backend == "cuda":
            parity(result, json.loads((out / f"{name}.cpu.json").read_text()))
    assert all(fine < 0.8 * coarse for fine, coarse in zip(errors[1], errors[0], strict=True))
    if backend == "cpu":
        invalid = copy.deepcopy(job)
        invalid["consolidation"]["drained_rows"] = [len(invalid["nodes"]) - 1]
        (out / "midside-drain.job.json").write_text(json.dumps(invalid))
        run(exe, backend, out, "midside-drain", "Drain rows must be distinct P1 corner rows")
    print(f"PASS {backend} mixed Terzaghi pressure, settlement and fluid balance")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), sys.argv[2], Path(sys.argv[3]).resolve())
