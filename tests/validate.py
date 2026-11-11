"""Analytic, equilibrium, nonlinear failure and CPU/CUDA regression validation."""

import json, math, subprocess, sys, time, copy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples"))
from generate import block

OUT = ROOT / "results/validation"
OUT.mkdir(parents=True, exist_ok=True)
EXE = Path(
    sys.argv[1] if len(sys.argv) > 1 else ROOT / "build-cpu/mfem-solid"
).resolve()
DEVICES = sys.argv[2:] or ["cpu"]


def run(job, name, device="cpu", success=True):
    job = copy.deepcopy(job)
    job["device"] = device
    path = OUT / (name + "-" + device)
    path.with_suffix(".job.json").write_text(json.dumps(job))
    start = time.perf_counter()
    p = subprocess.run(
        [
            str(EXE),
            str(path.with_suffix(".job.json")),
            str(path.with_suffix(".result.json")),
        ],
        capture_output=True,
        text=True,
        timeout=120,
    )
    path.with_suffix(".log").write_text(p.stdout + p.stderr)
    result = json.loads(path.with_suffix(".result.json").read_text())
    assert (p.returncode == 0) == success, (name, result)
    assert result["status"] == ("converged" if success else "failed"), result
    result["process_seconds"] = time.perf_counter() - start
    return result


def bisect(f, a, b):
    assert f(a) * f(b) < 0
    for _ in range(100):
        c = (a + b) / 2
        if f(a) * f(c) <= 0:
            b = c
        else:
            a = c
    return (a + b) / 2


def response(s):
    mu = 1000 / 2.6
    lam = 1000 * 0.3 / (1.3 * 0.4)
    t = bisect(lambda t: mu * (t * t - 1) + lam * math.log(s * t * t), 0.2, 2.0)
    return t, mu * s + (lam * math.log(s * t * t) - mu) / s


def displacement_error(job, r, stretch):
    return max(
        abs(u[c] - (stretch[c] - 1) * p[c])
        for p, u in zip(job["nodes"], r["displacement"])
        for c in range(3)
    )


summary = {}
for device in DEVICES:
    records = {}
    for mode in ("patch", "tension", "contact"):
        j = block(mode=mode)
        j["solver"]["verify_tangent"] = True
        r = run(j, mode, device)
        assert r["min_J"] > 0
        assert r["tangent_relative_error"] < 1e-7, r["tangent_relative_error"]
        if mode == "patch":
            err = displacement_error(j, r, [1.2, 1, 1])
            assert err < 1e-8, err
            records[mode] = {
                "max_displacement_error_mm": err,
                "wall_seconds": r["wall_seconds"],
            }
        elif mode == "tension":
            lateral, P = response(1.2)
            err = displacement_error(j, r, [1.2, lateral, lateral])
            assert err < 1e-7, err
            right = sum(
                b["value"]
                for b in r["reactions"]
                if b["component"] == 0 and j["nodes"][b["node"]][0] == 1
            )
            assert abs(right - P) < 1e-5, (right, P)
            records[mode] = {
                "max_displacement_error_mm": err,
                "reaction_N": right,
                "analytic_reaction_N": P,
                "wall_seconds": r["wall_seconds"],
            }
        else:
            p = bisect(lambda p: response(0.9 + p)[1] + 100000 * p, 0, 0.05)
            assert abs(r["max_penetration_mm"] - p) < 1e-8, (r["max_penetration_mm"], p)
            balance = max(
                abs(a + b + c)
                for a, b, c in zip(
                    r["support_reaction_N"], r["contact_force_N"], r["applied_force_N"]
                )
            )
            assert balance < 1e-6, balance
            records[mode] = {
                "penetration_mm": r["max_penetration_mm"],
                "analytic_penetration_mm": p,
                "balance_error_N": balance,
                "contact_force_N": r["contact_force_N"][2],
                "wall_seconds": r["wall_seconds"],
            }
        records[mode]["tangent_relative_error"] = r["tangent_relative_error"]
        if mode == "tension":
            sigma = P / (lateral * lateral)
            assert (
                max(abs(row[0] - sigma) for row in r["nodal_cauchy_stress_MPa"]) < 1e-5
            )
        if device != "cpu" and "cpu" in DEVICES:
            cpu = json.loads((OUT / (mode + "-cpu.result.json")).read_text())
            diff = max(
                abs(a - b)
                for u, v in zip(cpu["displacement"], r["displacement"])
                for a, b in zip(u, v)
            )
            assert diff < 1e-8, diff
            records[mode]["cpu_gpu_max_difference_mm"] = diff
    # Small-strain limit: E*epsilon for uniaxial tension.
    j = block(mode="tension", stretch=1.000001)
    r = run(j, "small-strain", device)
    reaction = sum(
        b["value"]
        for b in r["reactions"]
        if b["component"] == 0 and j["nodes"][b["node"]][0] == 1
    )
    assert abs(reaction / 0.001 - 1) < 2e-5, reaction
    records["small_strain"] = {"reaction_N": reaction, "linear_limit_N": 0.001}
    # Objectivity: a finite rigid rotation must have zero strain/stress.
    j = block(mode="patch")
    angle = 0.3
    for b in j["dirichlet"]:
        x, y, z = j["nodes"][b["node"]]
        rotated = [
            math.cos(angle) * x - math.sin(angle) * y,
            math.sin(angle) * x + math.cos(angle) * y,
            z,
        ]
        b["value"] = rotated[b["component"]] - [x, y, z][b["component"]]
    r = run(j, "rigid-rotation", device)
    stress = max(abs(x) for row in r["element_cauchy_stress_MPa"] for x in row)
    assert stress < 1e-6, stress
    records["rigid_rotation"] = {"max_stress_MPa": stress}
    # Force control exercises exported loads and a nonlinear equilibrium solve.
    j = block(mode="tension")
    j["dirichlet"] = [
        b
        for b in j["dirichlet"]
        if not (b["component"] == 0 and j["nodes"][b["node"]][0] == 1)
    ]
    sys.path.insert(0, str(ROOT / "addon"))
    from mfem_freecad.bridge import surface_weights

    w = surface_weights(
        j["nodes"], j["elements"], {n for n, p in enumerate(j["nodes"]) if p[0] == 1}
    )
    lateral, P = response(1.2)
    j["loads"] = [dict(node=n, component=0, value=P * a) for n, a in w.items()]
    r = run(j, "force-control", device)
    err = displacement_error(j, r, [1.2, lateral, lateral])
    assert err < 1e-7, err
    records["force_control"] = {"max_displacement_error_mm": err}
    pens = []
    for k in (10000.0, 100000.0, 1000000.0):
        r = run(block(mode="contact", penalty=k), "penalty-" + str(int(k)), device)
        pens.append(r["max_penetration_mm"])
    assert pens[0] > pens[1] > pens[2]
    records["penalty_sweep"] = {
        "penalties_N_per_mm3": [1e4, 1e5, 1e6],
        "penetrations_mm": pens,
    }
    failures = {}
    for name, edit in [
        ("bad-version", lambda j: j.update(schema_version=9)),
        ("bad-device", lambda j: j.update(device="bogus")),
        ("bad-material", lambda j: j["material"].update(poisson_ratio=0.5)),
        ("nonconvergence", lambda j: j["solver"].update(max_newton=1)),
        ("bad-node", lambda j: j["elements"][0].__setitem__(0, 99999)),
    ]:
        j = block()
        edit(j)
        if name == "bad-device":
            r = run(j, name, "bogus", False)
        else:
            r = run(j, name, device, False)
        failures[name] = r["error"]
    records["failures"] = failures
    summary[device] = records
(OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
