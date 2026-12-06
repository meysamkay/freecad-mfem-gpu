# SPDX-License-Identifier: MIT
"""Replay the pinned Tet4 baseline and check native HIP against CPU."""

import argparse
import json
import math
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def run(solver, fixture, directory, case, backend):
    job = read(fixture)
    job["device"] = backend
    job.setdefault("solver", {})["verify_tangent"] = True
    request = directory / f"{case}-{backend}.job.json"
    result = directory / f"{case}-{backend}.result.json"
    request.write_text(json.dumps(job, allow_nan=False, indent=2) + "\n", encoding="utf-8")
    proc = subprocess.run([str(solver), str(request), str(result)], capture_output=True,
                          text=True, timeout=120)
    (directory / f"{case}-{backend}.log").write_text(proc.stdout + proc.stderr, encoding="utf-8")
    return proc.returncode, read(result)


def compare(name, left, right, tolerance):
    assert len(left) == len(right) and left, name
    assert all(math.isfinite(x) for x in left) and all(math.isfinite(x) for x in right), name
    error = max(abs(a - b) for a, b in zip(left, right))
    assert math.isfinite(error) and error <= tolerance, (name, error, tolerance)
    return error


def flat(rows):
    return [value for row in rows for value in row]


def fields(cpu, hip):
    for key in ("schema_version", "units", "nodes", "elements"):
        assert hip[key] == cpu[key], key
    errors = {}
    for key, tol in (("displacement", 1e-8), ("element_cauchy_stress_MPa", 1e-5)):
        errors[key] = compare(key, flat(cpu[key]), flat(hip[key]), tol)
    for key in ("applied_force_N", "support_reaction_N", "contact_force_N", "contact_master_force_N"):
        if key in cpu:
            errors[key] = compare(key, cpu[key], hip[key], 1e-6)
    a = {(row["node"], row["component"]): row["value"] for row in cpu["reactions"]}
    b = {(row["node"], row["component"]): row["value"] for row in hip["reactions"]}
    assert a.keys() == b.keys()
    errors["reactions"] = compare("reactions", list(a.values()), [b[key] for key in a], 1e-6)
    for key in ("min_J", "max_penetration_mm"):
        errors[key] = compare(key, [cpu[key]], [hip[key]], 1e-8)
    if "deformable_contact" in cpu:
        assert cpu["deformable_contact"]["active_nodes"] == hip["deformable_contact"]["active_nodes"]
    return errors


def capabilities(solver):
    return json.loads(subprocess.check_output([str(solver), "--capabilities"], text=True))


def check(cpu_solver, hip_solver, compression, output):
    assert not capabilities(cpu_solver)["hip_tet4_baseline_compiled"]
    if hip_solver is not None:
        assert capabilities(hip_solver)["hip_tet4_baseline_compiled"]
    cases = {
        "patch": ROOT / "examples/patch.json",
        "rigid-plane": ROOT / "examples/contact.json",
        "small-sliding": compression,
    }
    for case, fixture in cases.items():
        code, cpu = run(cpu_solver, fixture, output, case, "cpu")
        assert code == 0 and cpu["status"] == "converged" and cpu["device"] == "cpu", cpu
        assert cpu["tangent_relative_error"] < 1e-6
        if case != "patch":
            assert cpu["max_penetration_mm"] > 0. and math.hypot(*cpu["contact_force_N"]) > 0.
        if hip_solver is None:
            print(f"{case}: CPU passed, tangent {cpu['tangent_relative_error']:.3g}")
            continue
        code, hip = run(hip_solver, fixture, output, case, "hip")
        assert code == 0 and hip["status"] == "converged" and hip["device"] == "hip", hip
        assert hip["tangent_relative_error"] < 1e-6
        evidence = hip["hip_baseline"]
        assert evidence["architecture"].split(":")[0] == "gfx1100" and evidence["device_name"]
        assert evidence["residual_device_verified"] is True and evidence["tangent_device_verified"] is True
        assert evidence["contact_action"] == ("not_run" if case == "patch" else "hip")
        assert evidence["control_and_result_recovery"] == "cpu"
        if case != "patch":
            assert evidence["krylov_vectors"] == "hip"
        print(f"{case}: {evidence}; max CPU/HIP differences {fields(cpu, hip)}")
    if hip_solver is not None:
        print("PASS native HIP Tet4 operator, rigid-plane and small-sliding contact parity")
    else:
        code, denied = run(cpu_solver, cases["patch"], output, "cpu-build-no-fallback", "hip")
        assert code == 2 and denied["status"] == "failed" and "built without HIP" in denied["error"]
        print("PASS CPU baseline and explicit HIP rejection on CPU build")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cpu_solver", type=Path)
    parser.add_argument("compression", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--hip-solver", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    check(args.cpu_solver.resolve(), args.hip_solver.resolve() if args.hip_solver else None,
          args.compression.resolve(), args.output.resolve())
