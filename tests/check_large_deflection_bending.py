"""Compare the nonlinear Tet4 CLI load path against a same-mesh CPU reference."""

from itertools import permutations, product
import json
import math
from pathlib import Path
import subprocess
import sys
from time import perf_counter


STEPS = 12
LENGTH_MM = 4.0
TIP_FORCE_N = 8.0
TIP_TOL_MM = 1e-7
ENERGY_TOL_N_MM = 1e-6


def subtract(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def determinant(edges):
    return math.fsum(a * b for a, b in zip(edges[0], cross(edges[1], edges[2]), strict=True))


def edges(nodes, cell):
    return [subtract(nodes[i], nodes[cell[0]]) for i in cell[1:]]


def make_job(backend):
    nx, ny, nz = 12, 3, 3
    lattice = list(product(range(nx + 1), range(ny + 1), range(nz + 1)))
    index = {p: i for i, p in enumerate(lattice)}
    nodes = [(LENGTH_MM * i / nx, j / ny, k / nz) for i, j, k in lattice]
    cells = []
    for corner in product(range(nx), range(ny), range(nz)):
        for order in permutations(range(3)):
            point = list(corner)
            cell = [index[corner]]
            for axis in order:
                point[axis] += 1
                cell.append(index[tuple(point)])
            if determinant(edges(nodes, cell)) < 0:
                cell[1], cell[2] = cell[2], cell[1]
            cells.append(cell)
    tip = [i for i, x in enumerate(nodes) if x[0] == LENGTH_MM]
    fixed = [dict(node=i, component=c, value=0.0)
             for i, x in enumerate(nodes) if x[0] == 0.0 for c in range(3)]
    loads = [dict(node=i, component=2, value=-TIP_FORCE_N / len(tip)) for i in tip]
    load_steps = [dict(increments=1, curve=[[0.0, k / STEPS], [1.0, (k + 1) / STEPS]])
                  for k in range(STEPS)]
    return dict(schema_version=1, units="mm_N_MPa", nodes=nodes, elements=cells, device=backend,
                material=dict(young_modulus=1000.0, poisson_ratio=0.3), dirichlet=fixed, loads=loads,
                solver=dict(relative_tolerance=1e-10, absolute_tolerance=1e-9),
                load_steps=load_steps), tip


def strain_energy(job, displacement):
    """Independent element integral from the reference and current vertex positions."""
    material = job["material"]
    young, nu = material["young_modulus"], material["poisson_ratio"]
    mu = young / (2 * (1 + nu))
    lame = young * nu / ((1 + nu) * (1 - 2 * nu))
    nodes = job["nodes"]
    current = [[x + u for x, u in zip(p, v, strict=True)]
               for p, v in zip(nodes, displacement, strict=True)]
    energy = []
    for cell in job["elements"]:
        reference_edges = edges(nodes, cell)
        current_edges = edges(current, cell)
        volume_times_six = determinant(reference_edges)
        log_j = math.log(determinant(current_edges) / volume_times_six)
        dual = [cross(reference_edges[(i + 1) % 3], reference_edges[(i + 2) % 3]) for i in range(3)]
        norm_squared = math.fsum(
            (math.fsum(current_edges[a][i] * dual[a][j] for a in range(3))
             / volume_times_six) ** 2 for i in range(3) for j in range(3))
        density = 0.5 * mu * (norm_squared - 3 - 2 * log_j) + 0.5 * lame * log_j**2
        energy.append(density * volume_times_six / 6)
    return math.fsum(energy)


def run(executable, output, job, steps):
    backend = job["device"]
    base = output / f"{backend}-{steps:02d}"
    source = base.with_suffix(".job.json")
    target = base.with_suffix(".result.json")
    source.write_text(json.dumps(dict(job, load_steps=job["load_steps"][:steps])) + "\n")
    start = perf_counter()
    proc = subprocess.run([executable, source, target], capture_output=True, text=True, timeout=180)
    elapsed = perf_counter() - start
    base.with_suffix(".log").write_text(proc.stdout + proc.stderr)
    if proc.returncode:
        raise RuntimeError(target.read_text() if target.exists() else proc.stderr)
    result = json.loads(target.read_text())
    assert result["status"] == "converged" and result["device"] == backend
    configuration = next(line for line in proc.stdout.splitlines()
                         if line.startswith("Device configuration: "))
    assert configuration.split(": ", 1)[1].split(",")[0] == backend, configuration
    messages = (json.loads(line) for line in proc.stdout.splitlines() if line.startswith("{"))
    events = [message for message in messages
              if message.get("event") in ("increment_accepted", "increment_rejected")]
    assert [event["event"] for event in events] == ["increment_accepted"] * steps
    assert [event["accepted_load_factor"] for event in events] == [
        step / STEPS for step in range(1, steps + 1)]
    return result, elapsed, configuration


def main(executable, output, backend, reference_path=None):
    if backend not in ("cpu", "cuda") or (backend == "cuda" and reference_path is None):
        raise ValueError("CUDA requires a CPU reference report")
    output.mkdir(parents=True, exist_ok=True)
    job, tip = make_job(backend)
    full, elapsed, configuration = run(executable, output, job, STEPS)
    full_history = {entry["step"]: entry for entry in full["history"]}
    path = [dict(load_N=0.0, tip_drop_mm=0.0, energy_N_mm=0.0, external_work_N_mm=0.0)]
    for step in range(1, STEPS + 1):
        state = full if step == STEPS else run(executable, output, job, step)[0]
        loads = state["applied_force_N"]
        load = TIP_FORCE_N * (step / STEPS)
        assert abs(load + loads[2]) <= 1e-12
        balance = math.hypot(*(a + b for a, b in zip(loads, state["support_reaction_N"], strict=True)))
        assert balance <= 1e-7 and state["min_J"] > 0.9, (step, balance, state["min_J"])
        final = state["history"][-1]
        assert final["step"] == step and final["load_factor"] == step / STEPS
        assert 0 <= final["residual_N"] <= 2e-9
        assert abs(final["residual_N"] - full_history[step]["residual_N"]) <= 1e-8
        displacement = state["displacement"]
        assert all(displacement[d["node"]][d["component"]] == d["value"] for d in job["dirichlet"])
        drop = -math.fsum(displacement[i][2] for i in tip) / len(tip)
        energy = strain_energy(job, displacement)
        previous = path[-1]
        work = (previous["external_work_N_mm"] +
                0.5 * (previous["load_N"] + load) * (drop - previous["tip_drop_mm"]))
        assert drop > previous["tip_drop_mm"] and energy > previous["energy_N_mm"]
        path.append(dict(load_N=load, tip_drop_mm=drop, energy_N_mm=energy, external_work_N_mm=work,
                         free_residual_N=final["residual_N"], min_J=state["min_J"], balance_N=balance))
    end = path[-1]
    linear_tip_drop = STEPS * path[1]["tip_drop_mm"]
    nonlinearity = abs(end["tip_drop_mm"] - linear_tip_drop) / linear_tip_drop
    work_error = max(abs(p["energy_N_mm"] - p["external_work_N_mm"]) / p["energy_N_mm"]
                     for p in path[1:])
    assert end["tip_drop_mm"] > 1.0 and nonlinearity > 0.05, (end, nonlinearity)
    assert work_error <= 0.02, work_error
    assert math.isfinite(full["wall_seconds"]) and full["wall_seconds"] > 0
    report = dict(backend=backend, configuration=configuration, nodes=len(job["nodes"]),
                  elements=len(job["elements"]), path=path, nonlinear_tip_change=nonlinearity,
                  max_relative_work_error=work_error, solver_wall_seconds=full["wall_seconds"],
                  process_wall_seconds=elapsed)
    if reference_path is not None:
        reference = json.loads(reference_path.read_text())
        assert reference["backend"] == "cpu"
        pairs = list(zip(reference["path"], path, strict=True))
        assert all(a["load_N"] == b["load_N"] for a, b in pairs)
        tip_error = max(abs(a["tip_drop_mm"] - b["tip_drop_mm"]) for a, b in pairs)
        energy_error = max(abs(a["energy_N_mm"] - b["energy_N_mm"]) for a, b in pairs)
        assert tip_error <= TIP_TOL_MM and energy_error <= ENERGY_TOL_N_MM, (tip_error, energy_error)
        report["cpu_comparison"] = dict(max_tip_error_mm=tip_error, max_energy_error_N_mm=energy_error,
                                        tip_tolerance_mm=TIP_TOL_MM, energy_tolerance_N_mm=ENERGY_TOL_N_MM)
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"PASS {backend} large-deflection bending", json.dumps(report))


if __name__ == "__main__":
    args = sys.argv[1:]
    try:
        main(Path(args[0]).resolve(), Path(args[1]).resolve(), args[2],
             Path(args[3]).resolve() if len(args) == 4 else None)
    except RuntimeError as error:
        print(error, file=sys.stderr)
        sys.exit(2)
