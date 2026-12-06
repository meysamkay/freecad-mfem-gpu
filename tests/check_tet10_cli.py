"""Manufactured small-strain solution on exact quadratic geometry through the CPU CLI."""

import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
from generate import block

EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
AMPLITUDE = 0.01
YOUNG, POISSON = 1000.0, 0.3


def quadrature():
    # Eight-point Gauss-Legendre on each Duffy cube coordinate. The resulting rule
    # integrates both the consistent load and the squared polynomial error exactly.
    positive = ((0.1834346424956498, 0.3626837833783620),
                (0.5255324099163290, 0.3137066458778873),
                (0.7966664774136267, 0.2223810344533745),
                (0.9602898564975363, 0.1012285362903763))
    points = [((1 + sign * x) * 0.5, w * 0.5) for x, w in positive for sign in (-1, 1)]
    for a, wa in points:
        for b, wb in points:
            for c, wc in points:
                r, s, t = a, (1 - a) * b, (1 - a) * (1 - b) * c
                lam = (1 - r - s - t, r, s, t)
                shape = tuple(x * (2 * x - 1) for x in lam)
                shape += tuple(4 * lam[i] * lam[j] for i, j in EDGES)
                yield wa * wb * wc * (1 - a)**2 * (1 - b), shape


def manufactured_job(n, mass):
    mesh = block(n, mode="none")
    parameters = mesh["nodes"]
    midsides = {}
    connectivity = []
    for corners in mesh["elements"]:
        tet = list(corners)
        for i, j in EDGES:
            a, b = sorted((corners[i], corners[j]))
            if (a, b) not in midsides:
                midsides[a, b] = len(parameters)
                parameters.append([(x + y) / 2 for x, y in zip(parameters[a], parameters[b])])
            tet.append(midsides[a, b])
        connectivity.append(tet)

    # The quadratic map is exact on each element and has unit determinant in cube coordinates.
    nodes = [[x, y, z - x * y / 4] for x, y, z in parameters]
    loads = [0.0] * len(nodes)
    # u=(A*z^3,0,0), div u=0, so -div sigma=(-6*mu*A*z,0,0).
    scale = -6.0 * (YOUNG / (2 * (1 + POISSON))) * AMPLITUDE / n**3
    for tet in connectivity:
        heights = [nodes[i][2] for i in tet]
        for i, row in zip(tet, mass):
            loads[i] += scale * sum(m * z for m, z in zip(row, heights))
    boundary = [i for i, point in enumerate(parameters) if any(p in (0, 1) for p in point)]
    return dict(
        schema_version=2, units="mm_N_MPa", device="cpu", nodes=nodes,
        elements=[dict(type="tet10", nodes=tet, region=7) for tet in connectivity],
        material=dict(young_modulus=YOUNG, poisson_ratio=POISSON),
        dirichlet=[dict(node=i, component=c, value=AMPLITUDE * nodes[i][2]**3 if c == 0 else 0.0)
                   for i in boundary for c in range(3)],
        loads=[dict(node=i, component=0, value=value) for i, value in enumerate(loads)],
    )


def displacement_error(job, displacement, n, rule):
    error = 0.0
    for element in job["elements"]:
        ids = element["nodes"]
        fields = [(*displacement[i], job["nodes"][i][2]) for i in ids]
        for weight, shape in rule:
            ux = uy = uz = z = 0.0
            for value, (x, y, w, height) in zip(shape, fields):
                ux += value * x
                uy += value * y
                uz += value * w
                z += value * height
            error += weight * ((ux - AMPLITUDE * z**3)**2 + uy**2 + uz**2)
    return math.sqrt(error / n**3)


def run(executable, output, name, job, error=None):
    source = output / f"{name}.job.json"
    target = output / f"{name}.result.json"
    source.write_text(json.dumps(job))
    process = subprocess.run([executable, source, target], capture_output=True, text=True, timeout=120)
    (output / f"{name}.log").write_text(process.stdout + process.stderr)
    result = json.loads(target.read_text())
    assert result["schema_version"] == 2, result
    if error:
        assert process.returncode == 2 and result["status"] == "failed" and error in result["error"], result
    else:
        assert process.returncode == 0 and result["status"] == "converged" and result["device"] == "cpu", result
    return result


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    rule = list(quadrature())
    mass = [[sum(weight * shape[i] * shape[j] for weight, shape in rule) for j in range(10)]
            for i in range(10)]
    errors = []
    for n in (2, 4, 8):
        job = manufactured_job(n, mass)
        result = run(executable, output, f"n{n}", job)
        displacement = result["displacement"]
        assert result["nodes"] == len(displacement) == len(job["nodes"])
        assert all(displacement[d["node"]][d["component"]] == d["value"] for d in job["dirichlet"])
        balance = math.hypot(*(a + b for a, b in zip(result["support_reaction_N"], result["applied_force_N"])))
        assert balance < 1e-8, balance
        errors.append(displacement_error(job, displacement, n, rule))
        print(f"n={n}, elements={result['elements']}, L2 displacement error={errors[-1]:.8g} mm, "
              f"force imbalance={balance:.3g} N", flush=True)
    orders = [math.log2(a / b) for a, b in zip(errors, errors[1:])]
    assert min(orders) >= 2.7, orders
    print("PASS: refinement orders", ", ".join(f"{order:.4f}" for order in orders))

    job = manufactured_job(2, mass)
    capabilities = json.loads(subprocess.check_output([executable, "--capabilities"], text=True))
    if not capabilities["tet10_cuda_compiled"]:
        run(executable, output, "cuda", dict(job, device="cuda"), "built without CUDA")
    run(executable, output, "contact", dict(job, contact={}), "does not support contact")
    run(executable, output, "iteration-limit", dict(job, solver={"max_linear": 1}), "did not converge")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
