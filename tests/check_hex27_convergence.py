"""Compare Hex8 and Hex27 displacement convergence on a manufactured elastic problem."""

from itertools import product
import json
import math
from pathlib import Path
import sys

from check_hex8_cli import VERTICES
from check_tet10_cli import run


HEX27_SLOTS = tuple(tuple(2 * d for d in xyz) for xyz in VERTICES) + (
    (1, 0, 0), (2, 1, 0), (1, 2, 0), (0, 1, 0),
    (1, 0, 2), (2, 1, 2), (1, 2, 2), (0, 1, 2),
    (0, 0, 1), (2, 0, 1), (2, 2, 1), (0, 2, 1),
    (1, 1, 0), (1, 0, 1), (2, 1, 1), (1, 2, 1), (0, 1, 1), (1, 1, 2), (1, 1, 1),
)
YOUNG, AMPLITUDE = 1000, 0.01
GAUSS_POSITIVE = ((0.1834346424956498, 0.3626837833783620),
                  (0.5255324099163290, 0.3137066458778873),
                  (0.7966664774136267, 0.2223810344533745),
                  (0.9602898564975363, 0.1012285362903763))
GAUSS = tuple(((1 + sign * x) / 2, w / 2) for x, w in GAUSS_POSITIVE for sign in (-1, 1))


def shape_1d(degree, x):
    # Form Lagrange weights directly from the node locations.
    samples = [i / degree for i in range(degree + 1)]
    return [math.prod((x - b) / (a - b) for b in samples if b != a) for a in samples]


def mapped_x(r):
    return r + r * (1 - r) / 5


def x_geometry(degree, n, i, t):
    if degree == 2:
        r = (i + t) / n
        return mapped_x(r), (1 + (1 - 2 * r) / 5) / n
    left, right = mapped_x(i / n), mapped_x((i + 1) / n)
    return (1 - t) * left + t * right, right - left


def manufactured(degree, n):
    kind, slots = ("hex8", VERTICES) if degree == 1 else ("hex27", HEX27_SLOTS)
    count = n * degree
    points = list(product(range(count + 1), repeat=3))
    rows = {point: i for i, point in enumerate(points)}
    nodes = [(mapped_x(i / count), j / count, k / count) for i, j, k in points]
    elements, bases = [], []
    loads = [0.0] * len(nodes)
    # f_x = -div(sigma)_x = -6 E A x with nu=0. The end faces prescribe
    # u=(A x^3, 0, 0) and the four lateral faces have zero traction.
    width_integral = [sum(w * shape_1d(degree, t)[j] for t, w in GAUSS) / n
                      for j in range(degree + 1)]
    for i, j, k in product(range(n), repeat=3):
        axial = [0.0] * (degree + 1)
        for t, w in GAUSS:
            x, dx = x_geometry(degree, n, i, t)
            for a, shape in enumerate(shape_1d(degree, t)):
                axial[a] -= w * dx * shape * 6 * YOUNG * AMPLITUDE * x
        conn = [rows[i * degree + a, j * degree + b, k * degree + c] for a, b, c in slots]
        elements.append(dict(type=kind, nodes=conn, region=13))
        bases.append(i)
        for row, (a, b, c) in zip(conn, slots, strict=True):
            loads[row] += axial[a] * width_integral[b] * width_integral[c]
    dirichlet = [dict(node=row, component=c, value=AMPLITUDE * x**3 if c == 0 else 0.0)
                 for row, (x, _, _) in enumerate(nodes) if x == 0 or x == 1 for c in range(3)]
    job = dict(schema_version=2, units="mm_N_MPa", nodes=nodes, elements=elements,
               material=dict(young_modulus=YOUNG, poisson_ratio=0), dirichlet=dirichlet,
               loads=[dict(node=i, component=0, value=f) for i, f in enumerate(loads)])
    return job, bases, slots


def volume_error(degree, n, job, bases, slots, u):
    one_d = [(t, w, shape_1d(degree, t)) for t, w in GAUSS]
    rules = [(r, wr * ws * wt / n**2, [ar[a] * bs[b] * ct[c] for a, b, c in slots])
             for (r, wr, ar), (_, ws, bs), (_, wt, ct) in product(one_d, repeat=3)]
    error = 0.0
    for element, i in zip(job["elements"], bases, strict=True):
        local = [u[row] for row in element["nodes"]]
        for r, w, shape in rules:
            x, dx = x_geometry(degree, n, i, r)
            field = [sum(s * v for s, v in zip(shape, component, strict=True)) for component in zip(*local)]
            error += w * dx * math.dist(field, (AMPLITUDE * x**3, 0, 0))**2
    return math.sqrt(error)


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    series = {}
    for kind, degree in (("hex8", 1), ("hex27", 2)):
        records = []
        for n in (2, 4, 8):
            job, bases, slots = manufactured(degree, n)
            result = run(executable, output, f"{kind}-{n}", job)
            assert result["element_type"] == kind and result["operator_backend"] == "cpu_assembled"
            assert result["element_connectivity"] == [el["nodes"] for el in job["elements"]]
            assert result["element_regions"] == [13] * n**3
            assert result["node_ids"] == list(range(len(job["nodes"])))
            assert all(result["displacement"][e["node"]][e["component"]] == e["value"]
                       for e in job["dirichlet"])
            balance = math.dist(result["support_reaction_N"], (3 * YOUNG * AMPLITUDE, 0, 0))
            assert balance <= 1e-8 and math.dist(result["applied_force_N"], (-30, 0, 0)) <= 1e-10
            error = volume_error(degree, n, job, bases, slots, result["displacement"])
            records.append(dict(n=n, displacement_L2=error, reaction_error_N=balance))
        orders = [math.log2(a["displacement_L2"] / b["displacement_L2"])
                  for a, b in zip(records[:-1], records[1:], strict=True)]
        assert all(degree + 0.7 <= p <= degree + 1.3 for p in orders), (kind, orders)
        series[kind] = dict(levels=records, orders=orders)
    assert all(a["displacement_L2"] > b["displacement_L2"] for a, b in
               zip(series["hex8"]["levels"], series["hex27"]["levels"], strict=True))

    job, _, _ = manufactured(2, 1)
    # det J = (x-1/8)^2 - 1/400. It passes the validation sample grid and
    # the integration points but folds between them.
    job["nodes"] = [(x, (x - 0.125) * y + 0.05 * z, 0.05 * y + (x - 0.125) * z)
                    for x, y, z in product((0, 0.5, 1), repeat=3)]
    run(executable, output, "hex27-fold", job, "elements[0]: inverted or degenerate Hex27 Jacobian")
    (output / "report.json").write_text(json.dumps(series, indent=2) + "\n")
    print("PASS Hex27 and Hex8 manufactured convergence", json.dumps(series))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
