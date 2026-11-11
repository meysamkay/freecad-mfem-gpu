"""Structured tetrahedral examples in mm, N, MPa. No third-party Python deps."""

import json, itertools
from pathlib import Path


def block(n=2, mode="tension", stretch=1.2, penalty=100000.0):
    nodes = [
        [i / n, j / n, k / n]
        for k in range(n + 1)
        for j in range(n + 1)
        for i in range(n + 1)
    ]

    def idx(i, j, k):
        return i + (n + 1) * (j + (n + 1) * k)

    cells = []
    for k, j, i in itertools.product(range(n), repeat=3):
        for perm in itertools.permutations(range(3)):
            p = [i, j, k]
            ids = [idx(*p)]
            for a in perm:
                p = p.copy()
                p[a] += 1
                ids.append(idx(*p))
            # Positive tetrahedral orientation for both FreeCAD rendering and MFEM.
            a, b, c, d = [nodes[q] for q in ids]
            x = [b[q] - a[q] for q in range(3)]
            y = [c[q] - a[q] for q in range(3)]
            z = [d[q] - a[q] for q in range(3)]
            det = (
                x[0] * (y[1] * z[2] - y[2] * z[1])
                - x[1] * (y[0] * z[2] - y[2] * z[0])
                + x[2] * (y[0] * z[1] - y[1] * z[0])
            )
            if det < 0:
                ids[1], ids[2] = ids[2], ids[1]
            cells.append(ids)
    job = dict(
        schema_version=1,
        units="mm_N_MPa",
        device="cpu",
        nodes=nodes,
        elements=cells,
        material=dict(young_modulus=1000.0, poisson_ratio=0.3),
        dirichlet=[],
        loads=[],
        solver=dict(steps=5),
    )
    bc = job["dirichlet"]
    if mode in ("tension", "patch"):
        for a, p in enumerate(nodes):
            if mode == "patch":
                if any(x in (0, 1) for x in p):
                    for c in range(3):
                        bc.append(
                            dict(
                                node=a,
                                component=c,
                                value=(stretch - 1) * p[c] if c == 0 else 0.0,
                            )
                        )
            else:
                for c in range(3):
                    if p[c] == 0:
                        bc.append(dict(node=a, component=c, value=0.0))
                if p[0] == 1:
                    bc.append(dict(node=a, component=0, value=stretch - 1))
    elif mode == "contact":
        # Sliding sides constrained by symmetry; top compresses toward plane z=0.
        for a, p in enumerate(nodes):
            for c in (0, 1):
                if p[c] == 0:
                    bc.append(dict(node=a, component=c, value=0.0))
            if p[2] == 1:
                bc.append(dict(node=a, component=2, value=-0.1))
        weights = {}
        for tet in cells:
            for face in itertools.combinations(tet, 3):
                if all(nodes[a][2] == 0 for a in face):
                    u = [nodes[face[1]][c] - nodes[face[0]][c] for c in range(3)]
                    v = [nodes[face[2]][c] - nodes[face[0]][c] for c in range(3)]
                    cross = [
                        u[1] * v[2] - u[2] * v[1],
                        u[2] * v[0] - u[0] * v[2],
                        u[0] * v[1] - u[1] * v[0],
                    ]
                    area = sum(x * x for x in cross) ** 0.5 / 2
                    for a in face:
                        weights[a] = weights.get(a, 0) + area / 3
        job["contact"] = dict(
            type="rigid_plane",
            normal=[0, 0, 1],
            offset=0.0,
            penalty=penalty,
            nodes=[dict(node=a, area=w) for a, w in weights.items()],
        )
    return job


if __name__ == "__main__":
    root = Path(__file__).parent
    for mode in ("patch", "tension", "contact"):
        (root / (mode + ".json")).write_text(
            json.dumps(block(mode=mode), indent=2) + "\n"
        )
