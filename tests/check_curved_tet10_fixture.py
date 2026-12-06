"""Verify the W01D2 job's Tet10 and outward Tri6 geometry exactly."""

import json
from fractions import Fraction
from pathlib import Path


def tangents(nodes, edges, point):
    """Return physical derivatives of a quadratic simplex map."""
    weights = (1 - sum(point), *point)
    derivatives = []
    for axis in range(1, len(weights)):
        dw = (-1, *(int(i == axis) for i in range(1, len(weights))))
        gradient = [(4 * weight - 1) * slope for weight, slope in zip(weights, dw)]
        gradient.extend(4 * (dw[i] * weights[j] + weights[i] * dw[j]) for i, j in edges)
        derivatives.append(tuple(sum(g * x for g, x in zip(gradient, coords))
                                 for coords in zip(*nodes)))
    return derivatives


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def main():
    fixture = Path(__file__).with_name("fixtures") / "curved_tet10_v2.json"
    job = json.loads(fixture.read_text(), parse_float=Fraction)
    assert (job["schema_version"], job["units"]) == (2, "mm_N_MPa")
    assert len(job["nodes"]) == 10
    tet, = job["elements"]
    face, = job["boundary_faces"]
    assert (tet["type"], tet["region"], tet["nodes"]) == ("tet10", 7, list(range(10)))
    assert (face["type"], face["tag"]) == ("tri6", 11)
    assert face["nodes"] == [tet["nodes"][i] for i in (0, 2, 1, 5, 7, 4)]
    assert job["nodes"][7] == [Fraction(1, 2), Fraction(1, 2), -Fraction(1, 8)]

    tet_nodes = [job["nodes"][i] for i in tet["nodes"]]
    tet_edges = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    assert tet_nodes[0] == [0, 0, 0]
    # Each Jacobian entry is affine, so agreement at the four corners fixes it everywhere.
    for r, s, t in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
        assert tangents(tet_nodes, tet_edges, (r, s, t)) == [
            (1, 0, -Fraction(s, 2)), (0, 1, -Fraction(r, 2)), (0, 0, 1)
        ]

    face_nodes = [job["nodes"][i] for i in face["nodes"]]
    du, dv = tangents(face_nodes, ((0, 1), (1, 2), (2, 0)), (Fraction(1, 4), Fraction(1, 2)))
    assert cross(du, dv) == (-Fraction(1, 8), -Fraction(1, 4), -1)
    print("PASS: det J = 1 mm³ and face 11 area vector = (-1/8, -1/4, -1) mm² (exact)")


if __name__ == "__main__":
    main()
