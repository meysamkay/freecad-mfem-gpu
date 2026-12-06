"""Verify consistent Tet10 gravity loads on a two-density hanging bar."""

import copy
import json
import math
from pathlib import Path
import sys

from check_tet10_cli import EDGES, block, run


WIDTH, LENGTH = 10.0, 100.0  # mm
YOUNG = 1000.0  # MPa
GRAVITY = 9810.0  # mm/s²
DENSITIES = (7800.0, 2700.0)  # kg/m³, bottom then top
FORCE_TOL, DISPLACEMENT_TOL = 1e-9, 1e-10


def hanging_bar():
    mesh = block(n=2, mode="none")
    nodes = [[WIDTH*x, WIDTH*y, LENGTH*z] for x, y, z in mesh["nodes"]]
    midsides, elements = {}, []
    for corners in mesh["elements"]:
        region = 7 if max(nodes[i][2] for i in corners) <= LENGTH / 2 else 11
        tet = list(corners)
        for i, j in EDGES:
            a, b = sorted((corners[i], corners[j]))
            if (a, b) not in midsides:
                midsides[a, b] = len(nodes)
                nodes.append([(x + y) / 2 for x, y in zip(nodes[a], nodes[b])])
            tet.append(midsides[a, b])
        elements.append(dict(type="tet10", nodes=tet, region=region))
    return dict(
        schema_version=2, units="mm_N_MPa", nodes=nodes, elements=elements,
        region_materials=[dict(region=i, young_modulus=YOUNG, poisson_ratio=0.0,
                               density_kg_per_m3=density)
                          for i, density in zip((7, 11), DENSITIES)],
        body_acceleration_mm_per_s2=[0.0, 0.0, -GRAVITY],
        dirichlet=[dict(node=i, component=d, value=0.0) for i, point in enumerate(nodes)
                   if point[2] == LENGTH for d in range(3)],
    )


def check_forces(result, expected_body, expected_load):
    error = max(math.dist(result[key], expected) for key, expected in (
        ("body_force_N", expected_body), ("applied_force_N", expected_load),
        ("support_reaction_N", tuple(-value for value in expected_load)),
    ))
    assert error <= FORCE_TOL, error
    return error


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    job = hanging_bar()
    result = run(executable, output, "layered-gravity", job)
    half_volume_m3 = (WIDTH * 1e-3)**2 * LENGTH * 0.5e-3
    weight = sum(DENSITIES) * half_volume_m3 * (GRAVITY / 1000)
    force_error = check_forces(result, (0, 0, -weight), (0, 0, -weight))

    b_bottom, b_top = (rho * (GRAVITY / 1000) / 1e9 for rho in DENSITIES)

    def primitive(z):
        """Integral of the exact axial strain with a traction-free bottom."""
        return (b_bottom*z*z + (b_top - b_bottom)*max(z - LENGTH / 2, 0)**2) / (2 * YOUNG)

    displacement_error = max(math.dist(u, (0, 0, primitive(z) - primitive(LENGTH)))
                             for (_, _, z), u in zip(job["nodes"], result["displacement"], strict=True))
    assert displacement_error <= DISPLACEMENT_TOL, displacement_error

    homogeneous = copy.deepcopy(job)
    homogeneous["material"] = dict(young_modulus=YOUNG, poisson_ratio=0.0, density_kg_per_m3=1000.0)
    del homogeneous["region_materials"]
    acceleration = homogeneous["body_acceleration_mm_per_s2"] = [120.0, -240.0, -GRAVITY]
    homogeneous["loads"] = [dict(node=0, component=2, value=-0.125)]
    uniform_body = tuple(2 * half_volume_m3 * a for a in acceleration)
    homogeneous_error = check_forces(
        run(executable, output, "uniform-plus-nodal", homogeneous),
        uniform_body, (*uniform_body[:2], uniform_body[2] - 0.125),
    )

    missing = copy.deepcopy(job)
    del missing["region_materials"][1]["density_kg_per_m3"]
    run(executable, output, "missing-density", missing, "density_kg_per_m3 for region 11")
    invalid = copy.deepcopy(job)
    invalid["region_materials"][0]["density_kg_per_m3"] = -1
    run(executable, output, "negative-density", invalid, "density_kg_per_m3 must be finite and nonnegative")
    run(executable, output, "bad-acceleration", dict(job, body_acceleration_mm_per_s2=[0, 0]),
        "must have three components")
    report = dict(weight_N=weight, support_reaction_N=result["support_reaction_N"],
                  max_force_error_N=force_error, max_nodal_displacement_error_mm=displacement_error,
                  homogeneous_force_error_N=homogeneous_error, force_tolerance_N=FORCE_TOL,
                  displacement_tolerance_mm=DISPLACEMENT_TOL)
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS Tet10 hanging bar gravity", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
