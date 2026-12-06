"""Check tagged Tet10 surface loads against closed and curved analytic references."""

import copy
import json
import math
from pathlib import Path
import sys

from check_tet10_cli import run


FORCE_TOL = 1e-9
DISPLACEMENT_TOL = 1e-11
STRESS_TOL = 1e-8
PRESSURE = 2.0


def curved_area(intervals):
    # X=(v,u,-uv/2). Integrate sqrt(1+(u²+v²)/4) analytically in v, then in u by Simpson's rule.
    summands = []
    for i in range(intervals + 1):
        u = i / intervals
        end = 1 - u
        base = 1 + u * u / 4
        integral = end * math.sqrt(base + end * end / 4) / 2
        integral += base * math.asinh(end / (2 * math.sqrt(base)))
        weight = 1 if i in (0, intervals) else (4 if i % 2 else 2)
        summands.append(weight * integral)
    return math.fsum(summands) / (3 * intervals)


def force_error(result, surface, applied):
    return max(math.dist(result["surface_force_N"], surface),
               math.dist(result["applied_force_N"], applied),
               math.dist(result["support_reaction_N"], [-value for value in applied]))


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    fixture = Path(__file__).with_name("fixtures") / "curved_tet10_v2.json"
    job = json.loads(fixture.read_text())
    load = dict(tag=11, pressure_MPa=PRESSURE)
    closed = copy.deepcopy(job)
    for face in ([1, 2, 3, 7, 9, 8], [0, 3, 2, 6, 9, 5], [0, 1, 3, 4, 8, 6]):
        closed["boundary_faces"].append(dict(type="tri6", nodes=face, tag=11))
    closed["surface_loads"] = [load]
    result = run(executable, output, "closed-pressure", closed)
    closed_error = force_error(result, (0, 0, 0), (0, 0, 0))
    factor = -PRESSURE * (1 - 2 * job["material"]["poisson_ratio"]) / job["material"]["young_modulus"]
    displacement_error = max(math.dist(value, [factor*x for x in point])
                             for value, point in zip(result["displacement"], job["nodes"], strict=True))
    exact_stress = [-PRESSURE, -PRESSURE, -PRESSURE, 0, 0, 0]
    stress_error = max(abs(actual - expected) for row in result["nodal_cauchy_stress_MPa"]
                       for actual, expected in zip(row, exact_stress, strict=True))
    assert closed_error <= FORCE_TOL and displacement_error <= DISPLACEMENT_TOL and stress_error <= STRESS_TOL

    # Clamp all DOFs, so each reaction is the negative of the applied force at that DOF.
    job["dirichlet"] = [dict(node=i, component=d, value=0.0) for i in range(len(job["nodes"])) for d in range(3)]
    job["surface_loads"] = [load]
    curved = run(executable, output, "curved-pressure", job)
    pressure_resultant = (PRESSURE / 12, PRESSURE / 12, PRESSURE / 2)
    curved_error = force_error(curved, pressure_resultant, pressure_resultant)
    # Exact integrals of (u Ni, v Ni, Ni) from the quadratic barycentric polynomials.
    integrals = ((-1/120, -1/120, 0), (1/60, -1/120, 0), (-1/120, 1/60, 0),
                 (1/15, 1/30, 1/6), (1/15, 1/15, 1/6), (1/30, 1/15, 1/6))
    expected = {node: (PRESSURE*u/2, PRESSURE*v/2, PRESSURE*w)
                for node, (u, v, w) in zip(job["boundary_faces"][0]["nodes"], integrals, strict=True)}
    nodal_error = max(abs(bc["value"] + expected.get(bc["node"], (0, 0, 0))[bc["component"]])
                      for bc in curved["reactions"])
    assert curved_error <= FORCE_TOL and nodal_error <= FORCE_TOL

    area = curved_area(2048)
    assert abs(area - curved_area(1024)) <= 1e-13
    traction = (2.0, -3.0, 4.0)
    # A duplicate facet with cyclic winding still selects one facet. Pressure entries are additive.
    job["boundary_faces"].append(dict(type="tri6", nodes=[2, 1, 0, 7, 4, 5], tag=11))
    job["surface_loads"] = [dict(tag=11, traction_MPa=list(traction)),
                            dict(tag=11, pressure_MPa=3), dict(tag=11, pressure_MPa=-1)]
    job["loads"] = [dict(node=3, component=1, value=0.25)]
    combined = run(executable, output, "curved-combined", job)
    combined_surface = tuple(p + area*t for p, t in zip(pressure_resultant, traction))
    combined_applied = (combined_surface[0], combined_surface[1] + 0.25, combined_surface[2])
    combined_error = force_error(combined, combined_surface, combined_applied)
    assert combined_error <= FORCE_TOL, combined_error

    run(executable, output, "unknown-tag", dict(job, surface_loads=[dict(tag=99, pressure_MPa=1)]),
        "unknown boundary face tag 99")
    run(executable, output, "ambiguous-load", dict(job, surface_loads=[dict(load, traction_MPa=[0, 0, 0])]),
        "use exactly one of traction_MPa or pressure_MPa")
    run(executable, output, "short-traction", dict(job, surface_loads=[dict(tag=11, traction_MPa=[1, 2])]),
        "traction_MPa: expected three components")

    report = dict(closed_force_error_N=closed_error, closed_displacement_error_mm=displacement_error,
                  closed_stress_error_MPa=stress_error, curved_pressure_force_error_N=curved_error,
                  curved_pressure_nodal_error_N=nodal_error, curved_combined_force_error_N=combined_error,
                  curved_area_mm2=area, force_tolerance_N=FORCE_TOL,
                  displacement_tolerance_mm=DISPLACEMENT_TOL, stress_tolerance_MPa=STRESS_TOL)
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS Tet10 closed and curved surface loads", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
