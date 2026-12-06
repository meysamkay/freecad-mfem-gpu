"""Compare aligned and rotated Tet10 coupon stresses with a compliance-based reference."""

import copy
import json
import math
from pathlib import Path
import sys

from check_tet10_cli import run


YOUNG = (1200.0, 700.0, 300.0)
POISSON = (0.21, 0.14, 0.11)
SHEAR = (230.0, 115.0, 90.0)
ALIGNED = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
ROTATED = ((3 / 5, 4 / 5, 0), (-12 / 25, 9 / 25, 20 / 25), (16 / 25, -12 / 25, 15 / 25))
LOCAL_STRESS = ((12, 3, -2), (3, -5, 4), (-2, 4, 7))  # MPa
DISPLACEMENT_TOL, STRESS_TOL, FORCE_TOL = 1e-11, 1e-8, 1e-9


def action(matrix, vector):
    return [sum(a * b for a, b in zip(row, vector, strict=True)) for row in matrix]


def to_world(vector, axes):
    return action(list(zip(*axes)), vector)


def coupon():
    fixture = Path(__file__).with_name("fixtures") / "curved_tet10_v2.json"
    reference = json.loads(fixture.read_text())["nodes"]
    reference[7][2] = 0
    # Start from a known stress and apply local compliance directly, without inverting it.
    s11, s22, s33 = (LOCAL_STRESS[i][i] for i in range(3))
    s12, s13, s23 = (-POISSON[0] / YOUNG[0], -POISSON[1] / YOUNG[0], -POISSON[2] / YOUNG[1])
    normals = (s11/YOUNG[0] + s12*s22 + s13*s33, s12*s11 + s22/YOUNG[1] + s23*s33,
               s13*s11 + s23*s22 + s33/YOUNG[2])
    e12, e13, e23 = (LOCAL_STRESS[0][1] / (2*SHEAR[0]), LOCAL_STRESS[0][2] / (2*SHEAR[1]),
                      LOCAL_STRESS[1][2] / (2*SHEAR[2]))
    strain = ((normals[0], e12, e13), (e12, normals[1], e23), (e13, e23, normals[2]))
    job = dict(schema_version=2, units="mm_N_MPa", nodes=[], elements=[], region_materials=[],
               dirichlet=[], loads=[])
    expected_u, expected_stress = [], []
    for region, axes, shift in ((7, ALIGNED, (0, 0, 0)), (11, ROTATED, (2, 3, 4))):
        start = len(job["nodes"])
        job["elements"].append(dict(type="tet10", nodes=list(range(start, start + 10)), region=region))
        material = dict(region=region, model="orthotropic", young_moduli=YOUNG,
                        shear_moduli=SHEAR, poisson_ratios=POISSON)
        if region == 11:
            material["axes"] = axes
        job["region_materials"].append(material)
        world_axes = list(zip(*axes))
        world_stress = [[sum(a*b for a, b in zip(left, action(LOCAL_STRESS, right)))
                         for right in world_axes] for left in world_axes]
        expected_stress.append([world_stress[i][j] for i, j in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))])
        for i, coords in enumerate(reference):
            job["nodes"].append([x + y for x, y in zip(to_world(coords, axes), shift, strict=True)])
            u = to_world(action(strain, coords), axes)
            expected_u.append(u)
            if i != 4:
                job["dirichlet"].extend(dict(node=start+i, component=d, value=value) for d, value in enumerate(u))

        # For edge 01 the integrated gradient of N4 over a unit tetrahedron is (0,-1,-1)/6.
        integrated_gradient = to_world((0, -1/6, -1/6), axes)
        force = action(world_stress, integrated_gradient)
        job["loads"].extend(dict(node=start+4, component=d, value=value) for d, value in enumerate(force))
    return job, expected_u, expected_stress


def component_error(actual, expected):
    return max(abs(a - b) for row, target in zip(actual, expected, strict=True)
               for a, b in zip(row, target, strict=True))


def check_solution(result, expected_u, expected_stress):
    displacement_error = component_error(result["displacement"], expected_u)
    element_error = component_error(result["element_cauchy_stress_MPa"], expected_stress)
    nodal_error = component_error(result["nodal_cauchy_stress_MPa"],
                                  [stress for stress in expected_stress for _ in range(10)])
    balance = math.hypot(*(a + b for a, b in zip(result["applied_force_N"], result["support_reaction_N"], strict=True)))
    assert result["linear_iterations"] > 0
    assert displacement_error <= DISPLACEMENT_TOL and max(element_error, nodal_error) <= STRESS_TOL
    assert balance <= FORCE_TOL
    return dict(max_displacement_error_mm=displacement_error, max_element_stress_error_MPa=element_error,
                max_nodal_stress_error_MPa=nodal_error, force_balance_N=balance)


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    job, expected_u, expected_stress = coupon()
    result = run(executable, output, "coupons", job)
    report = check_solution(result, expected_u, expected_stress)
    bad = copy.deepcopy(job)
    bad["region_materials"][1]["axes"] = (*ROTATED[:2], tuple(-value for value in ROTATED[2]))
    run(executable, output, "left-handed", bad, "axes must be right-handed")
    bad["region_materials"][1]["axes"] = (ROTATED[0], ROTATED[0], ROTATED[2])
    run(executable, output, "non-orthogonal", bad, "axes must be orthonormal")
    bad = copy.deepcopy(job)
    bad["region_materials"][0]["poisson_ratios"] = [2, 0, 0]
    run(executable, output, "unstable-compliance", bad, "compliance must be positive definite")
    bad = copy.deepcopy(job)
    bad["region_materials"][1]["shear_moduli"] = [-1, 2, 3]
    run(executable, output, "negative-shear", bad, "moduli must be finite and positive")
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS aligned and rotated orthotropic Tet10 coupons", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
