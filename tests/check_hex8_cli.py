"""Check the assembled Hex8 patch and inverted geometry through the CPU CLI."""

from copy import deepcopy
import json
import math
from pathlib import Path
import sys

from check_tet10_cli import run


VERTICES = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
            (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))


def patch_job():
    # Two elements fill a 2x1x1 mm box and share the bilinear face x = 1 + yz/5.
    nodes, rows = [], {}
    for x in range(3):
        for y, z in ((0, 0), (1, 0), (1, 1), (0, 1)):
            rows[x, y, z] = len(nodes)
            nodes.append((x + (y * z / 5 if x == 1 else 0), y, z))
    elements = [
        dict(type="hex8", nodes=[rows[x + start, y, z] for x, y, z in VERTICES], region=7)
        for start in range(2)
    ]
    # E = 1000 MPa, nu = 0 and u_x = 0.01 x give 10 MPa on the unit-area end.
    dirichlet = [dict(node=i, component=c, value=0)
                 for i, (x, _, _) in enumerate(nodes) if x == 0 for c in range(3)]
    loads = [dict(node=i, component=0, value=2.5)
             for i, (x, _, _) in enumerate(nodes) if x == 2]
    return dict(schema_version=2, units="mm_N_MPa", device="cpu", nodes=nodes,
                elements=elements, region_materials=[dict(region=7, young_modulus=1000, poisson_ratio=0)],
                dirichlet=dirichlet, loads=loads, node_ids=[100 + 2 * i for i in range(len(nodes))])


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    job = patch_job()
    result = run(executable, output, "warped-patch", job)
    assert result["element_type"] == "hex8" and result["operator_backend"] == "cpu_assembled"
    assert result["node_ids"] == job["node_ids"]
    assert result["element_connectivity"] == [el["nodes"] for el in job["elements"]]
    assert result["element_regions"] == [7, 7]
    assert result["linear_iterations"] > 0
    displacement_error = max(math.dist(u, (0.01 * x, 0, 0))
                             for u, (x, _, _) in zip(result["displacement"], job["nodes"], strict=True))
    reaction_error = math.dist(result["support_reaction_N"], (-10, 0, 0))
    corner_reaction_error = max(
        abs(r["value"] - (-2.5 if r["component"] == 0 else 0)) for r in result["reactions"])
    assert displacement_error <= 1e-11
    assert max(reaction_error, corner_reaction_error, result["linear_residual_N"]) <= 1e-9

    case = deepcopy(job)
    case["elements"][0]["nodes"] = [case["elements"][0]["nodes"][i] for i in (1, 0, 3, 2, 5, 4, 7, 6)]
    run(executable, output, "inverted", case, "elements[0]: inverted or degenerate Hex8 Jacobian")
    case = deepcopy(job)
    case["nodes"] = [(x, y, 0) for x, y, _ in case["nodes"]]
    run(executable, output, "collapsed", case, "elements[0]: degenerate Hex8 Jacobian")
    # det J = (x - 1/8)^2 - 1/400. It is positive at all corners, on the
    # {0, 1/2, 1} tensor grid, and at the eight Gauss points, but negative at x=1/8.
    case.update(nodes=[(x, (x - 0.125) * y + 0.05 * z, 0.05 * y + (x - 0.125) * z)
                       for x, y, z in VERTICES],
                elements=[dict(type="hex8", nodes=list(range(8)), region=7)],
                loads=[], dirichlet=[], node_ids=list(range(8)))
    run(executable, output, "hidden-fold", case, "elements[0]: inverted or degenerate Hex8 Jacobian")
    case = deepcopy(job)
    case["elements"][0]["nodes"][0] = case["elements"][0]["nodes"][1]
    run(executable, output, "duplicate", case, "elements[0].nodes: duplicate local node index")
    case = deepcopy(job)
    case["elements"][1]["type"] = "tet10"
    run(executable, output, "mixed", case, "all elements to be tet10 or all hex8")

    report = dict(displacement_max_l2_mm=displacement_error, support_l2_error_N=reaction_error,
                  max_reaction_component_error_N=corner_reaction_error,
                  free_residual_l2_N=result["linear_residual_N"],
                  displacement_tolerance_mm=1e-11, force_tolerance_N=1e-9)
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS assembled Hex8 warped patch and geometry rejection", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
