"""Check Pyramid5 patch accuracy, interface load transfer and invalid geometry."""

from copy import deepcopy
import json
import math
from pathlib import Path
import sys

from check_tet10_cli import run
from check_wedge6_cli import check_patch, DISPLACEMENT_TOL, FORCE_TOL


FIXTURE = Path(__file__).with_name("fixtures") / "mixed_hex8_pyramid5_v2.json"


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    mixed = json.loads(FIXTURE.read_text())
    result = run(executable, output, "mixed", mixed)
    assert result["element_type"] == "mixed"
    assert result["element_types"] == ["hex8", "pyramid5"]
    assert result["nodes"] == 9 and result["linear_iterations"] > 0
    # Uniform 10 MPa axial stress gives strain 0.01 in the hex and 0.005 in the pyramid.
    # Each triangular side projects to 1/4 mm² in the yz plane, with load shared by its three nodes.
    errors = check_patch(mixed, result, lambda x: 0.01 * min(x, 1) + 0.005 * max(x - 1, 0))
    hex_rows, pyramid_rows = result["element_connectivity"]
    base = pyramid_rows[:4]
    assert base == [hex_rows[i] for i in (1, 2, 6, 5)]
    assert set(base).isdisjoint(e["node"] for e in mixed["dirichlet"])
    for reaction in result["reactions"]:
        assert abs(reaction["value"] - (-2.5 if reaction["component"] == 0 else 0)) <= FORCE_TOL

    # A standalone pyramid with a warped base. The affine z-displacement gives 10 MPa
    # normal stress, so the projected lateral triangles again carry 10 N in total.
    nodes = [[0, 0, 0], [1, 0, 0], [1, 1, 0.3], [0, 1, 0], [0.5, 0.5, 1]]
    pyramid = dict(mixed, nodes=nodes, node_ids=[mixed["node_ids"][row] for row in pyramid_rows],
                   elements=[dict(type="pyramid5", nodes=list(range(5)), region=11)],
                   region_materials=[mixed["region_materials"][1]],
                   dirichlet=[dict(node=i, component=c, value=0.005 * nodes[i][2] if c == 2 else 0)
                              for i in range(4) for c in range(3)],
                   loads=[dict(node=i, component=2, value=(10 if i == 4 else 5) / 3) for i in range(5)])
    result = run(executable, output, "warped", pyramid)
    assert result["element_type"] == "pyramid5" and result["linear_iterations"] > 0
    warped_error = max(math.dist(u, (0, 0, 0.005 * z))
                       for u, (_, _, z) in zip(result["displacement"], nodes, strict=True))
    warped_reaction = math.dist(result["support_reaction_N"], (0, 0, -10))
    assert warped_error <= DISPLACEMENT_TOL
    assert max(warped_reaction, result["linear_residual_N"]) <= FORCE_TOL

    inverted = deepcopy(pyramid)
    inverted["elements"][0]["nodes"] = [0, 3, 2, 1, 4]
    run(executable, output, "inverted", inverted, "elements[0]: inverted or degenerate Pyramid5 Jacobian")
    collapsed = dict(pyramid, nodes=[[x, y, 0] for x, y, _ in nodes])
    run(executable, output, "collapsed", collapsed, "elements[0]: degenerate Pyramid5 Jacobian")
    # The center det J is positive (0.15), but two base corner values are negative (-0.1).
    folded = dict(pyramid, nodes=[[0, 0, 0], [1, 0, 0], [1, 1, 1], [0, 1, 0], [0.5, 0.5, 0.4]])
    run(executable, output, "folded", folded, "elements[0]: inverted or degenerate Pyramid5 Jacobian")
    run(executable, output, "mixed-cuda", dict(mixed, device="cuda"), "require the assembled CPU backend")
    report = dict(mixed=errors, warped=dict(displacement_max_l2_mm=warped_error,
                                             reaction_l2_error_N=warped_reaction))
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS Pyramid5 mixed and warped patches and invalid Jacobians", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
