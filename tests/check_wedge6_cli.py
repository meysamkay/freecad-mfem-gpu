"""Check Wedge6 and the coupled Hex8/Wedge6 assembled linear patch."""

from copy import deepcopy
import json
import math
from pathlib import Path
import sys

from check_tet10_cli import run


FIXTURE = Path(__file__).with_name("fixtures") / "mixed_hex8_wedge6_v2.json"
DISPLACEMENT_TOL = 1e-11
FORCE_TOL = 1e-9


def check_patch(job, result, expected_x):
    assert result["operator_backend"] == "cpu_assembled"
    assert result["node_ids"] == job["node_ids"]
    assert result["element_connectivity"] == [el["nodes"] for el in job["elements"]]
    assert result["element_regions"] == [el["region"] for el in job["elements"]]
    error = max(math.dist(u, (expected_x(x), 0, 0))
                for u, (x, _, _) in zip(result["displacement"], job["nodes"], strict=True))
    support = math.dist(result["support_reaction_N"], (-10, 0, 0))
    assert math.dist(result["applied_force_N"], (10, 0, 0)) <= FORCE_TOL
    assert error <= DISPLACEMENT_TOL and max(support, result["linear_residual_N"]) <= FORCE_TOL
    return dict(displacement_max_l2_mm=error, reaction_l2_error_N=support)


def main(executable, output):
    output.mkdir(parents=True, exist_ok=True)
    mixed = json.loads(FIXTURE.read_text())
    result = run(executable, output, "mixed", mixed)
    assert result["element_type"] == "mixed"
    assert result["element_types"] == ["hex8", "wedge6"]
    assert result["linear_iterations"] > 0
    mixed_error = check_patch(mixed, result, lambda x: 0.01 * min(x, 1) + 0.005 * max(x - 1, 0))
    assert result["nodes"] == 10
    u = result["displacement"]
    hex_nodes, wedge_nodes = result["element_connectivity"]
    face_hex = [hex_nodes[i] for i in (1, 2, 5, 6)]
    face_wedge = [wedge_nodes[i] for i in (0, 2, 3, 5)]
    assert face_hex == face_wedge == [1, 2, 5, 6]
    assert set(face_hex).isdisjoint(e["node"] for e in mixed["dirichlet"])
    # The two restrictions use the same bilinear weights in their mapped node order.
    s, t = 0.37, 0.63
    weights = [(1-s)*(1-t), s*(1-t), (1-s)*t, s*t]
    traces = [[sum(w * u[row][c] for w, row in zip(weights, face, strict=True))
               for c in range(3)] for face in (face_hex, face_wedge)]
    jump = math.dist(*traces)
    assert jump == 0 and math.dist(traces[0], (0.01, 0, 0)) <= DISPLACEMENT_TOL
    for reaction in result["reactions"]:
        expected = -2.5 if reaction["component"] == 0 else 0.0
        assert abs(reaction["value"] - expected) <= FORCE_TOL

    # Isolate the wedge, remap to six rows and clamp its x=1 face.
    remap = {old: new for new, old in enumerate(wedge_nodes)}
    wedge = dict(mixed, nodes=[mixed["nodes"][i] for i in wedge_nodes],
                 node_ids=[mixed["node_ids"][i] for i in wedge_nodes],
                 elements=[dict(type="wedge6", nodes=list(range(6)), region=11)],
                 region_materials=[mixed["region_materials"][1]],
                 dirichlet=[dict(node=remap[i], component=c, value=0)
                            for i in face_wedge for c in range(3)],
                 loads=[dict(load, node=remap[load["node"]]) for load in mixed["loads"]])
    wedge_result = run(executable, output, "wedge", wedge)
    assert wedge_result["element_type"] == "wedge6"
    wedge_error = check_patch(wedge, wedge_result, lambda x: 0.005 * (x - 1))

    swapped = dict(mixed, elements=list(reversed(mixed["elements"])))
    check_patch(swapped, run(executable, output, "wedge-first", swapped),
                lambda x: 0.01 * min(x, 1) + 0.005 * max(x - 1, 0))
    inverted = deepcopy(wedge)
    inverted["elements"][0]["nodes"] = [0, 2, 1, 3, 5, 4]
    run(executable, output, "inverted", inverted, "elements[0]: inverted or degenerate Wedge6 Jacobian")
    # det J = (t-1/4)^2 - 1/400, positive at the ends and negative in the interior.
    prism = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1))
    folded = dict(wedge, nodes=[((t-0.25)*r + 0.05*s, 0.05*r + (t-0.25)*s, t)
                                for r, s, t in prism])
    run(executable, output, "folded", folded, "elements[0]: inverted or degenerate Wedge6 Jacobian")
    run(executable, output, "mixed-cuda", dict(mixed, device="cuda"), "require the assembled CPU backend")

    report = dict(mixed=mixed_error, wedge=wedge_error, shared_face_jump_mm=jump)
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS Wedge6 patch and mixed shared-face continuity", json.dumps(report))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
