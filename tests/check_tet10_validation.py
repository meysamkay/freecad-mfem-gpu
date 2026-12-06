"""Exercise v2 topology validation through the solver CLI."""

import copy
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def main(executable):
    fixture = Path(__file__).with_name("fixtures") / "curved_tet10_v2.json"
    job = json.loads(fixture.read_text())
    cases = []

    def edit(name, path, value, expected):
        data = copy.deepcopy(job)
        target = data
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = value
        cases.append((name, data, expected))

    cases.append(("valid", job, None))
    face_nodes = ("boundary_faces", 0, "nodes")
    tet_nodes = ("elements", 0, "nodes")
    edit("cyclic face rotation", face_nodes, [2, 1, 0, 7, 4, 5], None)
    edit("short Tet10", tet_nodes, list(range(9)), "elements[0].nodes: expected 10")
    for index in (-1, 10, 2**64 - 1, 4.5):
        edit(f"Tet10 index {index}", (*tet_nodes, 9), index, "elements[0].nodes: node index")
    edit("duplicate Tet10 node", (*tet_nodes, 9), 8, "elements[0].nodes: duplicate local node")
    for region in (0, -1, 1.5, 2**31, True):
        edit(f"region {region}", ("elements", 0, "region"), region, "elements[0].region:")
    edit("bad face tag", ("boundary_faces", 0, "tag"), "11", "boundary_faces[0].tag:")
    edit("short Tri6", face_nodes, [0, 2, 1, 5, 7], "boundary_faces[0].nodes: expected 6")
    edit("Tri6 index out of range", (*face_nodes, 5), 10, "boundary_faces[0].nodes: node index")
    edit("duplicate Tri6 node", (*face_nodes, 5), 7, "boundary_faces[0].nodes: duplicate local node")
    edit("orphan face", face_nodes, [0, 2, 7, 5, 3, 4], "(tag 11): orphan face tag")
    edit("incorrect midsides", face_nodes, [0, 2, 1, 7, 5, 4], "(tag 11): nodes must match")
    edit("reversed face", face_nodes, [0, 1, 2, 4, 7, 5], "(tag 11): nodes must match")
    edit("bad constraint node", ("dirichlet", 0, "node"), -1, "dirichlet[0].node: node index")
    edit("bad load node", ("loads",), [{"node": 10}], "loads[0].node: node index")

    shared = copy.deepcopy(job)
    shared["nodes"].extend([[0, 0, -1], [0, 0, -0.5], [0, 0.5, -0.5], [0.5, 0, -0.5]])
    shared["elements"].append({"type": "tet10", "nodes": [0, 2, 1, 10, 5, 4, 11, 7, 12, 13],
                               "region": 7})
    cases.append(("interior face", shared, "(tag 11): face must have exactly one Tet10 owner"))

    with TemporaryDirectory(prefix="mfem-tet10-validation-") as tmp:
        source = Path(tmp) / "input.json"
        for i, (name, data, expected) in enumerate(cases):
            result_path = Path(tmp) / f"result-{i}.json"
            source.write_text(json.dumps(data))
            result = subprocess.run([executable, source, result_path], capture_output=True,
                                    text=True, timeout=30)
            payload = json.loads(result_path.read_text())
            assert payload["schema_version"] == 2, (name, payload)
            if expected is None:
                assert result.returncode == 0 and payload["status"] == "converged", (name, payload)
            else:
                assert result.returncode == 2 and not result.stdout, (name, result)
                assert payload["status"] == "failed" and expected in payload["error"], (name, payload)
    print(f"PASS: {len(cases)} Tet10 CLI validation cases")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
