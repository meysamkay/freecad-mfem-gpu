# SPDX-License-Identifier: MIT
"""Validate the documented Abaqus subset and solve the resulting native job."""

import argparse
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]


def check(executable, output):
    fixture = ROOT / "tests/fixtures/abaqus_two_region_hex8.inp"
    command = [sys.executable, str(ROOT / "scripts/import_abaqus.py")]
    imported = subprocess.run([*command, str(fixture)], capture_output=True, text=True, check=True)
    job = json.loads(imported.stdout)
    assert job["schema_version"] == 2 and job["device"] == "cpu" and job["units"] == "mm_N_MPa"
    assert job["node_ids"] == [101, 23, 64, 12, 181, 103, 104, 82, 70, 91, 92, 93]
    assert job["elements"] == [
        {"type": "hex8", "nodes": list(range(8)), "region": 2},
        {"type": "hex8", "nodes": [1, 8, 9, 2, 5, 10, 11, 6], "region": 1},
    ]
    assert job["region_materials"] == [
        {"region": 1, "young_modulus": 2000, "poisson_ratio": 0},
        {"region": 2, "young_modulus": 1000, "poisson_ratio": 0},
    ]
    assert job["abaqus"] == {
        "step": "PULL", "element_ids": [75, 6],
        "element_sets": {"ROOT": [75], "TIP": [6], "ALL_SOLIDS": [6, 75]},
        "node_sets": {"ALL_NODES": job["node_ids"], "FIX": [101, 12, 181, 82], "FAR": [70, 91, 92]},
        "sections": [
            {"region": 1, "element_set": "TIP", "material": "TIPMAT"},
            {"region": 2, "element_set": "ROOT", "material": "ROOTMAT"},
        ],
    }
    assert job["dirichlet"] == [
        {"node": node, "component": axis, "value": 0}
        for node in (0, 3, 4, 7) for axis in range(3)
    ] + [{"node": 10, "component": 1, "value": 0}]
    assert job["loads"] == [{"node": node, "component": 0, "value": 2.5} for node in range(8, 12)]
    path = output / "imported.json"
    path.write_text(imported.stdout, encoding="utf-8")
    print("PASS original IDs, groups, two section materials, restraints and nodal loads")

    result_path = output / "result.json"
    solved = subprocess.run([str(executable), str(path), str(result_path)], capture_output=True, text=True)
    (output / "solver.log").write_text(solved.stdout + solved.stderr, encoding="utf-8")
    assert solved.returncode == 0, solved.stderr
    result = json.loads(result_path.read_text(encoding="utf-8"))
    assert result["status"] == "converged" and result["device"] == "cpu"
    assert result["node_ids"] == job["node_ids"]
    # Unit area and length give axial extensions F/E of 0.01 and 0.005 mm.
    displacement = result["displacement"]
    assert len(displacement) == len(job["nodes"]) and all(len(row) == 3 for row in displacement)
    error = max(abs(got - target)
                for (x, _, _), row in zip(job["nodes"], displacement)
                for got, target in zip(row, ((0., .01, .015)[int(x)], 0., 0.)))
    assert error < 1e-10
    assert max(abs(value - expected)
               for value, expected in zip(result["support_reaction_N"], (-10., 0., 0.))) < 1e-9
    assert result["applied_force_N"] == [10., 0., 0.]
    print(f"PASS imported CPU job, displacement error {error:.3g} mm, support balances 10 N")

    raw = fixture.read_text(encoding="utf-8")
    negative = [
        ("*End Step", "*Dload\nTip, P1, 2\n*End Step", "Unsupported Abaqus keyword *DLOAD"),
        ("*Heading", "*Include, input=other.inp\n*Heading", "Unsupported Abaqus keyword *INCLUDE"),
        ("type=C3D8,", "type=C3D8R,", "Unsupported element type C3D8R"),
        ("*Cload\n", "*Cload, amplitude=Ramp\n", "Unsupported *CLOAD option AMPLITUDE"),
        ("nlgeom=No", "nlgeom=Yes", "Only NLGEOM=NO"),
        ("Fix, 1, 3", "Fix, 1, 3, 0.1", "Model-level *BOUNDARY supports only zero displacement"),
        ("elset=Tip\n6,", "elset=Tip, generate\n6,", "Unsupported *ELSET option GENERATE"),
        ("material=TipMat", "material=Other", "Unknown material OTHER"),
        ("*Elset, elset=Tip\n6,", "*Elset, elset=Tip\n777,", "Unknown element label 777"),
        ("6, 75", "6, 75\n*Solid Section, elset=All_Solids, material=TipMat",
         "multiple *SOLID SECTION assignments"),
        ("93, 1, 2.5", "92, 1, 2.5", "Repeated load for node 92 DOF 1"),
    ]
    diagnostics = []
    for index, (old, replacement, expected) in enumerate(negative, 1):
        assert old in raw
        bad = output / f"rejected-{index:02d}.inp"
        bad.write_text(raw.replace(old, replacement, 1), encoding="utf-8")
        rejected = subprocess.run([*command, str(bad)], capture_output=True, text=True)
        assert rejected.returncode == 1 and not rejected.stdout
        assert expected in rejected.stderr and "Line " in rejected.stderr, rejected.stderr
        diagnostics.append(rejected.stderr.strip())
    (output / "diagnostics.log").write_text("\n".join(diagnostics) + "\n", encoding="utf-8")
    print(f"PASS {len(negative)} line-numbered diagnostics with no partial output")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    check(args.executable.resolve(), args.output.resolve())
