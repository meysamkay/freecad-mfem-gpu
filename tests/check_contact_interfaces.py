# SPDX-License-Identifier: MIT
"""Check multiple Tet10 friction histories against independent one-pair solves."""
from copy import deepcopy
from math import dist
from pathlib import Path
import sys

from check_checkpoint_identity import run, write
from check_surface_contact_restart import read


def check(executable, output, device):
    output.mkdir(parents=True, exist_ok=True)
    base = read(Path(__file__).parent / "fixtures" / "curved_tet10_frictional_gate_v2.json")
    base.update(analysis="nonlinear_neo_hookean", device=device)
    model = deepcopy(base)
    interface = model["contact"]
    # Two disjoint patches on each side of the first pair. The second
    # pair has one patch and different penalty settings.
    for copy in (1, 2):
        offset = len(model["nodes"])
        element = len(model["elements"])
        model["nodes"].extend([[x + copy * 10, y, z] for x, y, z in base["nodes"]])
        for key in ("elements", "boundary_faces"):
            model[key].extend(dict(row, nodes=[offset + n for n in row["nodes"]]) for row in base[key])
        model["dirichlet"].extend(dict(dof, node=offset + dof["node"]) for dof in base["dirichlet"])
        if copy == 2:
            interface["pairs"].append(dict(interface["pairs"][0], id="second", master="master2",
                                           slave="slave2", penalty_N_per_mm3=450))
        for surface, original in zip(interface["surfaces"][:2], base["contact"]["surfaces"]):
            face = original["faces"][0]
            facet = dict(face, element=element + face["element"])
            if copy == 1:
                surface["faces"].append(facet)
            else:
                interface["surfaces"].append(dict(id=original["id"] + "2", faces=[facet]))
    reference = []
    for index, penalty in enumerate((600, 450)):
        base["contact"]["pairs"][0]["penalty_N_per_mm3"] = penalty
        src = write(output / f"single{index}.job.json", base)
        dst = output / f"single{index}.json"
        run(executable, output, f"single{index}", [src, dst])
        reference.append(read(dst))
    src = write(output / "combined.job.json", model)
    dst = output / "combined.json"
    checkpoint = output / "combined.chk.json"
    run(executable, output, "combined", [src, dst, "--checkpoint", checkpoint])
    combined = read(dst)
    def accepted(result):
        return [row["contact_interfaces"] for row in result["history"] if "contact_interfaces" in row]
    for both, left, right in zip(accepted(combined), *map(accepted, reference), strict=True):
        assert len(both) == 2
        for pair, (single,), count in zip(both, (left, right), (2, 1)):
            assert pair["active_points"] == count * single["active_points"]
            for key in ("slave_force_N", "master_force_N", "tangential_slave_force_N"):
                assert dist(pair[key], [count * v for v in single[key]]) < 2e-6, (pair, single)
            assert abs(pair["max_slip_mm"] - single["max_slip_mm"]) < 1e-6
    print(f"PASS {device} multi-facet, two-interface Tet10 Coulomb forces and slip")


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), sys.argv[3])
