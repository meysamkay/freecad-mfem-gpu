# SPDX-License-Identifier: MIT
"""Compress two independent solids with standard FEM Force and Contact objects."""
from copy import deepcopy
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import FreeCAD as App
import ObjectsFem
from femsolver import run

from check_native_contact import compare_results, make_contact_model
from mfem_freecad.bridge import export_job


def apply_force(doc, guided=True):
    force = ObjectsFem.makeConstraintForce(doc)
    force.References = [(doc.Punch, ["Face6"])]
    force.Direction = (doc.Punch, ["Face6"])
    force.Reversed = True
    force.Force = "10 N"
    doc.Analysis.addObject(force)
    if guided:
        x = doc.ConstraintDisplacement
        x.zDisplacement = "0 mm"
        x.References = [(doc.Punch, ["Face2"])]
        x.xFree = False
        x.yFree = x.zFree = True
        y = ObjectsFem.makeConstraintDisplacement(doc)
        y.References = [(doc.Punch, ["Face3"])]
        y.xFree = y.zFree = True
        y.yFree = False
        doc.Analysis.addObject(y)
    else:
        doc.removeObject(doc.ConstraintDisplacement.Name)
    doc.recompute()


def solve(solver, output, device, gap, guided):
    output.mkdir(parents=True, exist_ok=True)
    solver.Device = device
    job, ids = export_job(solver)
    assert not any(row["value"] for row in job["dirichlet"])
    assert not any(row["component"] == 2 and job["nodes"][row["node"]][2] > 1
                   for row in job["dirichlet"])
    previous = solver.LastResult
    run.run_fem_solver(solver, str(output))
    assert solver.LastResult and solver.LastResult != previous, output
    result = json.loads(Path(solver.LastResult).read_text())
    assert result["device"] == device and result["status"] == "converged"
    assert len(solver.LastResultObject.DisplacementVectors) == len(ids)
    assert len(solver.LastResultObject.NodeStressXX) == len(ids)
    history = result["history"]
    seed, = history[0]["contact_predictor"]
    assert not any("contact_predictor" in row for row in history[1:])
    assert math.isclose(seed["gap_mm"], gap, abs_tol=1e-12)
    assert math.isclose(seed["normal_load_N"], 5)
    assert math.isclose(seed["approach_mm"], gap + .0005)
    assert seed["free_in_plane"] == (not guided)
    accepted = [row for row in history if "contact_interfaces" in row]
    assert len(accepted) == 2
    for row, load in zip(accepted, (5, 10), strict=True):
        pair, = row["contact_interfaces"]
        assert pair["active_points"] > 0
        # Nonmatching meshes can develop small transverse guide reactions.
        # The guides never take axial load. Check all three internal components.
        assert abs(pair["slave_force_N"][2] - load) < 1e-6
        assert math.dist(pair["master_force_N"], [-v for v in pair["slave_force_N"]]) < 1e-8
        assert row["residual_N"] < 1e-7
    assert math.dist(result["applied_force_N"], [0, 0, -10]) < 1e-8
    assert math.dist(result["support_reaction_N"], [0, 0, 10]) < 1e-6
    # For nu=0 the compressive nominal stress is E/2 * (1/stretch - stretch).
    # Include both cubes' shortening, the actual gap and the penalty penetration.
    stretch = math.sqrt(1 + .01**2) - .01
    expected = gap + 2 * (1 - stretch) + 10 / 10000
    travel = -min(u[2] for u in result["displacement"])
    assert abs(travel - expected) < 1e-5, travel
    assert max(math.hypot(x, y) for x, y, z in result["displacement"]) < 1e-5
    print(f"PASS {device} force, {len(ids)} nodes, {gap:g} mm gap, {travel:.8f} mm travel", flush=True)
    return result


def check_open_gap(job, folder):
    # Without a compressive load, a nearby opposing face and lateral overlap,
    # the first contact tangent must stay inactive. Fail quickly on purpose.
    for case in ("tension", "apart", "out-of-range"):
        data = deepcopy(job)
        if case == "tension":
            for load in data["loads"]:
                load["value"] *= -1
        elif case == "apart":
            for point in data["nodes"]:
                if point[2] > 1:
                    point[0] += 1.05
        else:
            data["contact"]["pairs"][0]["search_distance_mm"] = .005
        data["solver"]["max_linear"] = 3
        source, result = folder / f"{case}.job.json", folder / f"{case}.json"
        source.write_text(json.dumps(data))
        process = subprocess.run(["build-cpu/mfem-solid", source, result], capture_output=True)
        failure = json.loads(result.read_text())
        assert process.returncode and failure["status"] == "failed"
        assert "No active contact points" in failure["error"] and "displacement" not in failure


def check_free_punch(device, folder):
    """Matching Tet10 faces, loaded master, no side guides, compression along X."""
    # Use the same diagonal on both squares. The uniform-pressure solution
    # is then exact, independent of Gmsh's choice of surface triangulation.
    from itertools import combinations

    points, elements, loads = {}, [], []
    for offset in (0, 1.01):
        cube = [(offset + (i >> 2), i & 1, (i >> 1) & 1) for i in range(8)]
        ring = [1, 3, 2, 6, 4, 5, 1]
        for a, b in zip(ring, ring[1:]):
            tet = [cube[j] for j in (0, a, b, 7)]
            edges = [tuple((u + v) / 2 for u, v in zip(i, j)) for i, j in combinations(tet, 2)]
            nodes = [points.setdefault(p, len(points)) for p in tet + edges]
            elements.append(dict(type="tet10", nodes=nodes, region=1))
            if offset and a >= 4 and b >= 4:
                # Constant traction on a Tri6 loads its three midsides equally.
                loads.extend(dict(node=nodes[j], component=0, value=-5 / 3) for j in (7, 8, 9))
    fixed = [dict(node=i, component=d, value=0) for p, i in points.items() if p[0] == 0 for d in range(3)]
    surfaces = [dict(id="base", faces=[dict(element=i, face=0) for i in (3, 4)]),
                dict(id="punch", faces=[dict(element=i, face=3) for i in (6, 7)])]
    pair = dict(id="interface", slave="base", master="punch",
                penalty_N_per_mm3=10000, search_distance_mm=.2)
    job = dict(schema_version=2, units="mm_N_MPa", device=device, analysis="nonlinear_neo_hookean",
               nodes=list(points), elements=elements, dirichlet=fixed, loads=loads,
               material=dict(young_modulus=1000, poisson_ratio=0), solver=dict(steps=2),
               contact=dict(type="surface_pairs", surfaces=surfaces, pairs=[pair]))
    source = folder / f"free-{device}.job.json"
    output = folder / f"free-{device}.json"
    source.write_text(json.dumps(job))
    binary = f"build-{device}/mfem-solid"
    subprocess.run([binary, source, output], check=True, stdout=subprocess.DEVNULL)
    result = json.loads(output.read_text())
    assert result["history"][0]["contact_predictor"][0]["free_in_plane"]
    assert math.dist(result["support_reaction_N"], [10, 0, 0]) < 1e-7
    assert math.isclose(min(u[0] for u in result["displacement"]), -.030900002499875, abs_tol=1e-9)
    assert max(math.hypot(y, z) for x, y, z in result["displacement"]) < 1e-9
    assert len(result["reactions"]) == len(fixed)
    # No guide can balance an extra side load. The correction must never
    # behave as a physical restraint and allow a false success.
    loads.append(dict(node=loads[0]["node"], component=1, value=1))
    source = folder / f"side-{device}.job.json"
    output = folder / f"side-{device}.json"
    source.write_text(json.dumps(job))
    process = subprocess.run([binary, source, output], capture_output=True, timeout=60)
    failure = json.loads(output.read_text())
    assert process.returncode == 2 and failure["status"] == "failed" and "displacement" not in failure
    print(f"PASS {device} free Tet10 punch along X with matching surfaces", flush=True)


def main(devices):
    output = Path(tempfile.mkdtemp(prefix="force-contact-", dir=Path("results").resolve()))
    print(output, flush=True)
    for device in devices:
        check_free_punch(device, output)
    cases = [("1st", .01, False, .8), ("2nd", .01, True, .8), ("2nd", 0, True, .8)]
    if "cuda" in devices:
        cases.append(("2nd", .01, True, .2))
    for order, gap, guided, size in cases:
        doc = App.newDocument("ForceContact")
        folder = output / f"{order}-{gap}-{size}"
        try:
            sizes = (.6, .8) if size == .8 else (size / 2, size)
            solver = make_contact_model(doc, folder, order=order, gap=gap, gmsh_sizes=sizes)
            apply_force(doc, guided)
            results = {d: solve(solver, folder / d, d, gap, guided) for d in devices}
            if order == "2nd" and "cpu" in results and "cuda" in results:
                compare_results(results["cpu"], results["cuda"])
            if order == "2nd" and gap and size == .8 and "cpu" in devices:
                solver.Device = "cpu"
                check_open_gap(export_job(solver)[0], folder)
        finally:
            App.closeDocument(doc.Name)


if __name__ == "__main__":
    main(sys.argv[1:] or ["cpu"])
