# SPDX-License-Identifier: MIT
"""Solve a two-solid compression test using only stock FEM model objects."""
import json
import math
import os
from pathlib import Path
import sys
import tempfile

import FreeCAD as App
import ObjectsFem
import Part
from femsolver import run

from check_gmsh_tet10_export import mesh_cylinder
from mfem_freecad.bridge import export_job
from mfem_freecad.model import make_solver


def make_contact_model(doc, output, mesher="gmsh", order="2nd", gap=.01, *, add_contact=True,
                       gmsh_sizes=(0.6, 0.8)):
    output.mkdir(parents=True, exist_ok=True)
    base, punch = (doc.addObject("Part::Box", name) for name in ("BaseBlock", "Punch"))
    for solid in base, punch:
        solid.Length = solid.Width = solid.Height = 1
    punch.Placement = App.Placement(App.Vector(0, 0, 1 + gap), App.Rotation())
    compound = doc.addObject("Part::Compound", "Blocks")
    compound.Links = [base, punch]
    analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
    doc.recompute()
    mesh = mesh_cylinder(doc, analysis, compound, output, mesher, order=order, contact=True,
                         gmsh_sizes=gmsh_sizes)
    material = ObjectsFem.makeMaterialSolid(doc)
    material.Material = {"Name": "Elastic test material", "YoungsModulus": "1000 MPa",
                         "PoissonRatio": "0", "Density": "1000 kg/m^3"}
    fixed = ObjectsFem.makeConstraintFixed(doc)
    fixed.References = [(base, ["Face5"])]
    press = ObjectsFem.makeConstraintDisplacement(doc)
    press.References = [(punch, ["Face6"])]
    press.xFree = press.yFree = press.zFree = False
    press.zDisplacement = "-0.03 mm"
    for obj in (material, fixed, press):
        analysis.addObject(obj)
    if add_contact:
        contact = ObjectsFem.makeConstraintContact(doc)
        contact.References = [(punch, ["Face5"]), (base, ["Face6"])]
        contact.Slope = "10000 MPa/mm"
        analysis.addObject(contact)
    solver = make_solver(doc, analysis, mesh, require_material=True)
    solver.LoadSteps = 2
    doc.recompute()
    return solver


def solve(solver, output, device, order, gap):
    output.mkdir(parents=True, exist_ok=True)
    solver.Device = device
    doc = solver.Document
    contact = doc.ConstraintContact
    assert solver.AnalysisMode == "Default"
    contact.Suppressed = True
    job = export_job(solver)[0]
    assert "contact" not in job and "analysis" not in job
    contact.Suppressed = False
    job, ids = export_job(solver)
    surfaces = job["contact"]["surfaces"]
    assert len(surfaces) == 2 and min(len(row["faces"]) for row in surfaces) > 1
    if order == "2nd":
        assert job["analysis"] == "nonlinear_neo_hookean"
        assert all(len(e["nodes"]) == 10 for e in job["elements"])
        assert all(len(f["nodes"]) == 6 for f in job["boundary_faces"])
    previous = solver.LastResult
    run.run_fem_solver(solver, str(output))
    assert solver.LastResult and solver.LastResult != previous, output
    result = json.loads(Path(solver.LastResult).read_text())
    assert result["device"] == device and result["status"] == "converged"
    assert len(solver.LastResultObject.DisplacementVectors) == len(ids)
    assert len(solver.LastResultObject.NodeStressXX) == len(ids)
    interface, = result["contact_interfaces"]
    assert interface["id"] == contact.Name and interface["active_points"] > 0
    assert math.isclose(interface["max_pressure_MPa"], interface["max_penetration_mm"] * 10000, rel_tol=1e-9)
    # Two 1 mm blocks in series with a linear penalty spring. The small
    # strain estimate is within 2% at these imposed compressions.
    force = interface["slave_force_N"][2]
    assert math.isclose(force, (.03 - gap) / (.002 + .0001), rel_tol=.02), interface
    for side, upper in (("master", False), ("slave", True)):
        supports = [row for row in result["reactions"] if (job["nodes"][row["node"]][2] > 1) == upper]
        reaction = [sum(r["value"] for r in supports if r["component"] == d) for d in range(3)]
        assert math.dist(reaction, [-v for v in interface[side + "_force_N"]]) < 1e-5, reaction
    if device == "cuda" and order == "2nd":
        usage = result["stage_usage"]
        for stage in ("bulk_tangent", "krylov_vectors", "krylov_preconditioner", "contact_normal_tangent"):
            assert result["stage_backends"][stage] == "cuda", stage
        assert usage["normal_operator_tangent_actions"] > 0
        assert usage["preconditioned_solves"] == usage["krylov_solves"] > 0
        assert usage["bulk_diagonal_assemblies"] == usage["krylov_solves"]
        assert result["accepted_increments"] == 2 and result["load_factor"] == 1
        iterations = [row["linear_iterations"] for row in result["history"] if "linear_iterations" in row]
        assert len(iterations) == usage["krylov_solves"] and sum(iterations) == usage["krylov_iterations"]
        assert max(iterations) <= 1000, iterations
    print(f"PASS native {device} {order} order, {len(ids)} nodes, {gap:g} mm gap, {force:.6f} N", flush=True)
    return result


def compare_results(cpu, gpu):
    assert cpu["node_ids"] == gpu["node_ids"]
    for field, tolerance in (("displacement", 1e-8), ("nodal_cauchy_stress_MPa", 1e-4)):
        error = max(math.dist(x, y) for x, y in zip(cpu[field], gpu[field], strict=True))
        assert error < tolerance, (field, error)
    for x, y in zip(cpu["reactions"], gpu["reactions"], strict=True):
        assert (x["node"], x["component"]) == (y["node"], y["component"])
        assert abs(x["value"] - y["value"]) < 1e-6, (x, y)
    a, b = (result["contact_interfaces"][0] for result in (cpu, gpu))
    assert a["active_points"] == b["active_points"]
    assert math.dist(a["slave_force_N"], b["slave_force_N"]) < 1e-5
    assert abs(a["max_pressure_MPa"] - b["max_pressure_MPa"]) < 1e-4


def main(devices):
    output = Path(tempfile.mkdtemp(prefix="native-contact-", dir=Path("results").resolve()))
    print(output, flush=True)
    cases = [("gmsh", "1st", .01, .8), ("gmsh", "2nd", .01, .8), ("gmsh", "2nd", 0, .8)]
    if os.environ.get("MFEM_TEST_NETGEN") == "1":
        cases.append(("netgen", "2nd", 0, .8))
    # The original CUDA failures appeared at roughly 3k and 16k nodes.
    # Keep the submitted two-step settings and the default GMRES limit.
    if "cuda" in devices:
        cases.append(("gmsh", "2nd", .01, .2))
        if os.environ.get("MFEM_TEST_REFINED") == "1":
            cases.append(("gmsh", "2nd", .01, .1))
    for mesher, order, gap, size in cases:
        doc = App.newDocument("NativeContact")
        folder = output / f"{mesher}-{order}-{gap}-{size}"
        try:
            sizes = (.6, .8) if size == .8 else (size / 2, size)
            solver = make_contact_model(doc, folder, mesher, order, gap, gmsh_sizes=sizes)
            if size < .8:
                assert solver.Mesh.FemMesh.NodeCount > (2000 if size == .2 else 12000)
            results = {d: solve(solver, folder / d, d, order, gap) for d in devices}
            if order == "2nd" and "cpu" in results and "cuda" in results:
                compare_results(results["cpu"], results["cuda"])
            elif len(results) > 1:
                forces = [r["contact_interfaces"][0]["slave_force_N"][2] for r in results.values()]
                assert max(forces) - min(forces) < 1e-5, forces
        finally:
            App.closeDocument(doc.Name)


if __name__ == "__main__":
    main(sys.argv[1:] or ["cpu"])
