"""Native Gmsh Tet10 refinement for exact three-dimensional pure bending."""

import json
import math
from pathlib import Path
import subprocess
import sys

import FreeCAD as App
import ObjectsFem
import Part  # Load the Part module for the native cylinder.
from femmesh.gmshtools import GmshTools

from check_tet10_freecad_result import check_result, display_stress, mesh_snapshot
from mfem_freecad.bridge import export_job, import_result
from mfem_freecad.model import make_solver


RADIUS, LENGTH = 1.0, 3.0  # mm
CURVATURE, YOUNG = 0.01, 1000.0  # 1/mm, MPa
SIZES = (0.9, 0.6, 0.4)  # mm
EXACT_MOMENT = YOUNG * CURVATURE * math.pi * RADIUS**4 / 4
TOLERANCES = dict(displacement_rms_mm=1e-5, moment_relative=5e-3, force_balance_N=1e-6)


def displacement(x, y, z):
    # With nu=0, this field has only epsilon_zz=-curvature*x and traction-free sides.
    return (CURVATURE * z*z / 2, 0.0, -CURVATURE * x*z)


def mesh_beam(doc, analysis, shape, output, size):
    mesh = ObjectsFem.makeMeshGmsh(doc, "Mesh")
    mesh.Shape, mesh.ElementOrder, mesh.SecondOrderLinear = shape, "2nd", False
    mesh.CharacteristicLengthMin = mesh.CharacteristicLengthMax = size
    analysis.addObject(mesh)
    doc.recompute()
    gmsh = GmshTools(mesh)
    gmsh.load_properties()
    gmsh.update_mesh_data()
    gmsh.get_tmp_file_paths(str(output))
    gmsh.get_gmsh_command()
    gmsh.write_gmsh_input_files()
    assert not (error := gmsh.run_gmsh_with_geo()), error
    gmsh.read_and_set_new_mesh()
    return mesh


def prescribed_end(doc, analysis, shape, mesh):
    faces = sorted(enumerate(shape.Shape.Faces, 1), key=lambda item: item[1].CenterOfMass.z)
    (base_tag, base), (tip_tag, tip) = faces[0], faces[-1]
    fixed = ObjectsFem.makeConstraintFixed(doc, "Clamp")
    fixed.References = [(shape, (f"Face{base_tag}",))]
    analysis.addObject(fixed)

    offset = ObjectsFem.makeConstraintDisplacement(doc, "EndTranslation")
    offset.References = [(shape, (f"Face{tip_tag}",))]
    offset.xFree, offset.yFree, offset.zFree = False, False, True
    offset.xDisplacement = displacement(0.0, 0.0, LENGTH)[0]
    analysis.addObject(offset)

    fm = mesh.FemMesh
    coords = fm.Nodes
    tip_nodes = set(fm.getNodesByFace(tip))
    for node in sorted(tip_nodes):
        rotation = ObjectsFem.makeConstraintDisplacement(doc, f"EndRotation{node}")
        rotation.addProperty("App::PropertyIntegerList", "NodeIDs")
        rotation.NodeIDs = [node]
        rotation.xFree, rotation.yFree, rotation.zFree = True, True, False
        rotation.zDisplacement = displacement(coords[node].x, 0.0, LENGTH)[2]
        analysis.addObject(rotation)
    return set(fm.getNodesByFace(base)), tip_nodes


def display_bending(imported, target):
    for obj in imported.Document.Objects:
        if obj != imported.Mesh and (hasattr(obj, "FemMesh") or hasattr(obj, "Shape")
                                     or obj.TypeId.startswith("Fem::Constraint")):
            obj.ViewObject.Visibility = False
    display_stress(imported, target)


def check_mesh(executable, output, size, keep_document):
    output.mkdir(parents=True, exist_ok=True)
    doc = App.newDocument("CurvedTet10Bending")
    try:
        shape = doc.addObject("Part::Cylinder", "Beam")
        shape.Radius, shape.Height = RADIUS, LENGTH
        analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
        mesh = mesh_beam(doc, analysis, shape, output, size)
        base_ids, tip_ids = prescribed_end(doc, analysis, shape, mesh)
        solver = make_solver(doc, analysis, mesh)
        solver.YoungModulus, solver.PoissonRatio = f"{YOUNG} MPa", 0.0
        solver.RelativeTolerance = 1e-10
        doc.recompute()
        job, ids = export_job(solver)
        assert job["schema_version"] == 2 and job["boundary_faces"]
        end_ids = base_ids | tip_ids
        assert {(ids[bc["node"]], bc["component"]) for bc in job["dirichlet"]} == {
            (node, component) for node in end_ids for component in range(3)
        }
        nodes = job["nodes"]
        # Confirm that the CAD-projected midsides are genuinely curved on every mesh.
        max_midside_offset = 0.0
        for triangle in job["boundary_faces"]:
            face = triangle["nodes"]
            for i in range(3):
                midpoint = [(a + b) / 2 for a, b in zip(nodes[face[i]], nodes[face[(i + 1) % 3]])]
                max_midside_offset = max(max_midside_offset, math.dist(nodes[face[3 + i]], midpoint))
        assert max_midside_offset > 1e-4

        source, target = output / "job.json", output / "result.json"
        source.write_text(json.dumps(job))
        process = subprocess.run([executable, source, target], capture_output=True, text=True, timeout=120)
        (output / "solver.log").write_text(process.stdout + process.stderr)
        result = json.loads(target.read_text())
        assert process.returncode == 0 and result["status"] == "converged", result.get("error")
        for bc in job["dirichlet"]:
            assert result["displacement"][bc["node"]][bc["component"]] == bc["value"]
        samples = [math.dist(actual, displacement(*point)) for node, point, actual in
                   zip(ids, nodes, result["displacement"], strict=True) if node not in end_ids]
        assert samples
        rms = math.sqrt(sum(error**2 for error in samples) / len(samples))
        moment = -sum(nodes[reaction["node"]][0] * reaction["value"]
                      for reaction in result["reactions"]
                      if reaction["component"] == 2 and ids[reaction["node"]] in tip_ids)
        balance = math.hypot(*result["support_reaction_N"])
        assert balance <= TOLERANCES["force_balance_N"], balance
        imported = import_result(solver, result, ids)
        solver.LastResult = str(target)
        expected_mesh = mesh_snapshot(mesh.FemMesh)
        check_result(imported, result, expected_mesh)
        if keep_document:
            name = imported.Name
            filename = output / "CurvedTet10Bending.FCStd"
            if App.GuiUp:
                display_bending(imported, output / "stress-before.png")
            doc.saveAs(str(filename))
            App.closeDocument(doc.Name)
            doc = App.openDocument(str(filename))
            restored = doc.getObject(name)
            check_result(restored, result, expected_mesh)
            if App.GuiUp:
                display_bending(restored, output / "stress-reopened.png")
        return dict(size_mm=size, tet10=len(job["elements"]), nodes=len(ids),
                    displacement_rms_mm=rms, end_moment_Nmm=moment,
                    moment_relative=abs(moment - EXACT_MOMENT) / EXACT_MOMENT,
                    force_balance_N=balance, max_midside_offset_mm=max_midside_offset)
    finally:
        App.closeDocument(doc.Name)


def main(executable, output):
    rows = []
    for i, size in enumerate(SIZES):
        row = check_mesh(executable, output / f"level-{i + 1}", size, i == len(SIZES) - 1)
        rows.append(row)
        print(json.dumps(row), flush=True)
    report = dict(gui=bool(App.GuiUp), exact_end_moment_Nmm=EXACT_MOMENT,
                  tolerances=TOLERANCES, levels=rows)
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    for key in ("displacement_rms_mm", "moment_relative"):
        assert all(b[key] < a[key] for a, b in zip(rows, rows[1:])), (key, rows)
        assert rows[-1][key] <= TOLERANCES[key], (key, rows[-1])
    print("PASS native curved Tet10 bending refinement")


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
