"""Round-trip Gmsh or Netgen Tet10/Tri6 IDs and CAD face tags through FreeCAD and the CPU CLI."""

import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import mkdtemp

import FreeCAD as App
import ObjectsFem
import Part  # Load the Part module before constructing the CAD fixture.
from femmesh.gmshtools import GmshTools

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
from mfem_freecad.bridge import export_job
from mfem_freecad.model import make_boundary, make_solver


def triangle_edges(nodes):
    a, b, c, ab, bc, ca = nodes
    return frozenset(((frozenset((a, b)), ab), (frozenset((b, c)), bc), (frozenset((c, a)), ca)))


def mesh_cylinder(doc, analysis, shape, output, mesher, *, order="2nd", contact=False,
                  gmsh_sizes=(0.6, 0.8)):
    if mesher == "netgen":
        from femmesh.netgentools import NetgenTools

        mesh = ObjectsFem.makeMeshNetgen(doc, "Mesh")
        mesh.Shape = shape
        mesh.SecondOrder, mesh.SecondOrderLinear = True, False
        mesh.Glue, mesh.MaxSize, mesh.EndStep = False, 0.8, "OptimizeVolume"
        if contact:
            mesh.MinSize = 0.3
        analysis.addObject(mesh)
        doc.recompute()
        netgen = NetgenTools(mesh)
        netgen.tmpdir = mkdtemp(prefix="netgen-", dir=output)
        netgen.prepare()
        process = subprocess.run([netgen._get_python_exe(), "-X", "utf8", "-E", netgen.script_file],
                                 capture_output=True, text=True, timeout=60)
        (output / "netgen.log").write_text(process.stdout + process.stderr)
        assert process.returncode == 0 and Path(netgen.result_file).is_file(), process
        netgen.update_properties()
    else:
        assert mesher == "gmsh", mesher
        mesh = ObjectsFem.makeMeshGmsh(doc, "Mesh")
        mesh.Shape, mesh.ElementOrder, mesh.SecondOrderLinear = shape, order, False
        if contact:
            mesh.CoherenceMesh = False
        mesh.CharacteristicLengthMin, mesh.CharacteristicLengthMax = gmsh_sizes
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
    assert mesh.FemMesh.VolumeCount > 0, f"{mesher} did not generate any volume elements"
    return mesh


def main(executable, output, mesher):
    output.mkdir(parents=True, exist_ok=True)
    doc = App.newDocument("Tet10RoundTrip")
    try:
        shape = doc.addObject("Part::Cylinder", "Cylinder")
        shape.Radius, shape.Height = 1, 2
        analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
        mesh = mesh_cylinder(doc, analysis, shape, output, mesher)
        solver = make_solver(doc, analysis, mesh)
        fm = mesh.FemMesh
        faces = shape.Shape.Faces
        tags_by_height = sorted(range(1, len(faces) + 1), key=lambda i: faces[i - 1].CenterOfMass.z)
        bottom, top = tags_by_height[0], tags_by_height[-1]
        fixed = ObjectsFem.makeConstraintFixed(doc, "Fixed")
        fixed.References = [(shape, (f"Face{bottom}",))]
        analysis.addObject(fixed)
        moving = make_boundary(doc, analysis, "Displacement", [(shape, (f"Face{top}",))])
        moving.LockX = moving.LockY = False
        moving.Displacement = App.Vector(0, 0, 0.01)
        doc.recompute()

        job, ids = export_job(solver)
        assert job["schema_version"] == 2 and job["node_ids"] == ids == sorted(fm.Nodes)
        assert len(job["elements"]) == fm.VolumeCount > 0
        assert len(job["boundary_faces"]) == len(fm.Faces) > 0
        # Compare every tagged triangle against FreeCAD's native CAD-face association and midside IDs.
        curved_midsides = set()
        midsides_by_tag = {}
        coordinates = fm.Nodes
        for tag, face in enumerate(faces, 1):
            native = {triangle_edges(fm.getElementNodes(e)) for e in fm.getFacesByFace(face)}
            exported = [tuple(ids[i] for i in tri["nodes"]) for tri in job["boundary_faces"]
                        if tri["tag"] == tag]
            assert native and {triangle_edges(tri) for tri in exported} == native, tag
            assert {node for tri in exported for node in tri} == set(fm.getNodesByFace(face)), tag
            midsides_by_tag[tag] = {mid for triangle in native for edge, mid in triangle}
            for triangle in exported:
                for edge, mid in triangle_edges(triangle):
                    a, b = (coordinates[node] for node in edge)
                    if (coordinates[mid] - (a + b) * 0.5).Length > 1e-4:
                        curved_midsides.add(mid)
        assert curved_midsides
        for tag, expected_components, value in ((bottom, {0, 1, 2}, 0.0), (top, {2}, 0.01)):
            face_nodes = set(fm.getNodesByFace(faces[tag - 1]))
            actual = {(ids[entry["node"]], entry["component"]) for entry in job["dirichlet"]
                      if entry["value"] == value}
            assert actual == {(node, component) for node in face_nodes for component in expected_components}
            selected_midsides = {node for node, _ in actual} & midsides_by_tag[tag]
            assert selected_midsides and selected_midsides == midsides_by_tag[tag]

        document_path = output / f"Curved{mesher.title()}Tet10.FCStd"
        solver_name = solver.Name
        doc.saveAs(str(document_path))
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(document_path))
        reopened, reopened_ids = export_job(doc.getObject(solver_name))
        assert (reopened, reopened_ids) == (job, ids)

        source, target = output / "job.json", output / "result.json"
        source.write_text(json.dumps(reopened, indent=2) + "\n")
        process = subprocess.run([executable, source, target], capture_output=True, text=True, timeout=60)
        (output / "solver.log").write_text(process.stdout + process.stderr)
        result = json.loads(target.read_text())
        assert process.returncode == 0 and result["status"] == "converged", result.get("error")
        assert result["node_ids"] == ids
        assert result["element_connectivity"] == [entry["nodes"] for entry in job["elements"]]
        for entry in job["dirichlet"]:
            assert result["displacement"][entry["node"]][entry["component"]] == entry["value"]
        balance = math.hypot(*result["support_reaction_N"])
        assert balance <= 1e-6, balance
        print(f"PASS {mesher}: {len(job['elements'])} Tet10s, {len(job['boundary_faces'])} Tri6s, "
              f"{len(faces)} CAD face tags, {len(ids)} node IDs, {len(curved_midsides)} curved midside IDs; "
              f"restrained face midsides {len(midsides_by_tag[bottom])}/{len(midsides_by_tag[top])}; "
              f"CPU force imbalance {balance:.6g} N (tol 1e-6)")
    finally:
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), sys.argv[3] if len(sys.argv) > 3 else "gmsh")
