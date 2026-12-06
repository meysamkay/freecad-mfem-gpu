"""Exercise the flat Tri6/Tet10 reference with a saved FreeCAD section and result."""

import json
from pathlib import Path
import subprocess
import sys

import FreeCAD as App
import Fem
import ObjectsFem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
from mfem_freecad.bridge import mesh_data
from mfem_freecad.gmsh_tet10 import FREECAD_TO_H1
from mfem_freecad.shell_section import import_shell_result, make_section, section_payload


def setup(path):
    doc = App.newDocument("ShellSolidFixture")
    analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
    fm = Fem.FemMesh()
    nodes = [(0, 0, 0), (4, 0, 0), (0, 3, 0), (0, 0, 2),
             (2, 0, 0), (0, 1.5, 0), (0, 0, 1), (2, 1.5, 0), (2, 0, 1), (0, 1.5, 1)]
    for i, xyz in enumerate(nodes, 1):
        fm.addNode(*xyz, i)
    fm.addVolume([FREECAD_TO_H1.index(i) + 1 for i in range(10)], 10)
    fm.addFace([1, 2, 3, 5, 8, 6], 11)
    mesh = doc.addObject("Fem::FemMeshObject", "MixedMesh")
    mesh.FemMesh = fm
    analysis.addObject(mesh)
    section = make_section(analysis, mesh)
    section.FaceNodeIDs = [1, 2, 3, 5, 8, 6]
    section.Offset = "0.25 mm"
    material = dict(E1_MPa=120000, E2_MPa=12000, nu12=.25, G12_MPa=6500, G13_MPa=5000, G23_MPa=3000)
    section.PlyStack = json.dumps([dict(material, thickness_mm=.4, angle_rad=0),
                                   dict(material, thickness_mm=.6, angle_rad=.7853981633974483)])
    expected = section_payload(section)
    doc.recompute()
    doc.saveAs(str(path))
    App.closeDocument(doc.Name)
    return expected


def verify(doc, raw, node_ids, face_nodes):
    obj = doc.MFEMShellSolidResult
    assert obj.ShellSection == doc.MFEMShellSection
    assert obj.NodeNumbers == node_ids and obj.ShellNodeIDs == face_nodes
    assert obj.PlyIndex == raw["ply_index"]
    assert obj.PlyFraction == raw["ply_fraction"] and obj.ActionBackend == raw["action_backend"]
    for actual, expected in zip(obj.DisplacementVectors, raw["displacement_mm"], strict=True):
        assert max(abs(a - b) for a, b in zip(actual, expected, strict=True)) <= 1e-12
    for actual, expected in zip(obj.ShellRotationsRad, raw["shell_rotation_rad"], strict=True):
        assert max(abs(a - b) for a, b in zip(actual, [*expected, 0], strict=True)) <= 1e-12
    assert max(abs(a - b) for a, b in zip(obj.PlyStressMPa, raw["ply_stress_MPa"], strict=True)) <= 1e-12
    fm = obj.Mesh.FemMesh
    assert len(fm.Faces) == 1 and set(fm.getElementNodes(fm.Faces[0])) == set(face_nodes)


def run(executable, backend, output):
    output.mkdir(parents=True, exist_ok=True)
    input_doc, input_json = output / "ShellSetup.FCStd", output / "shell-solid.json"
    result_doc, result_json = output / "ShellSolidResult.FCStd", output / "result.json"
    expected = setup(input_doc)
    doc = App.openDocument(str(input_doc))
    section = doc.MFEMShellSection
    assert section_payload(section) == expected
    ids, xyz, cells = mesh_data(section.Mesh, nodes_per_element=10)
    assert len(cells) == 1
    order = [cells[0][slot] for slot in FREECAD_TO_H1]
    node_ids = [ids[i] for i in order]
    face_nodes = [node_ids[i] for i in (0, 1, 2, 4, 7, 5)]
    input_json.write_text(json.dumps({"nodes_mm": [xyz[i] for i in order], "node_ids": node_ids,
                                      "section": expected}, indent=2) + "\n")
    subprocess.run([str(executable), backend, str(input_json), str(result_json)], check=True)
    raw = json.loads(result_json.read_text())
    assert raw["action_backend"] == backend
    import_shell_result(doc.Analysis, section, node_ids, raw)
    verify(doc, raw, node_ids, face_nodes)
    doc.saveAs(str(result_doc))
    App.closeDocument(doc.Name)
    doc = App.openDocument(str(result_doc))
    assert section_payload(doc.MFEMShellSection) == expected
    verify(doc, raw, node_ids, face_nodes)
    App.closeDocument(doc.Name)
    print(f"PASS FreeCAD {backend} shell section and saved shell/solid result fields")


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), sys.argv[2], Path(sys.argv[3]).resolve())
