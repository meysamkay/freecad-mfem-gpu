"""Fresh first-order Gmsh box using a staged FreeCAD/MFEM package."""

import json
import math
from pathlib import Path
import subprocess
import sys

import FreeCAD as App
import ObjectsFem
from femmesh.gmshtools import GmshTools
from PySide.QtCore import QCoreApplication


def check(package, gmsh, output):
    sys.path.insert(0, str(package))
    from mfem_freecad.bridge import export_job, import_result
    from mfem_freecad.model import make_solver
    from mfem_freecad.package_runtime import solid_executable

    qt = QCoreApplication.instance() or QCoreApplication([])
    assert qt is not None
    # This setting belongs to the disposable profile used by the check.
    App.ParamGet("User parameter:BaseApp/Preferences/Mod/Fem/Gmsh").SetString(
        "gmshBinaryPath", str(gmsh)
    )
    output.mkdir(parents=True, exist_ok=True)
    mesh_work = output / "gmsh"
    mesh_work.mkdir()
    doc = App.newDocument("PackagedFreshBox")
    try:
        box = doc.addObject("Part::Box", "Box")
        box.Length, box.Width, box.Height = 10, 2, 2
        analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
        mesh = ObjectsFem.makeMeshGmsh(doc, "BoxMesh")
        mesh.Shape = box
        mesh.WorkingDirectory = str(mesh_work)
        mesh.CharacteristicLengthMax = "1 mm"
        mesh.ElementOrder = "1st"
        analysis.addObject(mesh)
        doc.recompute()
        GmshTools(mesh).create_mesh()
        assert mesh.FemMesh.VolumeCount > 0

        def end_face(x):
            return next(f"Face{i}" for i, face in enumerate(box.Shape.Faces, 1)
                        if math.isclose(face.CenterOfMass.x, x, abs_tol=1e-9))

        fixed = ObjectsFem.makeConstraintFixed(doc, "FixedEnd")
        fixed.References = [(box, [end_face(0)])]
        moved = ObjectsFem.makeConstraintDisplacement(doc, "MovedEnd")
        moved.References = [(box, [end_face(10)])]
        moved.xFree, moved.yFree, moved.zFree = False, True, True
        moved.xDisplacement = "0.1 mm"
        for item in (fixed, moved):
            analysis.addObject(item)

        solver = make_solver(doc, analysis, mesh)
        job, ids = export_job(solver)
        exe = solid_executable("cpu", solver.Executable)
        assert exe == package / "runtime/cpu/bin/mfem-solid" and not solver.Executable
        input_path, result_path = (output / name for name in ("job.json", "result.json"))
        input_path.write_text(json.dumps(job, indent=2) + "\n")
        with (output / "solver.log").open("w") as log:
            subprocess.run([exe, input_path, result_path], stdout=log, stderr=subprocess.STDOUT,
                           check=True, timeout=30)
        result = json.loads(result_path.read_text())
        assert result["status"] == "converged" and result["device"] == "cpu"
        for x, expected in ((0, 0), (10, 0.1)):
            values = [u[0] for node, u in zip(job["nodes"], result["displacement"], strict=True)
                      if math.isclose(node[0], x, abs_tol=1e-9)]
            assert values and max(abs(value - expected) for value in values) <= 1e-10
        thrust = sum(row["value"] for row in result["reactions"] if row["component"] == 0
                     and math.isclose(job["nodes"][row["node"]][0], 10, abs_tol=1e-9))
        imbalance = math.hypot(*result["support_reaction_N"])
        assert 30. < thrust < 50. and imbalance <= 1e-6
        native = import_result(solver, result, ids)
        native_name = native.Name
        saved = output / "FreshBox.FCStd"
        doc.saveAs(str(saved))
    finally:
        App.closeDocument(doc.Name)
    reopened = App.openDocument(str(saved))
    try:
        vectors = reopened.getObject(native_name).DisplacementVectors
        assert [list(vector) for vector in vectors] == result["displacement"]
    finally:
        App.closeDocument(reopened.Name)
    print(f"PASS packaged fresh Gmsh box: {result['nodes']} nodes, {result['elements']} Tet4s, "
          f"end reaction {thrust:.9g} N, force imbalance {imbalance:.3g} N")


if __name__ == "__main__":
    check(*(Path(arg).resolve() for arg in sys.argv[1:]))
