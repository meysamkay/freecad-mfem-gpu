# SPDX-License-Identifier: MIT
import json
import FreeCAD as App
import Fem
import ObjectsFem
from .model import PROJECT, make_solver, make_boundary


def create(mode="tension"):
    job = json.loads((PROJECT / "examples" / (mode + ".json")).read_text())
    doc = App.newDocument("MFEM_" + mode)
    analysis = ObjectsFem.makeAnalysis(doc, "MFEMAnalysis")
    fm = Fem.FemMesh()
    for i, p in enumerate(job["nodes"], 1):
        fm.addNode(*p, i)
    for i, conn in enumerate(job["elements"], 1):
        fm.addVolume([a + 1 for a in conn], i)
    mesh = doc.addObject("Fem::FemMeshObject", "VolumeMesh")
    mesh.FemMesh = fm
    analysis.addObject(mesh)
    solver = make_solver(doc, analysis, mesh)
    solver.LoadSteps = job["solver"]["steps"]
    # Combine identical prescribed vectors/masks into boundary objects.
    pernode = {}
    for b in job["dirichlet"]:
        pernode.setdefault(b["node"], {})[b["component"]] = b["value"]
    groups = {}
    for n, bc in pernode.items():
        groups.setdefault(tuple(sorted(bc.items())), []).append(n + 1)
    for bc, ids in groups.items():
        obj = make_boundary(doc, analysis, "Displacement", node_ids=ids)
        values = [0.0, 0.0, 0.0]
        locks = [False] * 3
        for c, v in bc:
            values[c] = v
            locks[c] = True
        obj.Displacement = App.Vector(*values)
        for axis, lock in zip("XYZ", locks):
            setattr(obj, "Lock" + axis, lock)
    if "contact" in job:
        make_boundary(
            doc,
            analysis,
            "Contact",
            node_ids=[a["node"] + 1 for a in job["contact"]["nodes"]],
        )
    doc.recompute()
    if App.GuiUp:
        import FreeCADGui as Gui

        Gui.activeDocument().activeView().viewAxonometric()
        Gui.activeDocument().activeView().fitAll()
    return solver
