# SPDX-License-Identifier: MIT
from pathlib import Path
import FreeCAD as App

PROJECT = Path(__file__).resolve().parents[2]


class Proxy:
    Type = "Fem::SolverMFEM"

    def __init__(self, obj):
        obj.Proxy = self

    def execute(self, obj):
        pass

    def dumps(self):
        return None

    def loads(self, state):
        pass


class BoundaryProxy(Proxy):
    Type = "Fem::ConstraintMFEM"


def prop(obj, typ, name, value, group="MFEM", doc=""):
    obj.addProperty("App::Property" + typ, name, group, doc)
    setattr(obj, name, value)


def make_solver(doc, analysis=None, mesh=None):
    import ObjectsFem

    if analysis is None:
        analysis = next(
            (o for o in doc.Objects if o.isDerivedFrom("Fem::FemAnalysis")), None
        )
    if analysis is None:
        analysis = ObjectsFem.makeAnalysis(doc, "MFEMAnalysis")
    obj = doc.addObject("Fem::FemSolverObjectPython", "SolverMFEM")
    Proxy(obj)
    prop(obj, "Link", "Mesh", mesh)
    prop(obj, "Pressure", "YoungModulus", "1000 MPa", "Material")
    prop(obj, "Float", "PoissonRatio", 0.3, "Material")
    prop(obj, "Enumeration", "Device", ["cpu", "cuda"])
    prop(obj, "Integer", "LoadSteps", 10)
    prop(obj, "Integer", "MaxNewtonIterations", 30)
    prop(obj, "Float", "RelativeTolerance", 1e-8)
    prop(
        obj,
        "Float",
        "AbsoluteTolerance",
        1e-9,
        doc="Absolute force residual tolerance (N)",
    )
    candidates = [PROJECT / "build-cuda/mfem-solid", PROJECT / "build-cpu/mfem-solid"]
    prop(
        obj,
        "File",
        "Executable",
        str(next((p for p in candidates if p.exists()), candidates[0])),
    )
    prop(obj, "Path", "OutputDirectory", str(PROJECT / "results/freecad"))
    prop(obj, "Vector", "PlaneNormal", App.Vector(0, 0, 1), "Contact")
    prop(
        obj,
        "Distance",
        "PlaneOffset",
        "0 mm",
        "Contact",
        "Allowed half-space: normal dot position >= offset",
    )
    prop(
        obj,
        "Float",
        "ContactPenalty",
        100000.0,
        "Contact",
        "Penalty in N/mm^3; increase and verify penetration convergence",
    )
    prop(obj, "String", "LastResult", "", "Results")
    analysis.addObject(obj)
    if App.GuiUp:
        from .gui import ViewProvider

        ViewProvider(obj.ViewObject)
    doc.recompute()
    return obj


def make_boundary(doc, analysis, kind, references=(), node_ids=()):
    obj = doc.addObject("App::FeaturePython", "MFEM" + kind)
    BoundaryProxy(obj)
    prop(obj, "String", "Kind", kind)
    obj.setEditorMode("Kind", 1)
    prop(obj, "LinkSubList", "References", list(references))
    prop(
        obj,
        "IntegerList",
        "NodeIDs",
        list(node_ids),
        doc="Explicit FreeCAD mesh node IDs, used for mesh-only models",
    )
    for axis in "XYZ":
        prop(obj, "Bool", "Lock" + axis, True, "Displacement")
    prop(
        obj,
        "Vector",
        "Displacement",
        App.Vector(),
        "Displacement",
        "Prescribed displacement components in mm",
    )
    prop(
        obj,
        "Vector",
        "Force",
        App.Vector(0, 0, -1),
        "Load",
        "Total force in N, distributed by surface nodal area",
    )
    analysis.addObject(obj)
    if App.GuiUp:
        obj.ViewObject.Proxy = 0
    return obj
