# SPDX-License-Identifier: MIT
from pathlib import Path

import FreeCAD as App
from .package_runtime import MANIFEST, PROJECT, default_executable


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

    def onDocumentRestored(self, obj):
        nonlinear_properties(obj)


class BoundaryProxy(Proxy):
    Type = "Fem::ConstraintMFEM"

    def onDocumentRestored(self, obj):
        if getattr(obj, "Kind", "") == "Contact":
            if "ContactType" not in obj.PropertiesList:
                prop(obj, "Enumeration", "ContactType", ["Rigid support", "Deformable bodies (small sliding)"], "Contact")
            if "MasterFace" not in obj.PropertiesList:
                prop(obj, "LinkSub", "MasterFace", None, "Contact")
            for name in ("LockX", "LockY", "LockZ", "Displacement", "Force"):
                obj.setEditorMode(name, 2)
            if App.GuiUp:
                from .gui import BoundaryViewProvider
                BoundaryViewProvider(obj.ViewObject)


def prop(obj, typ, name, value, group="MFEM", doc=""):
    obj.addProperty("App::Property" + typ, name, group, doc)
    setattr(obj, name, value)


def nonlinear_properties(obj):
    group = "Nonlinear Tet10"
    controls = (
        ("Enumeration", "AnalysisMode", ["Default", "Nonlinear Tet10"],
         "Use the default analysis for the mesh, or CPU Tet10 neo-Hookean elasticity."),
        ("String", "LoadSchedule", "",
         'Optional JSON load_steps array. Each step has increments and curve [fraction, factor] points.'),
        ("Bool", "AdaptiveIncrements", False, "Enable adaptive step fractions."),
        ("Float", "MinIncrement", 0.02, "Minimum step fraction."),
        ("Float", "MaxIncrement", 0.25, "Maximum step fraction."),
        ("Float", "IncrementGrowth", 2.0, "Growth factor for accepted subincrements."),
        ("Integer", "MaxCutbacks", 0, "Maximum cutbacks per nominal increment."),
        ("Bool", "RecordAcceptedSubincrements", False,
         "Include accepted subincrement displacement, reactions and contact data in the result."),
    )
    for kind, name, default, help_text in controls:
        if name not in obj.PropertiesList:
            prop(obj, kind, name, default, group, help_text)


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
    nonlinear_properties(obj)
    prop(obj, "Float", "RelativeTolerance", 1e-8)
    prop(
        obj,
        "Float",
        "AbsoluteTolerance",
        1e-9,
        doc="Absolute force residual tolerance (N)",
    )
    candidates = [default_executable("mfem-solid", mode) for mode in ("cuda", "cpu")]
    prop(
        obj,
        "File",
        "Executable",
        "" if MANIFEST.is_file() else str(next((p for p in candidates if p.exists()), candidates[0])),
    )
    output = (
        Path(App.getUserAppDataDir()) / "MFEM" / "results"
        if MANIFEST.is_file()
        else PROJECT / "results/freecad"
    )
    prop(obj, "Path", "OutputDirectory", str(output))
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
    if kind == "Contact":
        prop(obj, "Enumeration", "ContactType", ["Rigid support", "Deformable bodies (small sliding)"], "Contact")
        prop(obj, "LinkSub", "MasterFace", None, "Contact",
             "Opposing planar face: rigid support or deformable body B, according to ContactType.")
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
    if kind == "Contact":
        for name in ("LockX", "LockY", "LockZ", "Displacement", "Force"):
            obj.setEditorMode(name, 2)
    if App.GuiUp:
        from .gui import BoundaryViewProvider
        BoundaryViewProvider(obj.ViewObject)
    return obj
