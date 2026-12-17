# SPDX-License-Identifier: MIT
from pathlib import Path

import FreeCAD as App
from .package_runtime import MANIFEST, PROJECT


class Proxy:
    Type = "Fem::SolverMFEM"
    BaseType = "Fem::FemSolverObjectPython"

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
        solver_properties(obj, require_material=False)

    def createMachine(self, obj, directory, testmode=False):
        from .machine import Machine

        return Machine(obj, directory, testmode)

    def editSupported(self):
        return False

    def isSupported(self, equation):
        # Solid mechanics is intrinsic to MFEM. No separate equation object.
        return False

    def onChanged(self, obj, name):
        if (name in ("UseFallbackMaterial", "AnalysisMode") and "Restore" not in obj.State
                and {"UseFallbackMaterial", "YoungModulus", "RecordAcceptedSubincrements",
                     "ContactPenalty", "AnalysisMode"}.issubset(obj.PropertiesList)):
            editor_modes(obj)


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
         "Default automatically uses nonlinear elasticity for Tet4 and for Tet10 with FEM Contact."),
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


def editor_modes(obj):
    for name in ("YoungModulus", "PoissonRatio"):
        obj.setEditorMode(name, 0 if obj.UseFallbackMaterial else 2)
    for name in ("AdaptiveIncrements", "MinIncrement", "MaxIncrement",
                 "IncrementGrowth", "MaxCutbacks", "RecordAcceptedSubincrements"):
        obj.setEditorMode(name, 0 if obj.AnalysisMode == "Nonlinear Tet10" else 2)
    # These are editable with units and adequate precision in Job Control.
    for name in ("RelativeTolerance", "AbsoluteTolerance", "PlaneNormal", "PlaneOffset", "ContactPenalty"):
        obj.setEditorMode(name, 0 if obj.UseFallbackMaterial else 2)


def solver_properties(obj, *, require_material):
    # Saved examples and older FCStd files may use the solver's material.
    if "UseFallbackMaterial" not in obj.PropertiesList:
        prop(obj, "Bool", "UseFallbackMaterial", not require_material, "Material",
             "Use the solver's elastic properties only if no solid FEM material is assigned.")
    if "OpenResults" not in obj.PropertiesList:
        prop(obj, "Bool", "OpenResults", True, "Results",
             "Open FreeCAD's mechanical result controls after a successful task-panel solve.")
    editor_modes(obj)
    obj.setEditorMode("LastResult", 1)
    if "LastResultObject" in obj.PropertiesList:
        obj.setEditorMode("LastResultObject", 1)
    if not obj.OutputDirectory and "WorkingDirectory" in obj.PropertiesList:
        obj.setEditorMode("OutputDirectory", 2)


def make_solver(doc, analysis=None, mesh=None, *, require_material=False):
    import ObjectsFem

    if analysis is None:
        choices = [o for o in doc.Objects if o.isDerivedFrom("Fem::FemAnalysis")]
        if App.GuiUp:
            import FemGui

            active = FemGui.getActiveAnalysis()
            if active in choices:
                analysis = active
        if analysis is None and mesh is not None:
            analysis = next((o for o in choices if mesh in o.Group), None)
        if analysis is None and len(choices) > 1:
            raise ValueError("Activate the FEM analysis that should contain this solver.")
        if analysis is None and choices:
            analysis = choices[0]
    if analysis is None:
        analysis = ObjectsFem.makeAnalysis(doc, "MFEMAnalysis")
    if analysis.Document != doc or (mesh is not None and mesh.Document != doc):
        raise ValueError("Use a mesh and analysis in the same document as the solver.")
    obj = doc.addObject("Fem::FemSolverObjectPython", "SolverMFEM")
    Proxy(obj)
    prop(obj, "Link", "Mesh", mesh, doc="Input volume mesh in this analysis. Leave empty to detect the only mesh.")
    prop(obj, "Pressure", "YoungModulus", "1000 MPa", "Material")
    prop(obj, "Float", "PoissonRatio", 0.3, "Material")
    prop(obj, "Enumeration", "Device", ["cpu", "cuda"], doc="CPU or a compatible NVIDIA CUDA device.")
    prop(obj, "Integer", "LoadSteps", 10, doc="Number of increments for nonlinear solves.")
    prop(obj, "Integer", "MaxNewtonIterations", 30, doc="Newton iteration limit for each nonlinear increment.")
    nonlinear_properties(obj)
    prop(obj, "Float", "RelativeTolerance", 1e-8)
    prop(
        obj,
        "Float",
        "AbsoluteTolerance",
        1e-9,
        doc="Absolute force residual tolerance (N)",
    )
    prop(obj, "File", "Executable", "", doc="Leave empty to select the solver for the chosen device.")
    output = (
        Path(App.getUserAppDataDir()) / "MFEM" / "results"
        if MANIFEST.is_file()
        else PROJECT / "results/freecad"
    )
    prop(obj, "Path", "OutputDirectory", "" if require_material else str(output))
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
    solver_properties(obj, require_material=require_material)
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
