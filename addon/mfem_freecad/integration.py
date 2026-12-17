# SPDX-License-Identifier: MIT
"""Expose the MFEM solver through FreeCAD's existing FEM commands."""
from pathlib import Path
import sys

import FreeCAD as App
import FreeCADGui as Gui

ICON = str(Path(__file__).with_name("SolverMFEM.svg"))
_manipulator = None


class SolverCommand:
    def GetResources(self):
        return dict(
            MenuText="Solver MFEM",
            ToolTip="Add the MFEM solid mechanics solver to the active analysis (CPU or CUDA)",
            Pixmap=ICON,
        )

    def IsActive(self):
        if App.ActiveDocument is None or Gui.Control.activeDialog():
            return False
        import FemGui

        analysis = FemGui.getActiveAnalysis()
        return analysis is not None and analysis.Document == App.ActiveDocument

    def Activated(self):
        if not self.IsActive():
            return
        import FemGui
        from .bridge import input_meshes
        from .model import make_solver

        analysis = FemGui.getActiveAnalysis()
        doc = analysis.Document
        meshes = input_meshes(analysis)
        selected = [o for o in Gui.Selection.getSelection() if o in meshes]
        choices = selected or meshes
        doc.openTransaction("Add MFEM solver")
        try:
            solver = make_solver(doc, analysis, choices[0] if len(choices) == 1 else None,
                                 require_material=True)
            doc.commitTransaction()
        except Exception:
            doc.abortTransaction()
            raise
        Gui.activeDocument().toggleTreeItem(analysis, 2)
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(solver)


class FemTools:
    """FreeCAD creates, translates and updates the same action in both places."""

    def modifyMenuBar(self):
        return [{"insert": "FEM_SolverMFEM", "menuItem": "FEM_SolverElmer", "after": True}]

    def modifyToolBars(self):
        return [{"insert": "FEM_SolverMFEM", "toolItem": "FEM_SolverElmer", "after": True}]

    def slotInEdit(self, view_provider):
        # FreeCAD 1.1.4's native mechanical result labels use getViewer().
        # With Python 3.14 the C++ viewer can drop the final Python reference
        # outside the GIL on close. Keep it alive through Qt's destroyed signal.
        if not hasattr(view_provider.Object, "SolverDiagnostics"):
            return
        view = view_provider.Document.activeView()
        if view and hasattr(view, "graphicsView"):
            widget = view.graphicsView()
            if not widget.property("MFEMResultViewer"):
                widget.destroyed.connect(lambda *_, viewer=view.getViewer(): None)
                widget.setProperty("MFEMResultViewer", True)


def register():
    global _manipulator
    if _manipulator is not None:
        return
    if "BUILD_FEM_VTK_PYTHON" in App.__cmake__ and App.Version()[:2] == ["1", "1"]:
        # FreeCAD 1.1 unloads a newly imported VTK after its compatibility
        # probe. VTK 9.7 template overrides cannot be initialized twice.
        # Import just the namespace so FEM retains its own checked modules.
        try:
            import vtkmodules  # noqa: F401
        except ImportError:
            pass
    Gui.addCommand("FEM_SolverMFEM", SolverCommand())
    _manipulator = FemTools()
    Gui.addWorkbenchManipulator(_manipulator)
    if sys.version_info[:2] == (3, 14) and App.Version()[:3] == ["1", "1", "4"]:
        Gui.addDocumentObserver(_manipulator)
