# SPDX-License-Identifier: MIT
"""Register MFEM in the existing FEM workbench without modifying FreeCAD."""
import FreeCAD as App
import FreeCADGui as Gui
from PySide import QtCore, QtWidgets


class SolverCommand:
    def GetResources(self):
        return dict(MenuText="MFEM", ToolTip="Add an MFEM CPU/CUDA solid solver to the active analysis", Pixmap="FEM_SolverCalculiX")

    def IsActive(self):
        import FemGui
        analysis = FemGui.getActiveAnalysis()
        return analysis is not None and analysis.Document == App.ActiveDocument

    def Activated(self):
        import FemGui
        from .model import make_solver
        if not self.IsActive():
            return
        analysis = FemGui.getActiveAnalysis()
        doc = analysis.Document
        doc.openTransaction("Add MFEM solver")
        try:
            meshes = [o for o in Gui.Selection.getSelection()
                      if o in analysis.Group and hasattr(o, "FemMesh")]
            solver = make_solver(doc, analysis, meshes[0] if len(meshes) == 1 else None)
            doc.commitTransaction()
            Gui.Selection.clearSelection()
            Gui.Selection.addSelection(solver)
        except Exception:
            doc.abortTransaction()
            raise


def _extend_menu(*args):
    try:
        if Gui.activeWorkbench().name() != "FemWorkbench":
            return
    except AttributeError:
        return
    # Locate the native solver submenu by command identity (locale independent).
    for menu in Gui.getMainWindow().menuBar().findChildren(QtWidgets.QMenu):
        names = [a.objectName() for a in menu.actions()]
        if "FEM_ConstraintContact" in names and "MFEM_Contact" not in names:
            from .gui import Command
            command = Command("Contact", "MFEM contact between faces…", "Choose contact faces and rigid or deformable body B")
            action = menu.addAction(command.label)
            action.setObjectName("MFEM_Contact")
            action.triggered.connect(lambda checked=False, c=command: c.Activated())
            menu.aboutToShow.connect(lambda a=action, c=command: a.setEnabled(c.IsActive()))
        if "FEM_SolverCalculiX" in names and "FEM_SolverMFEM" not in names:
            action = menu.addAction("MFEM")
            action.setObjectName("FEM_SolverMFEM")
            action.setToolTip(SolverCommand().GetResources()["ToolTip"])
            action.triggered.connect(lambda checked=False: Gui.runCommand("FEM_SolverMFEM"))
            menu.aboutToShow.connect(lambda a=action: a.setEnabled(SolverCommand().IsActive()))
            action.setEnabled(SolverCommand().IsActive())


def register():
    global _registered
    if globals().get('_registered', False):
        return
    Gui.addCommand("FEM_SolverMFEM", SolverCommand())
    Gui.getMainWindow().workbenchActivated.connect(
        lambda *args: QtCore.QTimer.singleShot(0, _extend_menu)
    )
    QtCore.QTimer.singleShot(0, _extend_menu)
    _registered = True
