# SPDX-License-Identifier: MIT
"""Create a contact constraint from the stock FEM task dialog and reopen the result."""
import os
from pathlib import Path

import FreeCAD as App
import FreeCADGui as Gui
import FemGui
from PySide import QtWidgets

from check_native_contact import make_contact_model


def verify_contact(out, settle, open_control, click_task_button, run_standard, backend):
    doc = App.newDocument("NativeContact")
    mw = Gui.getMainWindow()
    try:
        if "MFEM_GMSH" in os.environ:
            App.ParamGet("User parameter:BaseApp/Preferences/Mod/Fem/Gmsh").SetString(
                "gmshBinaryPath", os.environ["MFEM_GMSH"])
        solver = make_contact_model(doc, out / "contact-mesh", add_contact=False)
        solver.Device = backend
        solver.WorkingDirectory = str(out / "contact-run")
        FemGui.setActiveAnalysis(doc.Analysis)
        doc.Mesh.Visibility = False
        doc.Blocks.Visibility = True
        settle()
        panel = open_control(solver)
        add = panel.findChild(QtWidgets.QPushButton, "MFEMAddObject")
        next(a for a in add.menu().actions() if a.objectName() == "FEM_ConstraintContact").trigger()
        settle()
        contact = doc.ConstraintContact
        assert Gui.activeDocument().getInEdit().Object == contact and contact in doc.Analysis.Group
        for role, face in (("Slave", "Face11"), ("Master", "Face6")):
            Gui.Selection.clearSelection()
            Gui.Selection.addSelection(doc.Blocks, face)
            mw.findChild(QtWidgets.QToolButton, "btnAdd" + role).click()
            settle(100)
            assert mw.findChild(QtWidgets.QListWidget, "lw_references" + role).count() == 1
        slope = mw.findChild(QtWidgets.QWidget, "spbSlope")
        edit = slope.findChild(QtWidgets.QLineEdit)
        edit.setFocus()
        edit.setText("10000 MPa/mm")
        edit.editingFinished.emit()
        slope.clearFocus()
        settle()
        click_task_button(QtWidgets.QDialogButtonBox.Ok)
        assert contact.Slope.getValueAs("MPa/mm").Value == 10000
        assert [face for obj, faces in contact.References for face in faces] == ["Face11", "Face6"]
        contact.Label = "Block interface"
        doc.recompute()
        panel = open_control(solver)
        assert "Nonlinear contact (automatic)" in panel.findChild(QtWidgets.QLabel, "MFEMAnalysisInfo").text()
        assert "10000 MPa/mm" in panel.findChild(QtWidgets.QLabel, "MFEMContact").text()
        panel.findChild(QtWidgets.QPushButton, "MFEMCheck").click()
        log = panel.findChild(QtWidgets.QPlainTextEdit, "MFEMMessages").toPlainText()
        assert "Model check passed" in log and "master Tri6 facets" in log, log
        panel.grab().save(str(out / "contact-controls.png"))
        click_task_button(QtWidgets.QDialogButtonBox.Cancel)
        data = run_standard(solver)
        record = data["contact_interfaces"][0]
        assert record["active_points"] > 25 and abs(record["slave_force_N"][2] - 9.5674) < .1, record
        doc.Label = "MFEM contact"
        doc.Analysis.Label = "Two-block compression"
        doc.ConstraintDisplacement.Label = "Press down 0.03 mm"
        doc.ConstraintFixed.Label = "Fixed base"
        doc.Mesh.Label = "Second-order tetrahedra"
        doc.MaterialSolid.Label = "Elastic test material"
        doc.Blocks.Label = "Blocks with 0.01 mm gap"
        solver.Device = "cpu"
        solver.WorkingDirectory = solver.OutputDirectory = solver.LastResult = ""
        doc.Mesh.WorkingDirectory = ""
        solver.LastResultObject.Label = "Displacement and stress"
        for obj in (doc.ConstraintFixed, doc.ConstraintDisplacement, contact, doc.Blocks, doc.Mesh,
                    solver.LastResultObject, solver.LastResultObject.Mesh):
            obj.Visibility = False
        doc.Punch.ViewObject.ShapeColor = (0.28, 0.57, 0.84)
        doc.BaseBlock.ViewObject.ShapeColor = (0.87, 0.63, 0.30)
        doc.Punch.Visibility = doc.BaseBlock.Visibility = True
        Gui.Selection.clearSelection()
        Gui.activeDocument().activeView().viewAxonometric()
        Gui.activeDocument().activeView().fitAll()
        Gui.activeDocument().toggleTreeItem(doc.Analysis, 2)
        doc.recompute()
        filename = out / "NativeContact.FCStd"
        doc.saveAs(str(filename))
        App.closeDocument(doc.Name)
        filename = Path(os.environ.get("MFEM_TEST_CONTACT_EXAMPLE", filename))
        doc = App.openDocument(str(filename))
        settle(400)
        solver = doc.SolverMFEM
        assert not solver.LastResult and solver.LastResultObject
        FemGui.setActiveAnalysis(doc.Analysis)
        panel = open_control(solver)
        results = panel.findChild(QtWidgets.QPushButton, "MFEMContactResults")
        assert results and results.isVisible()
        results.click()
        settle()
        pairs = [w for w in mw.findChildren(QtWidgets.QComboBox) if w.isVisible()
                 and w.currentText() == "Block interface"]
        assert len(pairs) == 1, "Contact result missing after reopen"
        Gui.Control.closeDialog()
        settle()
        assert run_standard(solver)["contact_interfaces"][0]["active_points"] > 25
    finally:
        if doc and Gui.activeDocument():
            if Gui.activeDocument().getInEdit():
                Gui.activeDocument().resetEdit()
            App.closeDocument(doc.Name)
