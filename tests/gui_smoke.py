"""Diagnostic embedded-Python GUI harness; known Qt teardown issue.
Use native_gui.FCMacro for the clean, verified native GUI integration test.
Not included in scripts/test.sh.
"""

import sys, json, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "addon"))
import FreeCAD as App
import FreeCADGui as Gui

Gui.showMainWindow()
from PySide import QtCore, QtGui
from mfem_freecad.gui import SolverPanel, register
from mfem_freecad.example import create

register()
solver = create()
panel = SolverPanel(solver)
panel.exe.setText(str(ROOT / "build-cpu/mfem-solid"))
panel.folder.setText(str(ROOT / "results/gui-test"))
Gui.Control.showDialog(panel)
loop = QtCore.QEventLoop()
QtCore.QTimer.singleShot(60000, loop.quit)
panel.start()
panel.process.finished.connect(loop.quit)
loop.exec_()
report = dict(
    log=panel.log.toPlainText(),
    progress=panel.progress.value(),
    result=solver.LastResult,
    gui=bool(App.GuiUp),
)
(ROOT / "results/gui-report.json").write_text(json.dumps(report, indent=2))
assert panel.progress.value() == 100, report
solver.Document.saveAs(str(ROOT / "results/gui-test.FCStd"))
Gui.Control.closeDialog()
Gui.getMainWindow().grab().save(str(ROOT / "results/gui-test.png"))
App.closeDocument(solver.Document.Name)
print("GUI integration passed")
