# SPDX-License-Identifier: MIT
import json
from pathlib import Path
import uuid
import FreeCAD as App
import FreeCADGui as Gui
from PySide import QtCore, QtGui

try:
    from PySide import QtWidgets
except ImportError:
    QtWidgets = QtGui
from .model import make_solver, make_boundary, PROJECT
from .bridge import analysis_for, export_job, import_result, mesh_data


class ViewProvider:
    def __init__(self, view):
        view.Proxy = self

    def attach(self, view):
        self.Object = view.Object

    def doubleClicked(self, view):
        Gui.Control.showDialog(SolverPanel(view.Object))
        return True

    def getDisplayModes(self, obj):
        return []

    def getDefaultDisplayMode(self):
        return "Flat Lines"

    def dumps(self):
        return None

    def loads(self, state):
        pass


def active_solver():
    doc = App.ActiveDocument
    if not doc:
        raise ValueError("Create or open a document first.")
    selected = [
        o
        for o in Gui.Selection.getSelection()
        if getattr(getattr(o, "Proxy", None), "Type", "") == "Fem::SolverMFEM"
    ]
    choices = selected or [
        o
        for o in doc.Objects
        if getattr(getattr(o, "Proxy", None), "Type", "") == "Fem::SolverMFEM"
    ]
    if len(choices) != 1:
        raise ValueError("Select the MFEM solver in the document tree.")
    return choices[0]


def spin(value, minimum=-1e12, maximum=1e12, decimals=6):
    w = QtWidgets.QDoubleSpinBox()
    w.setDecimals(decimals)
    w.setRange(minimum, maximum)
    w.setValue(value)
    return w


class BoundaryPanel:
    def __init__(self, obj):
        self.obj = obj
        self.form = QtWidgets.QWidget()
        self.form.setWindowTitle(obj.Label)
        layout = QtWidgets.QFormLayout(self.form)
        note = QtWidgets.QLabel(
            "Selected faces are stored under References. Values use mm and N."
        )
        note.setWordWrap(True)
        layout.addRow(note)
        self.values = []
        self.locks = []
        if obj.Kind in ("Displacement", "Load"):
            for i, axis in enumerate("XYZ"):
                value = (
                    obj.Displacement[i] if obj.Kind == "Displacement" else obj.Force[i]
                )
                w = spin(value)
                self.values.append(w)
                layout.addRow(
                    axis + (" (mm)" if obj.Kind == "Displacement" else " total (N)"), w
                )
                if obj.Kind == "Displacement":
                    lock = QtWidgets.QCheckBox("Prescribe " + axis)
                    lock.setChecked(getattr(obj, "Lock" + axis))
                    self.locks.append(lock)
                    layout.addRow(lock)
        else:
            note = QtWidgets.QLabel(
                "These faces are contact candidates. Set rigid plane normal, offset and penalty in the solver panel. Allowed side: n · x ≥ offset."
            )
            note.setWordWrap(True)
            layout.addRow(note)

    def accept(self):
        o = self.obj
        if self.values:
            vec = App.Vector(*(w.value() for w in self.values))
            if o.Kind == "Displacement":
                o.Displacement = vec
                for axis, w in zip("XYZ", self.locks):
                    setattr(o, "Lock" + axis, w.isChecked())
            else:
                o.Force = vec
        o.Document.recompute()
        Gui.Control.closeDialog()
        return True

    def reject(self):
        Gui.Control.closeDialog()
        return True


class SolverPanel:
    def __init__(self, solver):
        self.solver = solver
        self.process = None
        self.cancelled = False
        self.form = QtWidgets.QWidget()
        self.form.setWindowTitle("MFEM nonlinear solid solver")
        layout = QtWidgets.QVBoxLayout(self.form)
        form = QtWidgets.QFormLayout()
        layout.addLayout(form)
        note = QtWidgets.QLabel(
            "Linear tetrahedra · compressible neo-Hookean · frictionless rigid plane\nUnits: mm, N, MPa. A single FEM material overrides the fields below."
        )
        note.setWordWrap(True)
        layout.addWidget(note)
        self.meshes = [
            o
            for o in solver.Document.Objects
            if hasattr(o, "FemMesh") and not o.Name.startswith("MFEMResultMesh")
        ]
        self.mesh = QtWidgets.QComboBox()
        for o in self.meshes:
            self.mesh.addItem(o.Label)
        if solver.Mesh in self.meshes:
            self.mesh.setCurrentIndex(self.meshes.index(solver.Mesh))
        form.addRow("Volume mesh", self.mesh)
        self.device = QtWidgets.QComboBox()
        self.device.addItems(["cpu", "cuda"])
        self.device.setCurrentText(str(solver.Device))
        form.addRow("Compute device", self.device)
        self.young = spin(solver.YoungModulus.getValueAs("MPa").Value, 0.000001)
        form.addRow("Young modulus (MPa)", self.young)
        self.nu = spin(solver.PoissonRatio, -0.99, 0.489, 4)
        form.addRow("Poisson ratio", self.nu)
        self.steps = QtWidgets.QSpinBox()
        self.steps.setRange(1, 10000)
        self.steps.setValue(solver.LoadSteps)
        form.addRow("Load increments", self.steps)
        self.iters = QtWidgets.QSpinBox()
        self.iters.setRange(1, 1000)
        self.iters.setValue(solver.MaxNewtonIterations)
        form.addRow("Newton iteration limit", self.iters)
        self.tolerance = QtWidgets.QLineEdit(str(solver.RelativeTolerance))
        form.addRow("Relative force tolerance", self.tolerance)
        self.normal = QtWidgets.QLineEdit(", ".join(str(x) for x in solver.PlaneNormal))
        form.addRow("Plane normal (x, y, z)", self.normal)
        self.offset = spin(solver.PlaneOffset.Value)
        form.addRow("Plane offset (mm)", self.offset)
        self.penalty = spin(solver.ContactPenalty, 0.000001)
        form.addRow("Contact penalty (N/mm³)", self.penalty)
        self.exe = QtWidgets.QLineEdit(solver.Executable)
        form.addRow("Solver executable", self.exe)
        self.folder = QtWidgets.QLineEdit(solver.OutputDirectory)
        form.addRow("Run output folder", self.folder)
        row = QtWidgets.QHBoxLayout()
        layout.addLayout(row)
        self.run = QtWidgets.QPushButton("Solve")
        self.cancel = QtWidgets.QPushButton("Cancel solve")
        self.cancel.setEnabled(False)
        row.addWidget(self.run)
        row.addWidget(self.cancel)
        self.progress = QtWidgets.QProgressBar()
        layout.addWidget(self.progress)
        self.log = QtWidgets.QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(5000)
        layout.addWidget(self.log)
        self.run.clicked.connect(self.start)
        self.cancel.clicked.connect(self.stop)

    def save(self):
        s = self.solver
        if not self.meshes:
            raise ValueError("Create a linear tetrahedral FEM mesh first.")
        s.Mesh = self.meshes[self.mesh.currentIndex()]
        s.Device = self.device.currentText()
        s.YoungModulus = f"{self.young.value()} MPa"
        s.PoissonRatio = self.nu.value()
        s.LoadSteps = self.steps.value()
        s.MaxNewtonIterations = self.iters.value()
        s.RelativeTolerance = float(self.tolerance.text())
        n = [float(x.strip()) for x in self.normal.text().split(",")]
        if len(n) != 3 or sum(x * x for x in n) == 0:
            raise ValueError("Plane normal requires three numbers and must be nonzero.")
        s.PlaneNormal = App.Vector(*n)
        s.PlaneOffset = self.offset.value()
        s.ContactPenalty = self.penalty.value()
        s.Executable = self.exe.text()
        s.OutputDirectory = self.folder.text()

    def start(self):
        try:
            self.save()
            job, self.ids = export_job(self.solver)
            exe = Path(self.solver.Executable).expanduser()
            if not exe.is_file():
                raise ValueError(
                    "Solver executable missing. Run scripts/build.sh, then choose build-cuda/mfem-solid or build-cpu/mfem-solid."
                )
            self.directory = Path(self.solver.OutputDirectory).expanduser() / (
                "run-" + uuid.uuid4().hex[:12]
            )
            self.directory.mkdir(parents=True)
            (self.directory / "job.json").write_text(json.dumps(job, indent=2))
            self.output = self.directory / "result.json"
            self.cancelled = False
            self.partial = ""
            self.job = job
            self.log.clear()
            self.log.appendPlainText("Run files: " + str(self.directory))
            self.progress.setValue(0)
            self.process = QtCore.QProcess(self.form)
            self.process.setProcessChannelMode(QtCore.QProcess.MergedChannels)
            self.process.readyReadStandardOutput.connect(self.read)
            self.process.finished.connect(self.finished)
            self.process.errorOccurred.connect(self.error)
            self.run.setEnabled(False)
            self.cancel.setEnabled(True)
            self.process.start(
                str(exe), [str(self.directory / "job.json"), str(self.output)]
            )
        except Exception as e:
            self.log.appendPlainText(str(e))

    def read(self):
        text = bytes(self.process.readAllStandardOutput()).decode("utf8", "replace")
        with (self.directory / "solver.log").open("a") as f:
            f.write(text)
        self.partial += text
        while "\n" in self.partial:
            line, self.partial = self.partial.split("\n", 1)
            self.log.appendPlainText(line)
            try:
                event = json.loads(line)
                if "step" in event:
                    self.progress.setValue(
                        int(100 * (event["step"] - 1) / event["steps"])
                    )
            except (ValueError, KeyError):
                pass

    def error(self, error):
        self.log.appendPlainText("Process error: " + self.process.errorString())
        if self.process.state() == QtCore.QProcess.NotRunning:
            self.run.setEnabled(True)
            self.cancel.setEnabled(False)

    def finished(self, code, *args):
        self.read()
        self.run.setEnabled(True)
        self.cancel.setEnabled(False)
        if self.cancelled:
            self.log.appendPlainText("Cancelled. No result imported.")
            return
        try:
            if not self.output.exists():
                raise ValueError(
                    f"Solver exited {code}. Inspect solver.log for compiler/runtime/device errors."
                )
            result = json.loads(self.output.read_text())
            if code != 0:
                raise ValueError(result.get("error", f"Solver exited {code}"))
            ids, nodes, elements = mesh_data(self.solver.Mesh)
            if (
                ids != self.ids
                or nodes != self.job["nodes"]
                or elements != self.job["elements"]
            ):
                raise ValueError(
                    "Mesh changed during the solve. Run again before importing results."
                )
            import_result(self.solver, result, self.ids)
            self.solver.LastResult = str(self.output)
            self.progress.setValue(100)
            self.log.appendPlainText(
                "Converged. Displacement and averaged Cauchy stress imported."
            )
            Gui.activeDocument().activeView().fitAll()
        except Exception as e:
            self.log.appendPlainText("Result not imported: " + str(e))

    def stop(self):
        self.cancelled = True
        if self.process and self.process.state() != QtCore.QProcess.NotRunning:
            self.process.terminate()
            QtCore.QTimer.singleShot(3000, self.kill_if_running)

    def kill_if_running(self):
        if (
            self.cancelled
            and self.process
            and self.process.state() != QtCore.QProcess.NotRunning
        ):
            self.process.kill()

    def accept(self):
        if self.process and self.process.state() != QtCore.QProcess.NotRunning:
            return False
        try:
            self.save()
        except Exception as e:
            self.log.appendPlainText(str(e))
            return False
        Gui.Control.closeDialog()
        return True

    def reject(self):
        if self.process and self.process.state() != QtCore.QProcess.NotRunning:
            self.stop()
            return False
        Gui.Control.closeDialog()
        return True


class Command:
    def __init__(self, kind, label, tip):
        self.kind = kind
        self.label = label
        self.tip = tip

    def GetResources(self):
        return dict(MenuText=self.label, ToolTip=self.tip)

    def IsActive(self):
        return self.kind == "Example" or App.ActiveDocument is not None

    def Activated(self):
        try:
            if self.kind == "Example":
                from .example import create

                solver = create()
                Gui.Control.showDialog(SolverPanel(solver))
                return
            if self.kind == "Create":
                mesh = next(
                    (o for o in Gui.Selection.getSelection() if hasattr(o, "FemMesh")),
                    None,
                )
                solver = make_solver(App.ActiveDocument, mesh=mesh)
                Gui.Control.showDialog(SolverPanel(solver))
                return
            solver = active_solver()
            if self.kind == "Run":
                Gui.Control.showDialog(SolverPanel(solver))
                return
            refs = [
                (s.Object, list(s.SubElementNames))
                for s in Gui.Selection.getSelectionEx()
                if s.SubElementNames
            ]
            if not refs:
                raise ValueError(
                    "Select one or more solid faces first (Ctrl-click for multiple faces)."
                )
            obj = make_boundary(solver.Document, analysis_for(solver), self.kind, refs)
            Gui.Control.showDialog(BoundaryPanel(obj))
        except Exception as e:
            QtWidgets.QMessageBox.warning(None, "MFEM Solid", str(e))


def register():
    for kind, label, tip in [
        ("Create", "Add MFEM solver", "Create an MFEM solver in a FEM analysis"),
        (
            "Displacement",
            "Prescribed displacement",
            "Select faces; prescribe components or fix them to zero",
        ),
        ("Load", "Surface force", "Select faces; apply a total force in N"),
        (
            "Contact",
            "Contact faces",
            "Select faces contacting a frictionless rigid plane",
        ),
        (
            "Run",
            "Solve / settings",
            "Configure and solve with progress and cancellation",
        ),
        (
            "Example",
            "Nonlinear example",
            "Create a ready-to-solve tetrahedral tension example",
        ),
    ]:
        Gui.addCommand("MFEM_" + kind, Command(kind, label, tip))
