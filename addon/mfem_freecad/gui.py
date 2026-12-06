# SPDX-License-Identifier: MIT
import json
from pathlib import Path
from sys import float_info
import uuid
import FreeCAD as App
import FreeCADGui as Gui
from PySide import QtCore, QtGui

try:
    from PySide import QtWidgets
except ImportError:
    QtWidgets = QtGui
from .model import make_solver, make_boundary, prop, PROJECT
from .package_runtime import MANIFEST, solid_executable
from .bridge import analysis_for, export_job, import_result
from .contact import object_name
from .material_calibration import calibration_text, normalized, set_calibration
from .result_data import ResultDataPanel, latest_result


class ViewProvider:
    def __init__(self, view):
        view.Proxy = self

    def attach(self, view):
        self.Object = view.Object

    def setEdit(self, view, mode=0):
        Gui.Control.showDialog(SolverPanel(view.Object))
        return True

    def unsetEdit(self, view, mode=0):
        Gui.Control.closeDialog()
        return True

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
    if not selected and len(choices) > 1:
        import FemGui
        analysis = FemGui.getActiveAnalysis()
        choices = [s for s in choices if analysis_for(s) == analysis]
    if len(choices) != 1:
        raise ValueError("Select the MFEM solver in the document tree.")
    return choices[0]


def spin(value, minimum=-1e12, maximum=1e12, decimals=6):
    w = QtWidgets.QDoubleSpinBox()
    w.setDecimals(decimals)
    w.setRange(minimum, maximum)
    w.setValue(value)
    return w


def create_general_contact(solver, kind):
    from .general_contact import make_pair, make_surface, suggest_pairs

    analysis = analysis_for(solver)
    parent = Gui.getMainWindow()
    if kind == "ContactSet":
        refs = [(item.Object, list(item.SubElementNames)) for item in Gui.Selection.getSelectionEx()
                if item.SubElementNames]
        if not refs:
            raise ValueError("Select CAD faces for the contact set.")
        label, ok = QtWidgets.QInputDialog.getText(parent, "New contact set", "Set name")
        if not ok:
            return
        create = lambda: make_surface(analysis, label, refs)
    else:
        distance = 0.1
        if kind == "SuggestPairs":
            distance, ok = QtWidgets.QInputDialog.getDouble(
                parent, "Suggest contact pairs", "Search distance (mm)", distance, 0, 1e6, 6)
            if not ok:
                return
            candidates = list(suggest_pairs(analysis, distance))
            if not candidates:
                raise ValueError("No unpaired contact sets on separate CAD objects are within this distance.")
            labels = [f"{a.Label} [{a.Name}] ↔ {b.Label} [{b.Name}]" for a, b in candidates]
            label, ok = QtWidgets.QInputDialog.getItem(parent, "Add suggested pair", "Contact sets", labels, 0, False)
            if not ok:
                return
            slave, master = candidates[labels.index(label)]
        else:
            selected = [obj for obj in Gui.Selection.getSelection()
                        if getattr(obj, "MFEMContactRole", None) == "Surface"]
            if len(selected) != 2:
                raise ValueError("Select two named contact sets in slave, master order.")
            slave, master = selected
        create = lambda: make_pair(analysis, slave, master, solver.ContactPenalty, distance)
    doc = solver.Document
    doc.openTransaction("Define MFEM general contact")
    try:
        obj = create()
        doc.recompute()
    except Exception:
        doc.abortTransaction()
        raise
    doc.commitTransaction()
    Gui.Selection.clearSelection()
    Gui.Selection.addSelection(obj)


class BoundaryViewProvider(ViewProvider):
    def getIcon(self):
        return ":/icons/FEM_ConstraintContact.svg"

    def doubleClicked(self, view):
        obj = view.Object
        if obj.Kind == "Contact":
            analysis = next(a for a in obj.InList if a.isDerivedFrom("Fem::FemAnalysis"))
            solvers = [s for s in analysis.Group if getattr(getattr(s, "Proxy", None), "Type", "") == "Fem::SolverMFEM"]
            if len(solvers) != 1:
                QtWidgets.QMessageBox.warning(None, "MFEM contact", "Keep one MFEM solver in this analysis.")
                return True
            Gui.Control.showDialog(ContactPanel(solvers[0], obj))
        else:
            Gui.Control.showDialog(BoundaryPanel(obj))
        return True

    def setEdit(self, view, mode=0):
        return self.doubleClicked(view)


class ContactPanel:
    """Stage selections until OK; cancelling never creates a boundary object."""
    def __init__(self, solver, obj=None):
        self.solver, self.obj = solver, obj
        self.doc = solver.Document
        self.visibility = {o.Name: o.ViewObject.Visibility for o in self.doc.Objects}
        self.refs = list(obj.References) if obj else []
        self.master = getattr(obj, "MasterFace", None) if obj else None
        self.form = QtWidgets.QWidget()
        self.form.setWindowTitle("Contact between faces")
        layout = QtWidgets.QVBoxLayout(self.form)
        note = QtWidgets.QLabel("Choose contact faces on body A and one opposing flat face on body B. Contact is frictionless; choose whether body B is rigid or deformable.")
        note.setWordWrap(True)
        layout.addWidget(note)
        self.contact_type = QtWidgets.QComboBox()
        self.contact_type.addItems(["Rigid support", "Deformable bodies (small sliding)"])
        self.contact_type.setCurrentText(getattr(obj, "ContactType", "Rigid support") if obj else "Rigid support")
        layout.addWidget(self.contact_type)
        self.body_label = QtWidgets.QLabel()
        self.master_label = QtWidgets.QLabel()
        for title, label, callback in [("1. Body A contact faces", self.body_label, self.use_body),
                                        ("2. Body B opposing face", self.master_label, self.use_master)]:
            box = QtWidgets.QGroupBox(title)
            row = QtWidgets.QVBoxLayout(box)
            label.setWordWrap(True)
            row.addWidget(label)
            button = QtWidgets.QPushButton("Use selected face(s)" if label == self.body_label else "Use selected face")
            button.clicked.connect(callback)
            row.addWidget(button)
            layout.addWidget(box)
        hint = QtWidgets.QLabel("Click a face in the view (Ctrl-click for multiple body faces), then click its Use selected button. For hidden faces, choose an object and face below.")
        hint.setWordWrap(True)
        layout.addWidget(hint)
        picker = QtWidgets.QFormLayout()
        self.objects = [o for o in self.doc.Objects if hasattr(o, "Shape") and getattr(o.Shape, "Faces", None)]
        self.object_combo = QtWidgets.QComboBox()
        for o in self.objects:
            self.object_combo.addItem(o.Label + " [" + o.Name + "]")
        self.face_combo = QtWidgets.QComboBox()
        picker.addRow("Object", self.object_combo)
        picker.addRow("Face", self.face_combo)
        layout.addLayout(picker)
        self.object_combo.currentIndexChanged.connect(self.populate_faces)
        self.face_combo.currentIndexChanged.connect(self.highlight)
        self.populate_faces()
        buttons = QtWidgets.QHBoxLayout()
        for title, callback in [("Add as body face", self.add_body), ("Use as opposing face", self.add_master)]:
            button = QtWidgets.QPushButton(title)
            button.clicked.connect(callback)
            buttons.addWidget(button)
        layout.addLayout(buttons)
        clear = QtWidgets.QPushButton("Clear body faces")
        clear.clicked.connect(self.clear_body)
        layout.addWidget(clear)
        form = QtWidgets.QFormLayout()
        self.penalty = spin(solver.ContactPenalty, 0.000001)
        self.penalty.setToolTip("Pressure per millimetre of penetration. Higher values reduce penetration but can make convergence harder.")
        form.addRow("Contact stiffness (N/mm³)", self.penalty)
        layout.addLayout(form)
        stiffness_hint = QtWidgets.QLabel("Contact pressure = stiffness × penetration. Higher stiffness reduces penetration but can make solving harder. This value is shared by the analysis.")
        stiffness_hint.setWordWrap(True)
        layout.addWidget(stiffness_hint)
        self.manual = QtWidgets.QCheckBox("Use existing solver plane instead of a support face (advanced)")
        self.manual.setChecked(bool(obj and not self.master))
        self.manual.toggled.connect(self.update_preview)
        layout.addWidget(self.manual)
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        limit = self.limit = QtWidgets.QLabel()
        limit.setWordWrap(True)
        layout.addWidget(limit)
        self.contact_type.currentIndexChanged.connect(self.mode_changed)
        self.mode_changed()
        # CAD faces must be pickable even when a previous result is on screen.
        for o in self.doc.Objects:
            if hasattr(o, "FemMesh"):
                o.ViewObject.Visibility = False
        for body, _ in self.refs:
            self.show_geometry(body)
        if self.master:
            self.show_geometry(self.master[0])
        geometry = getattr(solver.Mesh, "Shape", None) if solver.Mesh else None
        if hasattr(geometry, "ViewObject"):
            self.show_geometry(geometry)

    def mode_changed(self, *args):
        deformable = self.contact_type.currentIndex() == 1
        if deformable:
            self.manual.setChecked(False)
        self.manual.setVisible(not deformable)
        self.limit.setText(
            "Mesh BOTH bodies as separate solids in one mesh. Planar, parallel, fully overlapping faces only; use the smaller/finer face as A. Both bodies use the same material. One contact pair; no friction. Reference projections stay fixed: sliding is limited to 10% of the master triangle altitude and surface rotation to 5°."
            if deformable else
            "Body B defines an infinite rigid plane; its edges do not limit contact. One plane per analysis. Mesh only body A.")
        self.update_preview()

    def show_geometry(self, obj):
        if getattr(obj, "Links", None):
            obj.ViewObject.Visibility = False
            for child in obj.Links:
                self.show_geometry(child)
            return
        obj.ViewObject.Visibility = True
        for parent in obj.InListRecursive:
            if hasattr(parent, "Shape") and getattr(parent.Shape, "Faces", None):
                parent.ViewObject.Visibility = False

    def restore_visibility(self):
        for name, visible in self.visibility.items():
            obj = self.doc.getObject(name)
            if obj:
                obj.ViewObject.Visibility = visible

    def isAllowedAlterSelection(self):
        return True

    def isAllowedAlterDocument(self):
        return False

    def populate_faces(self, *args):
        self.face_combo.blockSignals(True)
        self.face_combo.clear()
        if self.object_combo.currentIndex() >= 0:
            obj = self.objects[self.object_combo.currentIndex()]
            for i, face in enumerate(obj.Shape.Faces, 1):
                p = face.CenterOfMass
                self.face_combo.addItem(f"Face{i} — centre ({p.x:.3g}, {p.y:.3g}, {p.z:.3g}) mm")
        self.face_combo.blockSignals(False)

    def picked(self):
        if self.object_combo.currentIndex() < 0 or self.face_combo.currentIndex() < 0:
            raise ValueError("Create the block and rigid support geometry first.")
        return self.objects[self.object_combo.currentIndex()], ("Face" + str(self.face_combo.currentIndex() + 1),)

    def highlight(self, *args):
        try:
            obj, names = self.picked()
            self.show_geometry(obj)
            Gui.Selection.clearSelection()
            Gui.Selection.addSelection(obj, names[0])
        except ValueError:
            pass

    def selected(self):
        refs = []
        for selection in Gui.Selection.getSelectionEx():
            if selection.Object.Document != self.doc:
                raise ValueError("Select faces in this solver's document.")
            names = selection.SubElementNames
            if not names or any(not n.startswith("Face") for n in names):
                raise ValueError("Select CAD faces, not whole objects, edges or mesh facets.")
            refs.append((selection.Object, tuple(names)))
        if not refs:
            raise ValueError("Select a CAD face in the view first, or use the object/face picker.")
        return refs

    def capture(self, master=False, picker=False):
        try:
            refs = [self.picked()] if picker else self.selected()
            if master:
                if sum(len(names) for _, names in refs) != 1:
                    raise ValueError("Choose exactly one flat opposing face on body B.")
                self.master = refs[0]
                self.manual.setChecked(False)
            elif picker:
                obj, names = refs[0]
                existing = [(o, n) for o, ns in self.refs for n in ns]
                if (obj, names[0]) not in existing:
                    self.refs.append((obj, names))
            else:
                self.refs = refs
            Gui.Selection.clearSelection()
            self.update_preview()
        except Exception as e:
            self.status.setText(str(e))

    def use_body(self):
        self.capture()

    def use_master(self):
        self.capture(master=True)

    def add_body(self):
        self.capture(picker=True)

    def add_master(self):
        self.capture(master=True, picker=True)

    def clear_body(self):
        self.refs = []
        self.update_preview()

    def update_preview(self, *args):
        self.body_label.setText("\n".join(o.Label + ": " + ", ".join(ns) for o, ns in self.refs) or "No body faces selected")
        self.master_label.setText(self.master[0].Label + ": " + ", ".join(self.master[1]) if self.master else "No opposing face selected")
        try:
            if self.manual.isChecked():
                self.status.setText("Using the normal and offset in the solver settings.")
                return
            from .contact import contact_plane
            normal, offset, gap = contact_plane(self.refs, self.master)
            description = "Both contact surfaces move and exchange equal/opposite forces." if self.contact_type.currentIndex() == 1 else "Plane position is calculated automatically from the support face."
            self.status.setText(f"Initial gap: {gap:.6g} mm\n{description}")
        except ValueError as e:
            self.status.setText(str(e))

    def accept(self):
        try:
            if not self.refs and not (self.obj and self.obj.NodeIDs and self.manual.isChecked()):
                raise ValueError("Choose the deformable contact faces first.")
            plane = None
            if not self.manual.isChecked():
                from .contact import contact_plane
                plane = contact_plane(self.refs, self.master)
            self.doc.openTransaction("Set MFEM contact faces")
            try:
                obj = self.obj or make_boundary(self.doc, analysis_for(self.solver), "Contact")
                if "MasterFace" not in obj.PropertiesList:
                    obj.addProperty("App::PropertyLinkSub", "MasterFace", "Contact")
                if "ContactType" not in obj.PropertiesList:
                    obj.addProperty("App::PropertyEnumeration", "ContactType", "Contact")
                    obj.ContactType = ["Rigid support", "Deformable bodies (small sliding)"]
                obj.ContactType = self.contact_type.currentText()
                obj.References = self.refs
                if self.refs:
                    obj.NodeIDs = []
                obj.MasterFace = self.master if plane else None
                self.solver.ContactPenalty = self.penalty.value()
                if plane:
                    self.solver.PlaneNormal, self.solver.PlaneOffset = plane[:2]
                    suffix = " (deformable)" if self.contact_type.currentIndex() == 1 else " (rigid)"
                    obj.Label = "Contact: " + self.refs[0][0].Label + " ↔ " + self.master[0].Label + suffix
                BoundaryViewProvider(obj.ViewObject)
                self.doc.recompute()
                self.doc.commitTransaction()
            except Exception:
                self.doc.abortTransaction()
                raise
            Gui.Selection.clearSelection()
            self.restore_visibility()
            Gui.Control.closeDialog()
            return True
        except Exception as e:
            self.status.setText(str(e))
            return False

    def reject(self):
        Gui.Selection.clearSelection()
        self.restore_visibility()
        Gui.Control.closeDialog()
        return True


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


class MaterialCalibrationPanel:
    def __init__(self, material):
        self.material = material
        self.form = QtWidgets.QWidget()
        self.form.setWindowTitle(f"Calibrated material — {material.Label}")
        layout = QtWidgets.QVBoxLayout(self.form)
        note = QtWidgets.QLabel("Edit or import one MFEM material record. Use MPa and kg/m³ for numeric "
                                "values or include units in quantity strings. Clear the text to use native values.")
        note.setWordWrap(True)
        layout.addWidget(note)
        self.text = QtWidgets.QPlainTextEdit(calibration_text(material))
        self.text.setPlaceholderText('{"model": "isotropic", "young_modulus": "2 GPa", "poisson_ratio": 0.3}')
        layout.addWidget(self.text)
        self.import_button = QtWidgets.QPushButton("Import JSON…")
        self.import_button.clicked.connect(self.load_file)
        layout.addWidget(self.import_button)

    def load_file(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self.form, "Import calibrated material", "", "JSON (*.json)")
        if not path:
            return
        try:
            text = Path(path).read_text(encoding="utf-8-sig")
            if normalized(text) is None:
                raise ValueError("Import one JSON material object.")
            self.text.setPlainText(text)
        except (ValueError, OSError) as error:
            QtWidgets.QMessageBox.warning(self.form, "Calibrated material", str(error))

    def accept(self):
        doc = self.material.Document
        doc.openTransaction("Edit MFEM material calibration")
        try:
            set_calibration(self.material, self.text.toPlainText())
            doc.recompute()
        except Exception as error:
            doc.abortTransaction()
            QtWidgets.QMessageBox.warning(self.form, "Calibrated material", str(error))
            return False
        doc.commitTransaction()
        Gui.Control.closeDialog()
        return True

    def reject(self):
        Gui.Control.closeDialog()
        return True


class SolverPanel:
    def __init__(self, solver):
        self.solver = solver
        self.document = solver.Document
        self.document_name = self.document.Name
        self.solver_name = solver.Name
        self.run_mesh = solver.Mesh
        self.run_analysis = analysis_for(solver)
        self.process = None
        self.running = False
        self.cancelled = False
        self.form_alive = True
        self.form = QtWidgets.QWidget()
        self.form.destroyed.connect(self.form_destroyed)
        self.form.setWindowTitle("MFEM solid solver")
        layout = QtWidgets.QVBoxLayout(self.form)
        form = QtWidgets.QFormLayout()
        layout.addLayout(form)
        note = QtWidgets.QLabel(
            "Tetrahedra, Hex8, Wedge6 and Pyramid5. Wedge, pyramid and mixed linear meshes use CPU.\n"
            "Nonlinear Tet10 requires a Tet10 mesh and CPU. Units: mm, N, MPa."
        )
        note.setWordWrap(True)
        layout.addWidget(note)
        analysis = analysis_for(solver)
        self.meshes = [
            o
            for o in (analysis.Group if analysis else ())
            if hasattr(o, "FemMesh") and not o.Name.startswith("MFEMResultMesh")
        ]
        self.mesh = QtWidgets.QComboBox()
        for o in self.meshes:
            self.mesh.addItem(o.Label)
        if solver.Mesh in self.meshes:
            self.mesh.setCurrentIndex(self.meshes.index(solver.Mesh))
        elif len(self.meshes) != 1:
            self.mesh.setCurrentIndex(-1)
        form.addRow("Volume mesh", self.mesh)
        self.analysis_mode = QtWidgets.QComboBox()
        self.analysis_mode.addItems(solver.getEnumerationsOfProperty("AnalysisMode"))
        self.analysis_mode.setCurrentText(str(solver.AnalysisMode))
        form.addRow("Analysis mode", self.analysis_mode)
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
        self.nonlinear_controls = QtWidgets.QGroupBox("Nonlinear Tet10 increments")
        nonlinear_form = QtWidgets.QFormLayout(self.nonlinear_controls)
        self.adaptive_increments = QtWidgets.QCheckBox("Enable adaptive increments")
        self.adaptive_increments.setChecked(solver.AdaptiveIncrements)
        nonlinear_form.addRow(self.adaptive_increments)
        self.min_increment = QtWidgets.QLineEdit(str(solver.MinIncrement))
        self.max_increment = QtWidgets.QLineEdit(str(solver.MaxIncrement))
        self.increment_growth = QtWidgets.QLineEdit(str(solver.IncrementGrowth))
        self.max_cutbacks = QtWidgets.QLineEdit(str(solver.MaxCutbacks))
        locale = QtCore.QLocale.c()
        locale.setNumberOptions(QtCore.QLocale.RejectGroupSeparator)
        for label, field, lower, upper in (
            ("Minimum increment (step fraction)", self.min_increment, 0, 1),
            ("Maximum increment (step fraction)", self.max_increment, 0, 1),
            ("Increment growth factor", self.increment_growth, 1, float_info.max),
        ):
            validator = QtGui.QDoubleValidator(lower, upper, -1, field)
            validator.setLocale(locale)
            field.setValidator(validator)
            field.setEnabled(self.adaptive_increments.isChecked())
            self.adaptive_increments.toggled.connect(field.setEnabled)
            nonlinear_form.addRow(label, field)
        validator = QtGui.QIntValidator(0, 2**31 - 1, self.max_cutbacks)
        validator.setLocale(locale)
        self.max_cutbacks.setValidator(validator)
        nonlinear_form.addRow("Maximum cutbacks per increment", self.max_cutbacks)
        self.record_accepted_subincrements = QtWidgets.QCheckBox("Record accepted subincrements")
        self.record_accepted_subincrements.setChecked(solver.RecordAcceptedSubincrements)
        nonlinear_form.addRow(self.record_accepted_subincrements)
        form.addRow(self.nonlinear_controls)
        self.analysis_mode.currentTextChanged.connect(self.update_nonlinear_controls)
        self.normal = QtWidgets.QLineEdit(", ".join(str(x) for x in solver.PlaneNormal))
        form.addRow("Plane normal (x, y, z)", self.normal)
        self.offset = spin(solver.PlaneOffset.Value)
        form.addRow("Plane offset (mm)", self.offset)
        self.penalty = spin(solver.ContactPenalty, 0.000001)
        form.addRow("Contact penalty (N/mm³)", self.penalty)
        self.contacts = [o for o in (analysis.Group if analysis else ())
                         if getattr(o, "Kind", "") == "Contact"]
        paired = any(getattr(o, "MasterFace", None) for o in self.contacts)
        deformable = any(getattr(o, "ContactType", "") == "Deformable bodies (small sliding)" for o in self.contacts)
        if paired:
            from .contact import contact_plane
            pair = next(o for o in self.contacts if getattr(o, "MasterFace", None))
            try:
                normal, offset, _ = contact_plane(pair.References, pair.MasterFace)
                self.normal.setText(", ".join(f"{v:.8g}" for v in normal))
                self.offset.setValue(offset)
            except ValueError:
                pass  # The contact editor/exporter provides the corrective message.
            self.normal.setEnabled(False)
            self.offset.setEnabled(False)
            self.normal.setToolTip("Reference normal from the selected face. Deformable contact uses relative motion of both sides." if deformable else "Calculated from the rigid support face when the job is exported.")
        contact_button = QtWidgets.QPushButton("Set up / edit contact faces…")
        contact_button.clicked.connect(self.edit_contact)
        form.addRow(contact_button)
        self.exe = QtWidgets.QLineEdit(solver.Executable)
        if MANIFEST.is_file():
            self.exe.setPlaceholderText("Use installed solver for the selected device")
        form.addRow("Solver executable", self.exe)
        self.folder = QtWidgets.QLineEdit(solver.OutputDirectory)
        form.addRow("Run output folder", self.folder)
        row = QtWidgets.QHBoxLayout()
        layout.addLayout(row)
        self.check = QtWidgets.QPushButton("Check model")
        row.addWidget(self.check)
        self.run = QtWidgets.QPushButton("Solve")
        self.cancel = QtWidgets.QPushButton("Cancel solve")
        self.cancel.setEnabled(False)
        row.addWidget(self.run)
        row.addWidget(self.cancel)
        self.auto_results = QtWidgets.QCheckBox("Open results automatically after solving")
        self.auto_results.setChecked(True)
        layout.addWidget(self.auto_results)
        self.result_button = QtWidgets.QPushButton("View last accepted result")
        self.result_button.clicked.connect(self.open_results)
        layout.addWidget(self.result_button)
        self.data_button = QtWidgets.QPushButton("Probe and export result data")
        self.data_button.clicked.connect(self.open_result_data)
        layout.addWidget(self.data_button)
        self.contact_button = contact_button
        self.progress = QtWidgets.QProgressBar()
        layout.addWidget(self.progress)
        self.accepted_load_label = QtWidgets.QLabel("Accepted load factor 0")
        self.accepted_load_label.hide()
        layout.addWidget(self.accepted_load_label)
        self.increment_progress = False
        self.log = QtWidgets.QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(5000)
        layout.addWidget(self.log)
        self.check.clicked.connect(self.check_model)
        self.run.clicked.connect(self.start)
        self.cancel.clicked.connect(self.stop)
        self.set_running(False)

    def edit_contact(self):
        try:
            self.save()
            Gui.Control.closeDialog()
            Gui.Control.showDialog(ContactPanel(self.solver, self.contacts[0] if self.contacts else None))
        except Exception as e:
            self.log.appendPlainText(str(e))

    def open_results(self):
        try:
            if not self.form_alive or not self.document_is_current():
                return
            res = latest_result(self.solver)
            if res is None:
                self.result_button.setEnabled(False)
                return
            import FemGui
            App.setActiveDocument(res.Document.Name)
            guidoc = Gui.getDocument(res.Document.Name)
            if guidoc.getInEdit():
                guidoc.resetEdit()
            else:
                Gui.Control.closeDialog()
            FemGui.setActiveAnalysis(analysis_for(self.solver))
            Gui.Selection.clearSelection()
            Gui.Selection.addSelection(res)
            guidoc.setEdit(res.Name)
            button = Gui.getMainWindow().findChild(QtWidgets.QRadioButton, "rb_abs_displacement")
            if button:
                button.setChecked(True)
            factor = Gui.getMainWindow().findChild(QtWidgets.QDoubleSpinBox, "sb_displacement_factor")
            if factor:
                factor.setValue(1.0)
            deformed = Gui.getMainWindow().findChild(QtWidgets.QCheckBox, "cb_show_displacement")
            if deformed and not deformed.isChecked():
                deformed.click()
            guidoc.activeView().fitAll()
        except Exception as e:
            App.Console.PrintWarning("MFEM results were imported; double-click the result to inspect it: " + str(e) + "\n")

    def open_result_data(self):
        try:
            panel = ResultDataPanel(self.solver)
        except (ValueError, RuntimeError) as error:
            self.log.appendPlainText(str(error))
            return
        Gui.Control.closeDialog()
        Gui.Control.showDialog(panel)

    def save(self):
        s = self.solver
        if self.mesh.currentIndex() < 0:
            analysis = analysis_for(s)
            owner = object_name(analysis) if analysis else object_name(s)
            correction = ("Choose a volume mesh in the solver panel." if self.meshes
                          else "Add the solver and a volume mesh to the same FEM analysis.")
            raise ValueError(f"{owner}: {correction}")
        s.Mesh = self.meshes[self.mesh.currentIndex()]
        s.AnalysisMode = self.analysis_mode.currentText()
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
        if s.AnalysisMode == "Nonlinear Tet10":
            self.save_nonlinear_controls()

    def save_nonlinear_controls(self):
        if not self.max_cutbacks.hasAcceptableInput():
            raise ValueError("Maximum cutbacks must be a whole number from 0 to 2147483647.")
        s = self.solver
        adaptive = self.adaptive_increments.isChecked()
        if adaptive:
            bounds_error = "Set increment bounds so that 0 < minimum increment ≤ maximum increment ≤ 1."
            if not (self.min_increment.hasAcceptableInput() and self.max_increment.hasAcceptableInput()):
                raise ValueError(bounds_error)
            minimum, maximum = float(self.min_increment.text()), float(self.max_increment.text())
            if not 0 < minimum <= maximum <= 1:
                raise ValueError(bounds_error)
            if not self.increment_growth.hasAcceptableInput():
                raise ValueError("Increment growth factor must be a finite number of at least 1.")
            s.MinIncrement = minimum
            s.MaxIncrement = maximum
            s.IncrementGrowth = float(self.increment_growth.text())
        s.AdaptiveIncrements = adaptive
        s.MaxCutbacks = int(self.max_cutbacks.text())
        s.RecordAcceptedSubincrements = self.record_accepted_subincrements.isChecked()

    def checked_job(self):
        self.save()
        self.document.recompute()
        return export_job(self.solver)

    def check_model(self):
        try:
            job, _ = self.checked_job()
        except ValueError as error:
            self.log.appendPlainText(f"Model check failed. {error}")
            return
        s = self.solver
        self.log.appendPlainText(
            f"Model check passed. {object_name(analysis_for(s))} / {object_name(s.Mesh)}. "
            f"{len(job['nodes'])} nodes, {len(job['elements'])} volume elements, {job['device'].upper()}."
        )
        surfaces = job.get("contact", {}).get("surfaces", [])
        if surfaces:
            names = ", ".join(object_name(s.Document.getObject(row["id"])) for row in surfaces)
            self.log.appendPlainText(f"Named contact sets: {names}.")

    def start(self):
        if self.running or not self.document_is_current():
            return
        try:
            job, self.ids = self.checked_job()
            exe = solid_executable(self.device.currentText(), self.solver.Executable)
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
            self.run_mesh = self.solver.Mesh
            self.run_analysis = analysis_for(self.solver)
            self.log.clear()
            self.log.appendPlainText("Run files: " + str(self.directory))
            self.progress.setValue(0)
            self.accepted_load_label.setText("Accepted load factor 0")
            self.accepted_load_label.hide()
            self.increment_progress = False
            if self.process is not None:
                self.process.deleteLater()
            self.process = QtCore.QProcess(QtCore.QCoreApplication.instance())
            self.process.setProcessChannelMode(QtCore.QProcess.MergedChannels)
            self.process.readyReadStandardOutput.connect(self.read)
            self.process.finished.connect(self.finished)
            self.process.errorOccurred.connect(self.error)
            self.set_running(True)
            self.process.start(
                str(exe), [str(self.directory / "job.json"), str(self.output)]
            )
        except Exception as e:
            self.set_running(False)
            self.log.appendPlainText(str(e))

    def read(self):
        text = bytes(self.process.readAllStandardOutput()).decode("utf8", "replace")
        with (self.directory / "solver.log").open("a") as f:
            f.write(text)
        if not self.form_alive:
            return
        self.partial += text
        while "\n" in self.partial:
            line, self.partial = self.partial.split("\n", 1)
            self.log.appendPlainText(line)
            try:
                self.progress_event(json.loads(line))
            except (ValueError, KeyError, TypeError):
                pass

    def progress_event(self, event):
        if not isinstance(event, dict):
            return
        name = event.get("event")
        if name == "increment_accepted":
            accepted, total = event["accepted_increments"], event["steps"]
            if not 0 < accepted <= total:
                return
            label = f'Accepted load factor {event["accepted_load_factor"]:.6g}'
            self.increment_progress = True
            self.progress.setValue(int(100 * accepted / total))
            self.accepted_load_label.setText(label)
            self.accepted_load_label.show()
        elif name == "increment_rejected":
            self.increment_progress = True
            self.accepted_load_label.show()
            self.log.appendPlainText(
                f'Increment {event["step"]} rejected at load factor {event["trial_load_factor"]:.6g}. '
                f'Accepted load factor {event["accepted_load_factor"]:.6g}. {event["message"]}'
            )
        elif not self.increment_progress and "iteration" in event and event.get("steps", 0) > 0:
            # Compatibility with solver binaries that stream iteration records only.
            self.progress.setValue(int(100 * (event["step"] - 1) / event["steps"]))

    def document_is_current(self):
        return (App.listDocuments().get(self.document_name) is self.document
                and self.document.getObject(self.solver_name) is self.solver)

    def update_nonlinear_controls(self):
        nonlinear = self.analysis_mode.currentText() == "Nonlinear Tet10"
        self.nonlinear_controls.setVisible(nonlinear)
        self.nonlinear_controls.setEnabled(nonlinear and not self.running)

    def set_running(self, running):
        self.running = running
        if self.form_alive:
            self.analysis_mode.setEnabled(not running)
            self.update_nonlinear_controls()
            self.run.setEnabled(not running)
            self.check.setEnabled(not running)
            self.contact_button.setEnabled(not running)
            self.cancel.setEnabled(running)
            available = not running and self.document_is_current() and latest_result(self.solver) is not None
            self.result_button.setEnabled(available)
            self.data_button.setEnabled(available)

    def form_destroyed(self, *_):
        self.form_alive = False
        if self.running:
            self.stop()
        elif self.process is not None:
            self.process.deleteLater()

    def error(self, error):
        if self.form_alive:
            self.log.appendPlainText("Process error: " + self.process.errorString())
        if error == QtCore.QProcess.FailedToStart:
            # FailedToStart has no finished signal. Crashes are handled there.
            self.set_running(False)
            if not self.form_alive:
                self.process.deleteLater()

    def finished(self, code, *args):
        imported = False
        try:
            self.read()
            if not self.form_alive:
                return
            if self.cancelled:
                self.log.appendPlainText("Cancelled. No result imported.")
                return
            if not self.document_is_current():
                raise ValueError("The document was closed or its solver removed.")
            if not self.output.exists():
                raise ValueError(
                    f"Solver exited {code}. Inspect solver.log for compiler/runtime/device errors."
                )
            result = json.loads(self.output.read_text())
            if not isinstance(result, dict):
                raise ValueError("Expected a JSON result object.")
            if code != 0:
                raise ValueError(result.get("error", f"Solver exited {code}"))
            if args and args[0] != QtCore.QProcess.NormalExit:
                raise ValueError("Solver exited abnormally. Inspect solver.log.")
            if (result.get("schema_version") != self.job["schema_version"]
                    or result.get("device") != self.job["device"]
                    or result.get("nodes") != len(self.job["nodes"])
                    or result.get("elements") != len(self.job["elements"])):
                raise ValueError("Solver output does not match the requested schema, backend or mesh size.")
            self.document.recompute()
            current, ids = export_job(self.solver)
            if (self.solver.Mesh is not self.run_mesh
                    or analysis_for(self.solver) is not self.run_analysis
                    or ids != self.ids or current != self.job):
                raise ValueError("The model or solver settings changed during the solve. Run again.")
            self.document.openTransaction("Import MFEM result")
            try:
                accepted = import_result(self.solver, result, self.ids)
                if "LastResultObject" not in self.solver.PropertiesList:
                    prop(self.solver, "Link", "LastResultObject", None, "Results")
                self.solver.LastResultObject = accepted
                self.solver.LastResult = str(self.output)
            except Exception:
                self.document.abortTransaction()
                raise
            self.document.commitTransaction()
            self.result_object = accepted
            imported = True
            self.progress.setValue(100)
            fields = ("Displacement and averaged Cauchy stress"
                      if result.get("nodal_cauchy_stress_MPa") else "Displacement")
            self.log.appendPlainText(f"Converged. {fields} imported.")
        except Exception as e:
            if self.form_alive:
                self.log.appendPlainText("Result not imported: " + str(e))
        finally:
            self.set_running(False)
            if not self.form_alive:
                self.process.deleteLater()
        if imported and self.form_alive and self.auto_results.isChecked():
            QtCore.QTimer.singleShot(0, self.open_results)

    def stop(self):
        self.cancelled = True
        if self.process and self.process.state() != QtCore.QProcess.NotRunning:
            self.process.terminate()
            process = self.process
            QtCore.QTimer.singleShot(3000, lambda: self.kill_if_running(process))

    def kill_if_running(self, process):
        if process is self.process and self.running and self.cancelled:
            process.kill()

    def accept(self):
        if self.running:
            return False
        try:
            self.save()
        except Exception as e:
            self.log.appendPlainText(str(e))
            return False
        Gui.Control.closeDialog()
        return True

    def reject(self):
        if self.running:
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
            if self.kind == "Material":
                selected = Gui.Selection.getSelection()
                if (len(selected) != 1 or not hasattr(selected[0], "Material")
                        or getattr(selected[0], "Category", "Solid") != "Solid"):
                    raise ValueError("Select one solid FEM material in the model tree.")
                Gui.Control.showDialog(MaterialCalibrationPanel(selected[0]))
                return
            solver = active_solver()
            if self.kind == "Run":
                Gui.Control.showDialog(SolverPanel(solver))
                return
            if self.kind in ("ContactSet", "ContactPair", "SuggestPairs"):
                create_general_contact(solver, self.kind)
                return
            if self.kind == "ContactResults":
                from .contact_results import ContactResultsPanel

                Gui.Control.showDialog(ContactResultsPanel.from_solver(solver))
                return
            if self.kind == "Contact":
                selected = [o for o in Gui.Selection.getSelection() if getattr(o, "Kind", "") == "Contact"]
                obj = selected[0] if len(selected) == 1 and selected[0] in analysis_for(solver).Group else None
                panel = ContactPanel(solver, obj)
                if not obj:
                    try:
                        panel.refs = panel.selected()
                        panel.update_preview()
                    except ValueError:
                        pass
                Gui.Control.showDialog(panel)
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
        ("Material", "Calibrated material…", "Edit or import fitted properties for a selected solid FEM material"),
        (
            "Displacement",
            "Prescribed displacement",
            "Select faces; prescribe components or fix them to zero",
        ),
        ("Load", "Surface force", "Select faces; apply a total force in N"),
        (
            "Contact",
            "Contact between faces",
            "Choose contact faces and rigid or deformable body B; set contact stiffness",
        ),
        ("ContactSet", "New contact set", "Name the selected CAD faces for general contact"),
        ("ContactPair", "Pair contact sets", "Create an interface from two selected contact sets"),
        ("SuggestPairs", "Suggest contact pairs", "Find nearby contact sets and choose a pair to add"),
        ("ContactResults", "Contact results", "Inspect accepted contact results by pair and increment"),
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
