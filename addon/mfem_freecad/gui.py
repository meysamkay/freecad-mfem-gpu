# SPDX-License-Identifier: MIT
import json
import math
from pathlib import Path
from sys import float_info
import FreeCAD as App
import FreeCADGui as Gui
from PySide import QtCore, QtGui

try:
    from PySide import QtWidgets
except ImportError:
    QtWidgets = QtGui
from .analysis_summary import boundary_info, material_info, mesh_info
from .model import make_solver, make_boundary
from .native_loads import check_restraints
from .runner import Run
from .bridge import analysis_for, export_job, input_meshes, solid_materials
from .contact import object_name
from .general_contact import native_contacts
from .material_calibration import calibration_text, normalized, set_calibration
from .result_data import ResultDataPanel, latest_result


class ViewProvider:
    def __init__(self, view):
        view.Proxy = self

    def attach(self, view):
        self.Object = view.Object

    def getIcon(self):
        from .integration import ICON

        return ICON

    def setEdit(self, view, mode=0):
        if mode != 0 or Gui.Control.activeDialog():
            return False
        import FemGui
        analysis = analysis_for(view.Object)
        if analysis is not None:
            FemGui.setActiveAnalysis(analysis)
        Gui.Control.showDialog(SolverPanel(view.Object))
        return True

    def unsetEdit(self, view, mode=0):
        Gui.Control.closeDialog()
        return True

    def doubleClicked(self, view):
        if not Gui.Control.activeDialog():
            Gui.getDocument(view.Object.Document.Name).setEdit(view.Object.Name)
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
        self.process = None
        self.running = False
        self.cancelled = False
        self.form_alive = True
        self.form = QtWidgets.QWidget()
        self.form.destroyed.connect(self.form_destroyed)
        from .integration import ICON
        self.form.setWindowIcon(QtGui.QIcon(ICON))
        self.form.setObjectName("MFEMSolverPanel")
        self.analysis = analysis_for(solver)
        self.form.setWindowTitle("Solver MFEM")
        layout = QtWidgets.QVBoxLayout(self.form)
        layout.setContentsMargins(2, 2, 2, 2)
        self.settings = QtWidgets.QWidget()
        layout.addWidget(self.settings)
        settings = QtWidgets.QVBoxLayout(self.settings)
        settings.setContentsMargins(0, 0, 0, 0)

        title = QtWidgets.QLabel(self.analysis.Label if self.analysis else "No FEM analysis")
        title.setTextFormat(QtCore.Qt.PlainText)
        title.setWordWrap(True)
        font = title.font()
        font.setBold(True)
        title.setFont(font)
        settings.addWidget(title)
        form = self.make_form(settings)
        self.meshes = input_meshes(self.analysis)
        self.mesh = QtWidgets.QComboBox()
        self.mesh.setObjectName("MFEMMesh")
        self.mesh.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.mesh.setMinimumContentsLength(9)
        self.mesh.setPlaceholderText("Select a mesh" if self.meshes else "No mesh")
        for obj in self.meshes:
            self.mesh.addItem(obj.Label)
        if solver.Mesh in self.meshes:
            self.mesh.setCurrentIndex(self.meshes.index(solver.Mesh))
        elif len(self.meshes) == 1:
            self.mesh.setCurrentIndex(0)
        else:
            self.mesh.setCurrentIndex(-1)
        self.mesh.setEnabled(bool(self.meshes))
        form.addRow("Mesh", self.mesh)
        self.mesh_info = self.detail()
        form.addRow("", self.mesh_info)
        self.material_info = self.detail()
        self.material_info.setObjectName("MFEMMaterial")
        form.addRow("Material", self.material_info)
        for label, entries, empty in boundary_info(self.analysis):
            if entries or empty:
                info = self.detail()
                text = ", ".join(entries[:3]) or empty
                if len(entries) > 3:
                    text += f" and {len(entries) - 3} more"
                info.setText(text)
                info.setToolTip("\n".join(entries))
                info.setObjectName("MFEM" + label)
                form.addRow(label, info)
        if App.GuiUp:
            settings.addWidget(self.native_menu())
        self.analysis_mode = QtWidgets.QComboBox()
        self.analysis_mode.addItems(solver.getEnumerationsOfProperty("AnalysisMode"))
        self.analysis_mode.setCurrentText(str(solver.AnalysisMode))
        self.analysis_mode.setToolTip("Default uses nonlinear elasticity for Tet4 and for Tet10 with "
                                      "FEM Contact. Other meshes use linear elasticity.")
        self.device = QtWidgets.QComboBox()
        self.device.addItems(["cpu", "cuda"])
        font = self.device.font()
        font.setCapitalization(QtGui.QFont.AllUppercase)
        self.device.setFont(font)
        self.device.setToolTip("CPU is available on all installations. CUDA requires a compatible NVIDIA GPU and solver.")
        self.device.setCurrentText(str(solver.Device))
        form = self.make_form(settings)
        form.addRow("Analysis", self.analysis_mode)
        form.addRow("Device", self.device)
        self.mode_info = self.detail()
        self.mode_info.setObjectName("MFEMAnalysisInfo")
        settings.addWidget(self.mode_info)

        self.advanced_toggle = QtWidgets.QToolButton()
        self.advanced_toggle.setObjectName("MFEMAdvanced")
        self.advanced_toggle.setText("Advanced settings")
        self.advanced_toggle.setToolButtonStyle(QtCore.Qt.ToolButtonTextBesideIcon)
        self.advanced_toggle.setAutoRaise(True)
        self.advanced_toggle.setCheckable(True)
        self.advanced_toggle.setArrowType(QtCore.Qt.RightArrow)
        settings.addWidget(self.advanced_toggle)
        self.advanced = QtWidgets.QWidget()
        self.advanced.hide()
        settings.addWidget(self.advanced)
        self.advanced_toggle.toggled.connect(self.advanced.setVisible)
        self.advanced_toggle.toggled.connect(lambda on: self.advanced_toggle.setArrowType(
            QtCore.Qt.DownArrow if on else QtCore.Qt.RightArrow))
        advanced = QtWidgets.QVBoxLayout(self.advanced)
        advanced.setContentsMargins(0, 0, 0, 0)
        self.fallback = solver.UseFallbackMaterial and not solid_materials(self.analysis)
        if self.fallback:
            legacy = self.make_form(advanced)
            self.young = spin(solver.YoungModulus.getValueAs("MPa").Value, 0.000001)
            legacy.addRow("Young's modulus (MPa)", self.young)
            self.nu = spin(solver.PoissonRatio, -0.999999, 0.499999, 6)
            legacy.addRow("Poisson ratio", self.nu)
            self.original_young, self.original_nu = self.young.value(), self.nu.value()
        self.newton = QtWidgets.QWidget()
        advanced.addWidget(self.newton)
        form = self.make_form(self.newton, widget=True)
        self.steps = QtWidgets.QSpinBox()
        self.steps.setRange(1, 2147483647)
        self.steps.setValue(solver.LoadSteps)
        form.addRow("Load increments", self.steps)
        self.iters = QtWidgets.QSpinBox()
        self.iters.setRange(1, 2147483647)
        self.iters.setValue(solver.MaxNewtonIterations)
        form.addRow("Newton limit", self.iters)
        form = self.make_form(advanced)
        self.tolerance = QtWidgets.QLineEdit(str(solver.RelativeTolerance))
        form.addRow("Relative tolerance", self.tolerance)
        self.absolute = QtWidgets.QLineEdit(str(solver.AbsoluteTolerance))
        form.addRow("Absolute (N)", self.absolute)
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
            ("Minimum step fraction", self.min_increment, 0, 1),
            ("Maximum step fraction", self.max_increment, 0, 1),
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
        nonlinear_form.addRow("Cutbacks per increment", self.max_cutbacks)
        self.record_accepted_subincrements = QtWidgets.QCheckBox("Record accepted subincrements")
        self.record_accepted_subincrements.setChecked(solver.RecordAcceptedSubincrements)
        nonlinear_form.addRow(self.record_accepted_subincrements)
        advanced.addWidget(self.nonlinear_controls)
        self.contacts = [o for o in (self.analysis.Group if self.analysis else ())
                         if getattr(o, "Kind", "") == "Contact"]
        self.manual_plane = any(not getattr(o, "MasterFace", None) for o in self.contacts)
        if self.contacts:
            contact_form = self.make_form(advanced)
            if self.manual_plane:
                self.normal = QtWidgets.QLineEdit(", ".join(str(x) for x in solver.PlaneNormal))
                contact_form.addRow("Plane normal", self.normal)
                self.offset = spin(solver.PlaneOffset.Value)
                contact_form.addRow("Offset (mm)", self.offset)
            self.penalty = spin(solver.ContactPenalty, 0.000001)
            contact_form.addRow("Penalty (N/mm³)", self.penalty)
        self.contact_button = QtWidgets.QPushButton("Edit MFEM contact…" if self.contacts else "Add MFEM contact…")
        self.contact_button.clicked.connect(self.edit_contact)
        advanced.addWidget(self.contact_button)
        self.exe = self.path_field(advanced, "Solver executable", solver.Executable,
                                   "Automatic for this device", False)
        self.folder = self.path_field(advanced, "Working directory", solver.WorkingDirectory or solver.OutputDirectory,
                                      "Use FEM preferences", True)
        self.auto_results = QtWidgets.QCheckBox("Open results after solving")
        self.auto_results.setChecked(solver.OpenResults)
        settings.addWidget(self.auto_results)

        row = QtWidgets.QHBoxLayout()
        layout.addLayout(row)
        self.check = QtWidgets.QPushButton("Check model")
        self.check.setObjectName("MFEMCheck")
        row.addWidget(self.check)
        self.run = QtWidgets.QPushButton("Solve")
        self.run.setObjectName("MFEMSolve")
        self.run.setIcon(self.form.style().standardIcon(QtWidgets.QStyle.SP_MediaPlay))
        self.cancel = QtWidgets.QPushButton("Cancel solve")
        self.cancel.setObjectName("MFEMCancel")
        row.addWidget(self.run)
        row.addWidget(self.cancel)
        self.progress = QtWidgets.QProgressBar()
        self.progress.hide()
        layout.addWidget(self.progress)
        self.accepted_load_label = QtWidgets.QLabel("Accepted load factor 0")
        self.accepted_load_label.hide()
        layout.addWidget(self.accepted_load_label)
        self.increment_progress = False
        self.log = QtWidgets.QPlainTextEdit()
        self.log.setObjectName("MFEMMessages")
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(200)
        self.log.setPlaceholderText("Check the model before solving.")
        self.log.setMaximumHeight(self.log.fontMetrics().lineSpacing() * 7 + 12)
        self.log.setMinimumHeight(self.log.fontMetrics().lineSpacing() * 4 + 12)
        layout.addWidget(self.log)
        self.result_button = QtWidgets.QPushButton("View result")
        self.result_button.setObjectName("MFEMViewResult")
        self.result_button.clicked.connect(self.open_results)
        self.data_button = QtWidgets.QPushButton("Inspect data…")
        self.data_button.setToolTip("Probe nodes and export results or load history to CSV")
        self.data_button.clicked.connect(self.open_result_data)
        self.contact_results = QtWidgets.QPushButton("Contact results…")
        self.contact_results.setObjectName("MFEMContactResults")
        self.contact_results.clicked.connect(self.open_contact_results)
        self.files_button = QtWidgets.QToolButton()
        self.files_button.setIcon(self.form.style().standardIcon(QtWidgets.QStyle.SP_DirOpenIcon))
        self.files_button.clicked.connect(self.open_files)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.result_button)
        row.addWidget(self.data_button)
        row.addWidget(self.files_button)
        layout.addLayout(row)
        layout.addWidget(self.contact_results)
        self.check.clicked.connect(self.check_model)
        self.run.clicked.connect(self.start)
        self.cancel.clicked.connect(self.stop)
        self.mesh.currentIndexChanged.connect(self.update_mesh)
        self.analysis_mode.currentTextChanged.connect(self.update_nonlinear_controls)
        self.device.currentTextChanged.connect(self.update_nonlinear_controls)
        self.update_mesh()
        self.set_running(False)

    @staticmethod
    def make_form(parent, widget=False):
        form = QtWidgets.QFormLayout(parent if widget else None)
        if not widget:
            parent.addLayout(form)
        form.setContentsMargins(0, 0, 0, 0)
        form.setFieldGrowthPolicy(QtWidgets.QFormLayout.AllNonFixedFieldsGrow)
        form.setRowWrapPolicy(QtWidgets.QFormLayout.WrapLongRows)
        form.setLabelAlignment(QtCore.Qt.AlignLeft)
        return form

    @staticmethod
    def detail():
        label = QtWidgets.QLabel()
        label.setWordWrap(True)
        label.setTextFormat(QtCore.Qt.PlainText)
        label.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        return label

    def native_menu(self):
        button = QtWidgets.QPushButton("Add FEM object…")
        button.setObjectName("MFEMAddObject")
        menu = QtWidgets.QMenu(button)
        for name, title in (
            ("MeshGmshFromShape", "Mesh with Gmsh"),
            ("MeshNetgenFromShape", "Mesh with Netgen"),
            ("MaterialSolid", "Solid material"),
            ("ConstraintFixed", "Fixed support"),
            ("ConstraintDisplacement", "Displacement"),
            ("ConstraintForce", "Force"),
            ("ConstraintPressure", "Pressure"),
            ("ConstraintSelfWeight", "Self-weight"),
            ("ConstraintContact", "Contact"),
        ):
            command = "FEM_" + name
            if Gui.Command.get(command):
                action = menu.addAction(title + "…")
                action.setObjectName(command)
                if name == "ConstraintContact":
                    action.setToolTip("Select the slave face(s) first and the master face last. "
                                      "Choose Linear with a positive slope in MPa/mm.")
                action.triggered.connect(lambda checked=False, key=command: self.add_native(key))
        button.setMenu(menu)
        return button

    def isAllowedAlterSelection(self):
        return True

    def add_native(self, command):
        """Let FreeCAD create and edit the real FEM object, including its undo transaction."""
        if self.running or not self.analysis or not self.document_is_current():
            return
        selection = Gui.Selection.getSelection()
        shape = None
        if command.startswith("FEM_Mesh"):
            choices = [obj for obj in selection if getattr(getattr(obj, "Shape", None), "Solids", None)]
            if not choices:
                choices = [obj for obj in self.document.Objects
                           if hasattr(obj, "Shape") and hasattr(obj.Shape, "Solids")
                           and obj.Shape.Solids and obj.ViewObject.Visibility]
            if len(choices) != 1:
                self.log.setPlainText("Select one solid or compound in the tree, then choose the mesh command again.")
                return
            shape = choices[0]
        try:
            self.save(require_mesh=False)
        except ValueError as error:
            self.log.setPlainText(str(error))
            return
        import FemGui
        self.close_panel()
        FemGui.setActiveAnalysis(self.analysis)
        if shape or self.solver in selection or not command.startswith("FEM_Constraint"):
            Gui.Selection.clearSelection()
        if shape:
            Gui.Selection.addSelection(shape)
        Gui.updateGui()
        Gui.runCommand(command)

    def path_field(self, layout, title, value, hint, directory):
        layout.addWidget(QtWidgets.QLabel(title))
        row = QtWidgets.QHBoxLayout()
        field = QtWidgets.QLineEdit(value)
        field.setPlaceholderText(hint)
        field.setClearButtonEnabled(True)
        row.addWidget(field)
        browse = QtWidgets.QToolButton()
        browse.setText("…")
        browse.setToolTip("Choose " + title.lower())

        def choose():
            dialog = QtWidgets.QFileDialog
            if directory:
                selected = dialog.getExistingDirectory(self.form, title, field.text())
            else:
                selected, _ = dialog.getOpenFileName(self.form, title, field.text())
            if selected:
                field.setText(selected)

        browse.clicked.connect(choose)
        row.addWidget(browse)
        layout.addLayout(row)
        return field

    def open_files(self):
        path = self.run_folder()
        if path and path.is_dir():
            QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(path)))

    def run_folder(self):
        if hasattr(self, "directory"):
            return self.directory
        if self.document_is_current() and self.solver.LastResult:
            return Path(self.solver.LastResult).parent
        return None

    def close_panel(self):
        guidoc = Gui.getDocument(self.document_name)
        if guidoc.getInEdit():
            guidoc.resetEdit()
        else:
            Gui.Control.closeDialog()

    def edit_contact(self):
        try:
            self.save()
            self.close_panel()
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
        self.close_panel()
        Gui.Control.showDialog(panel)

    def open_contact_results(self):
        from .contact_results import ContactResultsPanel
        try:
            panel = ContactResultsPanel.from_solver(self.solver)
        except (ValueError, RuntimeError) as error:
            self.log.appendPlainText(str(error))
            return
        self.close_panel()
        Gui.Control.showDialog(panel)

    def save(self, *, require_mesh=True):
        s = self.solver
        if self.mesh.currentIndex() < 0 and require_mesh:
            owner = object_name(self.analysis) if self.analysis else object_name(s)
            correction = ("Choose a volume mesh in the solver panel." if self.meshes
                          else "Select a solid and add a Gmsh or Netgen volume mesh to this FEM analysis.")
            raise ValueError(f"{owner}: {correction}")
        mode = self.analysis_mode.currentText()
        try:
            rtol = float(self.tolerance.text())
            atol = float(self.absolute.text())
            if not (0 < rtol < 1 and 0 < atol < math.inf):
                raise ValueError
        except ValueError as error:
            raise ValueError("Set relative tolerance between 0 and 1 and a positive absolute tolerance.") from error
        if self.manual_plane:
            try:
                normal = [float(x.strip()) for x in self.normal.text().split(",")]
                if len(normal) != 3 or not 0 < math.hypot(*normal) < math.inf:
                    raise ValueError
            except ValueError as error:
                raise ValueError("Plane normal requires three numbers and must be nonzero.") from error
        if mode == "Nonlinear Tet10" or (self.family == "Tet10" and native_contacts(self.analysis)):
            self.save_nonlinear_controls()
        if self.mesh.currentIndex() >= 0:
            s.Mesh = self.meshes[self.mesh.currentIndex()]
        s.AnalysisMode = mode
        s.Device = self.device.currentText()
        if self.fallback:
            if self.young.value() != self.original_young:
                s.YoungModulus = f"{self.young.value()} MPa"
                self.original_young = self.young.value()
            if self.nu.value() != self.original_nu:
                s.PoissonRatio = self.nu.value()
                self.original_nu = self.nu.value()
        s.LoadSteps = self.steps.value()
        s.MaxNewtonIterations = self.iters.value()
        s.RelativeTolerance, s.AbsoluteTolerance = rtol, atol
        if self.manual_plane:
            s.PlaneNormal = App.Vector(*normal)
            s.PlaneOffset = self.offset.value()
        if self.contacts:
            s.ContactPenalty = self.penalty.value()
        s.Executable = self.exe.text().strip()
        if s.WorkingDirectory or not s.OutputDirectory:
            s.WorkingDirectory = self.folder.text().strip()
        else:
            s.OutputDirectory = self.folder.text().strip()
        s.OpenResults = self.auto_results.isChecked()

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
        job, ids = export_job(self.solver)
        check_restraints(job, ids)
        return job, ids

    def check_model(self):
        self.log.clear()
        try:
            job, _ = self.checked_job()
        except Exception as error:
            self.log.appendPlainText(f"Model check failed. {error}")
            return
        s = self.solver
        self.log.appendPlainText(
            f"Model check passed. {object_name(analysis_for(s))} / {object_name(s.Mesh)}. "
            f"{len(job['nodes'])} nodes, {len(job['elements'])} volume elements, {job['device'].upper()}."
        )
        if (not job["loads"] and not job.get("surface_loads") and not job.get("body_acceleration_mm_per_s2")
                and not job.get("contact") and not any(dof["value"] for dof in job["dirichlet"])):
            self.log.appendPlainText("No load or prescribed motion. Expect zero displacement.")
        surfaces = [row for row in job.get("contact", {}).get("surfaces", []) if "." not in row["id"]]
        if surfaces:
            names = ", ".join(object_name(s.Document.getObject(row["id"])) for row in surfaces)
            self.log.appendPlainText(f"Named contact sets: {names}.")
        counts = {row["id"]: len(row["faces"]) for row in job.get("contact", {}).get("surfaces", [])}
        for pair in job.get("contact", {}).get("pairs", []):
            if "slave" in pair and pair["slave"] in counts:
                label = s.Document.getObject(pair["id"]).Label
                kind = "Tri6" if self.family == "Tet10" else "Tri3"
                self.log.appendPlainText(f"{label} uses {counts[pair['slave']]} slave and "
                                         f"{counts[pair['master']]} master {kind} facets.")
        if counts and job["loads"] and not any(dof["value"] for dof in job["dirichlet"]):
            self.log.appendPlainText(
                "For compression, point the force toward the opposing face. "
                "Use displacement guides to prevent unwanted sliding and rotation."
            )

    def start(self):
        if self.running or not self.document_is_current():
            return
        try:
            job, self.ids = self.checked_job()
            self.files = Run(self.solver, job, self.ids)
            self.files.prepare()
            self.directory, self.output = self.files.directory, self.files.output
            self.cancelled = False
            self.partial = ""
            self.job = job
            self.log.clear()
            self.log.appendPlainText(f"Solving on {job['device'].upper()} with {len(self.ids):,} nodes…")
            self.progress.setRange(0, 100 if "steps" in job["solver"] else 0)
            self.progress.setValue(0)
            self.progress.show()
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
                str(self.files.executable), [str(self.files.input), str(self.output)]
            )
        except Exception as e:
            self.set_running(False)
            self.log.appendPlainText(str(e))

    def read(self):
        text = bytes(self.process.readAllStandardOutput()).decode("utf8", "replace")
        if text:
            try:
                with self.files.log.open("a", encoding="utf-8") as f:
                    f.write(text)
            except OSError as error:
                if self.form_alive:
                    self.log.appendPlainText(f"Cannot write the run log. {error}")
        if not self.form_alive:
            return
        self.partial += text
        while "\n" in self.partial:
            line, self.partial = self.partial.split("\n", 1)
            if line.startswith("{"):
                try:
                    self.progress_event(json.loads(line))
                except (ValueError, KeyError, TypeError):
                    pass  # Raw output is retained in solver.log.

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

    def update_mesh(self):
        index = self.mesh.currentIndex()
        mesh = self.meshes[index] if index >= 0 else None
        self.family, description = mesh_info(mesh)
        self.mesh_info.setText(description or ("Choose one mesh." if self.meshes else "Add a Gmsh or Netgen volume mesh."))
        self.mesh.setToolTip(object_name(mesh) if mesh else self.mesh_info.text())
        self.update_nonlinear_controls()

    def update_nonlinear_controls(self):
        contact = bool(native_contacts(self.analysis))
        automatic = self.family == "Tet10" and contact and self.analysis_mode.currentText() == "Default"
        nonlinear = automatic or self.analysis_mode.currentText() == "Nonlinear Tet10"
        finite_strain = nonlinear or self.family == "Tet4"
        self.newton.setVisible(finite_strain)
        self.contact_button.setVisible(bool(self.contacts) or self.family == "Tet4")
        self.nonlinear_controls.setVisible(nonlinear)
        self.nonlinear_controls.setEnabled(nonlinear and not self.running)
        if contact and self.family in ("Tet4", "Tet10") and (self.family == "Tet10" or not nonlinear):
            text = f"{self.family} · Nonlinear contact" + (" (automatic)" if automatic else "")
        elif contact and self.family and self.family not in ("Tet4", "Tet10"):
            text = "FEM Contact needs first- or second-order tetrahedra."
        elif nonlinear and (self.family != "Tet10" or self.device.currentText() != "cpu"):
            text = "Choose CPU and second-order tetrahedra for nonlinear Tet10."
        elif self.family:
            model = "Nonlinear elasticity" if finite_strain else "Linear elasticity"
            text = f"{self.family} · {model}"
        else:
            text = ""
        self.mode_info.setText(text)
        self.mode_info.setVisible(bool(text))
        self.material_info.setText(material_info(self.analysis, self.fallback, finite_strain))

    def set_running(self, running):
        self.running = running
        if self.form_alive:
            self.settings.setEnabled(not running)
            if not running and self.progress.maximum() == 0:
                self.progress.hide()
            self.run.setEnabled(not running)
            self.run.setVisible(not running)
            self.check.setEnabled(not running)
            self.cancel.setEnabled(running)
            self.cancel.setVisible(running)
            result = latest_result(self.solver) if self.document_is_current() else None
            available = result is not None
            self.contact_results.setVisible(available and '"contact_interfaces"' in getattr(result, "SolverDiagnostics", ""))
            self.contact_results.setEnabled(not running)
            for button in (self.result_button, self.data_button):
                button.setEnabled(available and not running)
                button.setVisible(available)
            folder = self.run_folder()
            self.files_button.setVisible(bool(folder and folder.is_dir()))
            self.files_button.setToolTip(f"Open run directory\n{folder}" if folder else "")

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
            if args and args[0] != QtCore.QProcess.NormalExit:
                raise ValueError(f"Solver exited abnormally. Check {self.files.log}.")
            result = self.files.read_result(code)
            self.result_object = self.files.accept(result, export_job)
            imported = True
            self.progress.setRange(0, 100)
            self.progress.setValue(100)
            fields = ("Displacement and averaged Cauchy stress"
                      if result.get("nodal_cauchy_stress_MPa") else "Displacement")
            peak = max(self.result_object.DisplacementLengths, default=0)
            for row in result.get("history", []):
                for seed in row.get("contact_predictor", []):
                    self.log.appendPlainText(
                        f"{seed['id']} used a force-based starting estimate. "
                        f"Initial gap {seed['gap_mm']:.5g} mm. Travel includes this gap."
                    )
                    if seed["free_in_plane"]:
                        self.log.appendPlainText(
                            "Sliding and rotation about the contact normal are unrestrained. "
                            "The solver limited these motions during Newton corrections. "
                            "Add guides if their values matter."
                        )
            self.log.appendPlainText(f"Converged. {fields} imported.\nMaximum displacement {peak:.5g} mm.")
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
            self.save(require_mesh=False)
        except Exception as e:
            self.log.appendPlainText(str(e))
            return False
        self.close_panel()
        return True

    def reject(self):
        if self.running:
            self.stop()
            return False
        self.close_panel()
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
