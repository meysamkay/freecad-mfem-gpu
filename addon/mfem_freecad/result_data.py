# SPDX-License-Identifier: MIT
"""Inspect and export the accepted native FEM data and saved run history."""

import csv
import json
import math
from pathlib import Path

import FreeCAD as App
from PySide import QtCore, QtWidgets

from .bridge import analysis_for


HISTORIES = {"history": "Solver history", "accepted_subincrements": "Accepted subincrements"}
NODE_FIELDS = ("node_id", "ux_mm", "uy_mm", "uz_mm", "displacement_mm", "von_mises_MPa")
SUMMARY_FIELDS = {
    "device": "Backend",
    "wall_seconds": "Runtime (s)",
    "applied_force_N": "Applied force (N)",
    "support_reaction_N": "Support reaction (N)",
    "contact_force_N": "Contact force (N)",
    "max_penetration_mm": "Maximum penetration (mm)",
}


def latest_result(solver):
    result = getattr(solver, "LastResultObject", None)
    if result is not None:
        return result
    if "LastResultObject" in solver.PropertiesList:
        # Deleted or purged. Another MFEM solver can share this analysis.
        return None
    # Older files only stored the JSON path. Identify an unambiguous native result.
    analysis = analysis_for(solver)
    if not analysis or not getattr(solver, "LastResult", ""):
        return None
    candidates = [obj for obj in analysis.Group if hasattr(obj, "SolverDiagnostics")]
    return candidates[0] if len(candidates) == 1 else None


def saved_history(solver, result):
    embedded = getattr(result, "SolverHistory", "")
    if embedded:
        return json.loads(embedded)
    path = getattr(solver, "LastResult", "")
    try:
        raw = json.loads(Path(path).expanduser().read_text()) if path else {}
    except (OSError, ValueError):
        raw = {}
    if not isinstance(raw, dict):
        raw = {}
    return {field: raw.get(field, []) for field in HISTORIES}


def write_csv(path, fields, rows):
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: json.dumps(value) if isinstance(value, (dict, list)) else value
                             for key, value in row.items()})


class ResultDataPanel:
    def __init__(self, solver):
        result = latest_result(solver)
        if result is None:
            raise ValueError("No unambiguous accepted MFEM result is available.")
        self.result, self.result_name = result, result.Name
        self.document, self.document_name = result.Document, result.Document.Name
        self.stress = result.vonMises
        self.ids = result.NodeNumbers
        self.rows = {node: index for index, node in enumerate(self.ids)}
        self.vectors = result.DisplacementVectors
        self.lengths = result.DisplacementLengths
        self.view = result.Mesh.ViewObject
        self.history = saved_history(solver, result)
        diagnostics = json.loads(result.SolverDiagnostics)
        self.form = QtWidgets.QWidget()
        self.form.setWindowTitle("MFEM accepted result data")
        layout = QtWidgets.QFormLayout(self.form)
        self.summary = QtWidgets.QLabel("\n".join(
            f"{label}: {diagnostics[key]}" for key, label in SUMMARY_FIELDS.items() if key in diagnostics
        ))
        layout.addRow("Run summary", self.summary)
        self.node = QtWidgets.QLineEdit(str(self.ids[0]))
        self.node_value = QtWidgets.QLabel()
        self.node.editingFinished.connect(self.show_probe)
        layout.addRow("Mesh node ID", self.node)
        layout.addRow("Probe", self.node_value)
        self.animate = QtWidgets.QPushButton("Animate final displacement")
        self.animate.clicked.connect(self.toggle_animation)
        layout.addRow(self.animate)
        self.timer = QtCore.QTimer(self.form)
        self.timer.setInterval(40)
        self.timer.timeout.connect(self.animation_frame)
        self.series = QtWidgets.QComboBox()
        for key, title in HISTORIES.items():
            if self.history.get(key):
                self.series.addItem(title, key)
        self.sample = QtWidgets.QSpinBox()
        self.sample_value = QtWidgets.QPlainTextEdit()
        self.sample_value.setReadOnly(True)
        layout.addRow("History", self.series)
        layout.addRow("History row", self.sample)
        layout.addRow(self.sample_value)
        self.series.currentIndexChanged.connect(self.select_series)
        self.sample.valueChanged.connect(self.show_sample)
        nodes_export = QtWidgets.QPushButton("Export nodal CSV")
        nodes_export.clicked.connect(lambda: self.choose_export(self.export_nodes, "nodes.csv"))
        history_export = QtWidgets.QPushButton("Export history CSV")
        history_export.clicked.connect(lambda: self.choose_export(self.export_history, "history.csv"))
        history_export.setEnabled(self.series.count() > 0)
        layout.addRow(nodes_export, history_export)
        self.show_probe()
        self.select_series()

    def probe(self, node):
        index = self.rows[node]
        ux, uy, uz = self.vectors[index]
        return dict(zip(NODE_FIELDS, (node, ux, uy, uz, self.lengths[index],
                                      self.stress[index] if self.stress else None)))

    def show_probe(self):
        try:
            values = self.probe(int(self.node.text()))
        except (ValueError, KeyError):
            self.node_value.setText("Enter a node ID from this result mesh.")
            return
        vector = tuple(values[key] for key in ("ux_mm", "uy_mm", "uz_mm"))
        lines = [f"Displacement (mm): {vector}", f"Magnitude (mm): {values['displacement_mm']}"]
        if values["von_mises_MPa"] is not None:
            lines.append(f"Von Mises (MPa): {values['von_mises_MPa']}")
        self.node_value.setText("\n".join(lines))

    def select_series(self, *_):
        self.sample.setRange(1, max(1, len(self.history.get(self.series.currentData(), []))))
        self.show_sample()

    def show_sample(self, *_):
        rows = self.history.get(self.series.currentData(), [])
        self.sample_value.setPlainText(json.dumps(rows[self.sample.value() - 1], indent=2)
                                      if rows else "No saved history is available.")

    def export_nodes(self, path):
        write_csv(path, NODE_FIELDS, (self.probe(node) for node in self.ids))

    def export_history(self, path):
        rows = self.history[self.series.currentData()]
        fields = sorted({key for row in rows for key in row})
        write_csv(path, fields, rows)

    def toggle_animation(self):
        if self.timer.isActive():
            self.stop_animation()
            return
        if not self.result_is_open():
            return
        self.view.setNodeDisplacementByVectors(self.ids, self.vectors)
        self.view.show()
        self.frame = 0
        self.animate.setText("Stop animation")
        self.timer.start()

    def animation_frame(self):
        if not self.result_is_open():
            self.stop_animation()
            return
        self.view.applyDisplacement(math.sin(math.tau * self.frame / 24))
        self.frame += 1
        if self.frame == 24:
            self.stop_animation()

    def stop_animation(self):
        if self.timer.isActive():
            self.timer.stop()
            if self.result_is_open():
                self.view.applyDisplacement(1.0)
            self.animate.setText("Animate final displacement")

    def result_is_open(self):
        return (App.listDocuments().get(self.document_name) is self.document
                and self.document.getObject(self.result_name) is self.result)

    def choose_export(self, export, filename):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self.form, "Export MFEM data", filename, "CSV (*.csv)")
        if path:
            try:
                export(path)
            except OSError as error:
                QtWidgets.QMessageBox.warning(self.form, "MFEM export", str(error))

    def getStandardButtons(self):
        button = QtWidgets.QDialogButtonBox.Close
        return int(getattr(button, "value", button))

    def reject(self):
        self.stop_animation()
        return True
