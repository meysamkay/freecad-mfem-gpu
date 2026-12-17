# SPDX-License-Identifier: MIT
"""Read-only accepted contact history for the FreeCAD task panel."""

import json
import math
from pathlib import Path

from PySide import QtCore, QtWidgets

from .bridge import analysis_for
from .general_contact import definitions, native_contacts
from .result_data import latest_result, saved_history


def accepted_interfaces(result, *, subincrements=False):
    if result.get("status") != "converged":
        raise ValueError("Choose a converged MFEM contact result.")
    pairs = {}
    field = "accepted_subincrements" if subincrements else "history"
    for index, row in enumerate(result.get(field, []), 1):
        step = index if subincrements else row.get("step")
        if type(step) is not int or step < 1 or row.get("event") not in (None, "increment_accepted"):
            continue
        for record in row.get("contact_interfaces", []):
            pairs.setdefault(record["id"], {})[step] = (row.get("load_factor"), record)
    if not pairs:
        for record in result.get("contact_interfaces", []):
            pairs[record["id"]] = {None: (None, record)}
    if not pairs:
        raise ValueError("This result has no accepted surface-pair contact records.")
    return pairs


def _number(value):
    return f"{value:.15g}" if type(value) in (int, float) and math.isfinite(value) else "Unavailable"


def _vector(value):
    if not isinstance(value, (list, tuple)) or len(value) != 3:
        return "Unavailable"
    return "(" + ", ".join(_number(component) for component in value) + ")"


class ContactResultsPanel:
    @classmethod
    def from_solver(cls, solver):
        native = latest_result(solver)
        if native is not None and getattr(native, "SolverHistory", ""):
            result = json.loads(native.SolverDiagnostics) | saved_history(solver, native)
        else:
            path = getattr(solver, "LastResult", "")
            if not path or not Path(path).expanduser().is_file():
                raise ValueError("Solve the analysis first. No MFEM result file is available.")
            result = json.loads(Path(path).expanduser().read_text())
        analysis = analysis_for(solver)
        labels = {pair.Name: pair.Label for pair in definitions(analysis, "Pair") + native_contacts(analysis)}
        return cls(result, labels)

    def __init__(self, result, labels):
        subincrements = bool(result.get("accepted_subincrements"))
        self.history = accepted_interfaces(result, subincrements=subincrements)
        self.form = QtWidgets.QWidget()
        self.form.setWindowTitle("MFEM contact results")
        layout = QtWidgets.QFormLayout(self.form)
        self.pair = QtWidgets.QComboBox()
        self.increment = QtWidgets.QComboBox()
        for pair_id in self.history:
            self.pair.addItem(labels.get(pair_id, pair_id), pair_id)
        layout.addRow("Contact pair", self.pair)
        layout.addRow("Accepted subincrement" if subincrements else "Accepted increment", self.increment)
        self.values = {}
        for key, label in (
            ("load_factor", "Load factor"),
            ("active_points", "Active contact points"),
            ("max_penetration_mm", "Maximum penetration (mm)"),
            ("min_gap_mm", "Minimum gap (mm)"),
            ("max_pressure_MPa", "Maximum pressure (MPa)"),
            ("max_slip_mm", "Maximum slip (mm)"),
            ("slave_force_N", "Slave force (N)"),
            ("master_force_N", "Master force (N)"),
        ):
            value = QtWidgets.QLabel()
            value.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
            self.values[key] = value
            layout.addRow(label, value)
        self.pair.currentIndexChanged.connect(self.select_pair)
        self.increment.currentIndexChanged.connect(self.show_values)
        self.select_pair()

    def select_pair(self, *_):
        old = self.increment.currentData()
        rows = self.history[self.pair.currentData()]
        self.increment.blockSignals(True)
        self.increment.clear()
        for step in sorted(rows, key=lambda value: value or 0):
            self.increment.addItem("Final" if step is None else str(step), step)
        previous = self.increment.findData(old)
        self.increment.setCurrentIndex(previous if previous >= 0 else self.increment.count() - 1)
        self.increment.blockSignals(False)
        self.show_values()

    def show_values(self, *_):
        rows = self.history[self.pair.currentData()]
        load, record = rows[self.increment.currentData()]
        self.values["load_factor"].setText(_number(load))
        for key in ("active_points", "max_penetration_mm", "min_gap_mm", "max_pressure_MPa", "max_slip_mm"):
            self.values[key].setText(_number(record.get(key)))
        for key in ("slave_force_N", "master_force_N"):
            self.values[key].setText(_vector(record.get(key)))

    def getStandardButtons(self):
        button = QtWidgets.QDialogButtonBox.Close
        return int(getattr(button, "value", button))

    def reject(self):
        return True
