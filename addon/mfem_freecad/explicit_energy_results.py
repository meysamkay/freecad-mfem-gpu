# SPDX-License-Identifier: MIT
"""Persist accepted explicit energy histories in a FreeCAD FEM analysis."""

import math

from .model import prop


ENERGY_FIELDS = {
    "time_s": "TimeSeconds",
    "kinetic_N_mm": "KineticEnergyNmm",
    "internal_N_mm": "InternalEnergyNmm",
    "contact_N_mm": "ContactEnergyNmm",
}


def import_explicit_energy(analysis, frames):
    values = {name: [] for name in ENERGY_FIELDS}
    for frame in frames:
        for name in values:
            value = frame[name]
            if type(value) not in (int, float) or not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid explicit energy history value for {name}")
            values[name].append(value)
    time = values["time_s"]
    if not time or any(a >= b for a, b in zip(time, time[1:])):
        raise ValueError("Explicit energy history needs increasing accepted timestamps")
    doc = analysis.Document
    result = doc.addObject("App::FeaturePython", "MFEMExplicitEnergy")
    result.Label = "MFEM explicit energy history"
    for name, field in ENERGY_FIELDS.items():
        prop(result, "FloatList", field, values[name], "Explicit energy")
        result.setEditorMode(field, 1)
    analysis.addObject(result)
    doc.recompute()
    return result
