# SPDX-License-Identifier: MIT
"""Validate and retain fitted material records on existing FreeCAD FEM materials."""

import json
import math


def calibration_text(obj):
    return getattr(obj, "MFEMCalibration", "").strip()


def _number(record, field, value, unit=None):
    try:
        if type(value) in (int, float):
            result = float(value)
        elif unit and isinstance(value, str):
            import FreeCAD as App

            result = App.Units.Quantity(value).getValueAs(unit).Value
        else:
            raise ValueError
        if math.isfinite(result):
            return result
    except (ValueError, TypeError, OverflowError):
        pass
    units = f" in {unit} or a compatible quantity" if unit else ""
    raise ValueError(f"{record}.{field} requires a finite number{units}.")


def _row(record, field, values, unit=None):
    if not isinstance(values, list) or len(values) != 3:
        raise ValueError(f"{record}.{field} requires three values.")
    return [_number(record, field, value, unit) for value in values]


def _axes(values):
    if not isinstance(values, list) or len(values) != 3:
        raise ValueError("material.axes requires three basis vectors as rows.")
    rows = [_row("material", "axes", row) for row in values]
    if any(abs(sum(a * b for a, b in zip(rows[i], rows[j])) - (i == j)) > 1e-10
           for i in range(3) for j in range(i + 1)):
        raise ValueError("material axes must be orthonormal.")
    a, b, c = rows
    if sum(a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
           for i in range(3)) <= 0:
        raise ValueError("material axes must be right-handed.")
    return rows


def normalized(text):
    """Read one solver material record. Quantity strings use FreeCAD units."""
    if not text.strip():
        return None
    record = json.loads(text)
    if not isinstance(record, dict):
        raise ValueError("Import one JSON material object.")
    model = record.get("model", "isotropic")
    if model not in ("isotropic", "orthotropic", "neo_hookean"):
        raise ValueError("Calibrated model must be isotropic, orthotropic or neo_hookean.")
    result = {"model": model}
    allowed = {"model", "density_kg_per_m3"}
    if model == "orthotropic":
        allowed.update(("young_moduli", "shear_moduli", "poisson_ratios", "axes"))
        for field in ("young_moduli", "shear_moduli", "poisson_ratios"):
            result[field] = _row("material", field, record.get(field), None if field == "poisson_ratios" else "MPa")
        young, shear = result["young_moduli"], result["shear_moduli"]
        if min(young + shear) <= 0:
            raise ValueError("Orthotropic moduli must be positive.")
        a, b, c = (math.sqrt(v) for v in young)
        p12, p13, p23 = result["poisson_ratios"]
        x, y, z = -p12 * (b / a), -p13 * (c / a), -p23 * (c / b)
        if not (abs(x) < 1 and abs(y) < 1 and abs(z) < 1 and
                1 + 2 * x * y * z - x * x - y * y - z * z > 0):
            raise ValueError("Orthotropic normal compliance must be positive definite.")
        if "axes" in record:
            result["axes"] = _axes(record["axes"])
    else:
        allowed.update(("young_modulus", "poisson_ratio"))
        young = _number("material", "young_modulus", record.get("young_modulus"), "MPa")
        poisson = _number("material", "poisson_ratio", record.get("poisson_ratio"))
        if young <= 0 or not -1 < poisson < .5:
            raise ValueError("Require positive Young's modulus and -1 < Poisson ratio < 0.5.")
        result.update(young_modulus=young, poisson_ratio=poisson)
    if extra := record.keys() - allowed:
        raise ValueError("Unsupported calibrated material fields: " + ", ".join(sorted(extra)))
    if "density_kg_per_m3" in record:
        density = _number("material", "density_kg_per_m3", record["density_kg_per_m3"], "kg/m^3")
        if density < 0:
            raise ValueError("Density must be nonnegative.")
        result["density_kg_per_m3"] = density
    return result


def set_calibration(obj, text):
    text = text.strip()
    normalized(text)
    if "MFEMCalibration" not in obj.PropertiesList:
        if text:
            from .model import prop

            prop(obj, "String", "MFEMCalibration", text, "MFEM Material",
                 "Calibrated material JSON. Edit or import through MFEM Solid.")
    else:
        obj.MFEMCalibration = text


def export_calibration(obj, *, nonlinear):
    fields = normalized(calibration_text(obj))
    if fields is None:
        return None
    model = fields["model"]
    if nonlinear and model != "neo_hookean":
        raise ValueError(f"{obj.Label}: nonlinear MFEM jobs require neo_hookean calibration.")
    if not nonlinear and model == "neo_hookean":
        raise ValueError(f"{obj.Label}: neo_hookean calibration requires a nonlinear MFEM job.")
    return fields
