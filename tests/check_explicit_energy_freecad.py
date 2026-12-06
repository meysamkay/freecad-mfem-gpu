# SPDX-License-Identifier: MIT

import json
from pathlib import Path
import sys

import FreeCAD as App
import Fem
import ObjectsFem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
from mfem_freecad.explicit_energy_results import ENERGY_FIELDS, import_explicit_energy


def run(history, output):
    raw = json.loads(history.read_text())
    frames = raw["frames"]
    doc = App.newDocument("ExplicitImpact")
    analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
    result = import_explicit_energy(analysis, frames)
    name = result.Name
    doc.saveAs(str(output))
    App.closeDocument(doc.Name)
    doc = App.openDocument(str(output))
    result = doc.getObject(name)
    assert result in doc.Analysis.Group
    largest = 0.
    for key, field in ENERGY_FIELDS.items():
        for actual, frame in zip(getattr(result, field), frames, strict=True):
            largest = max(largest, abs(actual - frame[key]))
    assert largest <= 1e-12
    App.closeDocument(doc.Name)
    print(f"PASS FreeCAD {raw['backend']} explicit energy history, {len(frames)} frames, max field error {largest}")


if __name__ == "__main__":
    run(*(Path(path).resolve() for path in sys.argv[1:]))
