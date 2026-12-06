# SPDX-License-Identifier: MIT
"""Round-trip timestamps from the coupled oscillator and compare CPU/CUDA histories."""

import json
from pathlib import Path
import sys

import FreeCAD as App
import Fem
import ObjectsFem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
from mfem_freecad.transient_results import FIELDS, import_transient_frames


def compare(reference, raw):
    limits = (1e-10, 1e-10, 1e-9)
    errors = dict.fromkeys(FIELDS, 0.)
    assert raw["solve_backend"] == "cuda" and reference["solve_backend"] == "cpu"
    assert raw["restart_step"] == reference["restart_step"]
    for actual, expected in zip(raw["frames"], reference["frames"], strict=True):
        assert actual["step"] == expected["step"] and actual["time_s"] == expected["time_s"]
        for key in FIELDS:
            errors[key] = max(errors[key], *(abs(a - b) for a, b in zip(actual[key], expected[key], strict=True)))
    print("CPU/CUDA maximum history differences", errors)
    assert all(errors[key] <= limit for key, limit in zip(FIELDS, limits, strict=True))


def verify(document, names, frames):
    properties = ("DisplacementVectors", "VelocityVectors", "AccelerationVectors")
    for name, frame in zip(names, frames, strict=True):
        result = document.getObject(name)
        assert result.AcceptedStep == frame["step"] and abs(result.TimeSeconds - frame["time_s"]) <= 1e-12
        assert result.NodeNumbers == [1, 2] and set(result.Mesh.FemMesh.Nodes) == {1, 2}
        for key, prop in zip(FIELDS, properties, strict=True):
            for actual, expected in zip(getattr(result, prop), frame[key], strict=True):
                assert max(abs(a - b) for a, b in zip(actual, expected, strict=True)) <= 1e-12


def run(history, output, cpu_reference=None):
    raw = json.loads(history.read_text())
    if cpu_reference is not None:
        compare(json.loads(cpu_reference.read_text()), raw)
    all_frames = raw["frames"]
    assert all(frame["step"] == i for i, frame in enumerate(all_frames))
    frames = []
    for i in (0, raw["restart_step"], len(all_frames) - 1):
        frame = all_frames[i]
        # The two scalar oscillator coordinates become nodal x components.
        frames.append(dict(frame, **{key: [[x, 0., 0.] for x in frame[key]] for key in FIELDS}))
    doc = App.newDocument("TransientFixture")
    analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
    fem = Fem.FemMesh()
    fem.addNode(0, 0, 0, 1)
    fem.addNode(10, 0, 0, 2)
    fem.addEdge(1, 2)
    source = doc.addObject("Fem::FemMeshObject", "OscillatorMesh")
    source.FemMesh = fem
    analysis.addObject(source)
    results = import_transient_frames(analysis, source, [1, 2], frames)
    names = [result.Name for result in results]
    verify(doc, names, frames)
    doc.saveAs(str(output))
    App.closeDocument(doc.Name)
    reopened = App.openDocument(str(output))
    verify(reopened, names, frames)
    App.closeDocument(reopened.Name)
    print(f"PASS FreeCAD {raw['solve_backend']} timestamped transient result round trip")


if __name__ == "__main__":
    run(*(Path(path).resolve() for path in sys.argv[1:]))
