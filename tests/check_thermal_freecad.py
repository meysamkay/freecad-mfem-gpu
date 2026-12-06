# SPDX-License-Identifier: MIT
"""Save, reopen and rerun a FreeCAD Tet10 convection example using the CPU CLI."""

import json
from pathlib import Path
import subprocess
import sys

import FreeCAD as App
import Fem
import ObjectsFem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "addon"))
from examples.generate import block
from mfem_freecad.gmsh_tet10 import FREECAD_TO_H1
from mfem_freecad.thermal_step import make_thermal_step, solve_thermal_step, thermal_payload


def setup(exe):
    doc = App.newDocument("ConvectionExample")
    analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
    grid = block(1, mode="none")
    fem = Fem.FemMesh()
    coordinates = {}
    # FreeCAD compacts FEM node IDs on reopen. Use its contiguous numbering.
    for i, xyz in enumerate(grid["nodes"], 1):
        coordinates[i] = xyz
        fem.addNode(*xyz, i)
    edges = {}
    for i, raw in enumerate(grid["elements"], 1):
        corners = [j + 1 for j in raw]
        cell = corners[:]
        for j, k in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
            a, b = sorted((corners[j], corners[k]))
            if (a, b) not in edges:
                node = len(coordinates) + 1
                coordinates[node] = [(x + y) / 2 for x, y in zip(coordinates[a], coordinates[b])]
                fem.addNode(*coordinates[node], node)
                edges[a, b] = node
            cell.append(edges[a, b])
        fem.addVolume([cell[FREECAD_TO_H1.index(j)] for j in range(10)], 100 + i)
    mesh = doc.addObject("Fem::FemMeshObject", "Slab")
    mesh.FemMesh = fem
    analysis.addObject(mesh)
    step = make_thermal_step(analysis, mesh)
    step.ThermalExecutable = str(exe)
    step.PrescribedNodeIDs = [i for i, (x, _, _) in coordinates.items() if x == 0]
    step.ConvectionNodeIDs = [i for i, (x, _, _) in coordinates.items() if x == 1]
    step.PrescribedTemperature = "373.15 K"
    step.AmbientTemperature = "293.15 K"
    return doc, step, coordinates


def verify(doc, result, ids, time, increment):
    assert result.ThermalStep == doc.MFEMThermalStep
    assert result in doc.Analysis.Group
    assert result.ThermalBackend == "cpu" and result.TemperatureUnit == "K"
    assert result.NodeNumbers == ids and sorted(result.Mesh.FemMesh.Nodes) == ids
    assert result.FrameTime.getValueAs("s").Value == time
    assert result.ThermalIncrement == increment
    values = list(result.Temperature)
    assert len(values) == len(ids)
    assert result.Stats[20:22] == [min(values), max(values)]
    return values


def run(exe, out):
    out.mkdir(parents=True, exist_ok=True)
    setup_doc, result_doc = out / "ConvectionSetup.FCStd", out / "ConvectionResult.FCStd"
    doc, step, coordinates = setup(exe)
    original = thermal_payload(step)
    ids = original["node_ids"]
    assert len(original["convection_tri6"]) == 2 and len(ids) == 27

    complete = step.ConvectionNodeIDs
    step.ConvectionNodeIDs = complete[:-1]
    try:
        thermal_payload(step)
    except ValueError as exc:
        assert "complete exterior Tri6 faces" in str(exc)
    else:
        raise AssertionError("Partial convection face unexpectedly accepted")
    step.ConvectionNodeIDs = complete
    doc.recompute()
    doc.saveAs(str(setup_doc))
    before, = solve_thermal_step(step, out / "in_memory")
    initial = verify(doc, before, ids, 0., 1)
    App.closeDocument(doc.Name)

    doc = App.openDocument(str(setup_doc))
    step = doc.MFEMThermalStep
    assert thermal_payload(step) == original
    result, = solve_thermal_step(step, out / "first_reopen")
    values = verify(doc, result, ids, 0., 1)
    # At x=1, -k dT/dx = h(T-293.15). Other unprescribed faces are insulated.
    exact = [373.15 - 40 * coordinates[i][0] for i in ids]
    steady_error = max(abs(a - b) for a, b in zip(values, exact))
    # The integral of a quadratic face field is its area times the mean
    # of its three midsides. Each of the two triangles has area 0.5 mm².
    convection = sum(0.5 * 0.001 * (sum(values[i] for i in face[3:]) / 3 - 293.15)
                     for face in original["convection_tri6"])
    balance = abs(0.001 * 40 - convection)
    assert steady_error < 1e-8 and balance < 1e-11
    assert values == initial
    bad_path = out / "duplicate_face.job.json"
    rejected_path = out / "duplicate_face.result.json"
    bad_path.write_text(json.dumps(dict(original, convection_tri6=original["convection_tri6"] * 2)))
    rejected = subprocess.run([str(exe), str(bad_path), str(rejected_path)], capture_output=True, text=True)
    assert rejected.returncode == 1 and "Duplicate convection face" in rejected.stderr
    assert not rejected_path.exists()
    doc.saveAs(str(result_doc))
    App.closeDocument(doc.Name)

    doc = App.openDocument(str(result_doc))
    assert verify(doc, doc.MFEMThermalResult, ids, 0., 1) == values
    step = doc.MFEMThermalStep
    assert thermal_payload(step) == original
    rerun, = solve_thermal_step(step, out / "second_reopen")
    assert verify(doc, rerun, ids, 0., 1) == values
    assert json.loads((out / "first_reopen/thermal.result.json").read_text()) == json.loads(
        (out / "second_reopen/thermal.result.json").read_text())
    App.closeDocument(doc.Name)

    doc = App.openDocument(str(setup_doc))
    step = doc.MFEMThermalStep
    step.TimeStep = "1 s"
    step.Increments = 20
    transient_setup = out / "TransientSetup.FCStd"
    doc.recompute()
    doc.saveAs(str(transient_setup))
    App.closeDocument(doc.Name)
    doc = App.openDocument(str(transient_setup))
    step = doc.MFEMThermalStep
    assert step.Increments == 20 and step.TimeStep.getValueAs("s").Value == 1.
    frames = solve_thermal_step(step, out / "transient")
    series = [verify(doc, frame, ids, float(i), i) for i, frame in enumerate(frames, 1)]
    first_error = max(abs(a - b) for a, b in zip(series[0], exact))
    final_error = max(abs(a - b) for a, b in zip(series[-1], exact))
    assert first_error > 1. and final_error < 1e-8
    transient_result = out / "TransientResult.FCStd"
    frame_names = [frame.Name for frame in frames]
    doc.saveAs(str(transient_result))
    App.closeDocument(doc.Name)
    doc = App.openDocument(str(transient_result))
    assert [verify(doc, doc.getObject(name), ids, float(i), i)
            for i, name in enumerate(frame_names, 1)] == series
    App.closeDocument(doc.Name)

    print(f"FreeCAD {'.'.join(App.Version()[:3])} CPU. Steady analytical max error {steady_error:.3g} K, "
          f"boundary heat imbalance {balance:.3g} W, rerun max error 0 K.")
    print(f"Backward Euler: 20 frames from 1 s to 20 s, first/final steady error "
          f"{first_error:.3g}/{final_error:.3g} K.")
    print("PASS saved FreeCAD thermal steps, native temperatures and convection rerun")


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
