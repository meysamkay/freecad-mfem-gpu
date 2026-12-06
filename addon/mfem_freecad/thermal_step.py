# SPDX-License-Identifier: MIT
"""Persistent CPU Tet10 thermal steps and native FreeCAD temperature frames."""

from collections import Counter
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from .bridge import analysis_for, mesh_data
from .gmsh_tet10 import FREECAD_TO_H1, OUTWARD_FACES, SWAP_CORNERS_1_2
from .model import prop
from .package_runtime import default_executable


def make_thermal_step(analysis, mesh):
    if mesh not in analysis.Group or not hasattr(mesh, "FemMesh"):
        raise ValueError("Select a Tet10 volume mesh in a FEM analysis.")
    step = analysis.Document.addObject("App::FeaturePython", "MFEMThermalStep")
    step.Label = "MFEM thermal step"
    group = "Thermal step"
    prop(step, "Link", "Mesh", mesh, group)
    prop(step, "File", "ThermalExecutable", str(default_executable("mfem-thermal", "cpu")), group)
    prop(step, "Float", "Conductivity", 0.001, group, "Conductivity in W/(mm K)")
    prop(step, "Float", "VolumetricHeatCapacity", 0.001, group, "Heat capacity in J/(mm³ K)")
    prop(step, "IntegerList", "PrescribedNodeIDs", [], group, "Mesh nodes held at the prescribed temperature")
    prop(step, "Temperature", "PrescribedTemperature", "373.15 K", group)
    prop(step, "IntegerList", "ConvectionNodeIDs", [], group, "Mesh nodes defining complete exterior Tri6 faces")
    prop(step, "Float", "ConvectionCoefficient", 0.001, group, "Film coefficient in W/(mm² K)")
    prop(step, "Temperature", "AmbientTemperature", "293.15 K", group)
    prop(step, "Temperature", "InitialTemperature", "293.15 K", group, "Initial value at free nodes for transient steps")
    prop(step, "Time", "TimeStep", "0 s", group, "Use zero with one increment for a steady solve")
    prop(step, "Integer", "Increments", 1, group, "Number of equal backward Euler increments for a positive time step")
    analysis.addObject(step)
    analysis.Document.recompute()
    return step


def thermal_payload(step):
    mesh = step.Mesh
    if mesh is None:
        raise ValueError("Thermal step needs a linked Tet10 mesh.")
    ids, points, raw_cells = mesh_data(mesh, nodes_per_element=10)
    if ids != list(range(1, len(ids) + 1)):
        raise ValueError("Thermal steps require contiguous node IDs starting at 1 for FreeCAD save/reopen.")
    points_by_id = mesh.FemMesh.Nodes
    row = {node: i for i, node in enumerate(ids)}
    hot = set(step.PrescribedNodeIDs)
    cool = set(step.ConvectionNodeIDs)
    if not hot or not cool or not (hot | cool) <= row.keys():
        raise ValueError("Prescribed and convection selections must name existing mesh node IDs.")

    cells, candidates = [], []
    for raw in raw_cells:
        cell = [raw[i] for i in FREECAD_TO_H1]
        a, b, c, d = (points_by_id[ids[i]] for i in cell[:4])
        if (b - a).dot((c - a).cross(d - a)) < 0.:
            cell = [cell[i] for i in SWAP_CORNERS_1_2]
        cells.append(cell)
        candidates.extend(tuple(cell[i] for i in slots) for slots in OUTWARD_FACES)

    counts = Counter(frozenset(face[:3]) for face in candidates)
    cool_rows = {row[node] for node in cool}
    faces = [face for face in candidates
             if counts[frozenset(face[:3])] == 1 and set(face) <= cool_rows]
    if {i for face in faces for i in face} != cool_rows:
        raise ValueError("Convection node IDs must cover complete exterior Tri6 faces, including midsides.")

    return dict(schema="mfem_thermal_step_v1", nodes_mm=points, node_ids=ids, tet10=sorted(cells),
                prescribed_rows=sorted(row[node] for node in hot), convection_tri6=sorted(faces),
                conductivity_W_per_mm_K=step.Conductivity, capacity_J_per_mm3_K=step.VolumetricHeatCapacity,
                convection_W_per_mm2_K=step.ConvectionCoefficient,
                prescribed_K=step.PrescribedTemperature.getValueAs("K").Value,
                ambient_K=step.AmbientTemperature.getValueAs("K").Value,
                initial_K=step.InitialTemperature.getValueAs("K").Value,
                time_step_s=step.TimeStep.getValueAs("s").Value, increments=step.Increments)


def solve_thermal_step(step, output):
    """Run the CPU solver and add native FEM result frames to the same analysis."""
    import ObjectsFem
    from femresult.resulttools import fill_femresult_stats

    analysis = analysis_for(step)
    if analysis is None or step.Mesh not in analysis.Group:
        raise ValueError("Thermal step and its mesh must belong to the same FEM analysis.")
    job = thermal_payload(step)
    executable = Path(step.ThermalExecutable).expanduser().resolve()
    if not executable.is_file():
        raise ValueError("Set Thermal Executable to mfem-thermal from a CPU build.")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    job_path, result_path = output / "thermal.job.json", output / "thermal.result.json"
    job_path.write_text(json.dumps(job, allow_nan=False, indent=2) + "\n", encoding="utf8")
    run = subprocess.run([str(executable), str(job_path), str(result_path)], capture_output=True, text=True)
    if run.returncode != 0:
        raise RuntimeError(run.stderr.strip() or f"MFEM thermal solver exited with status {run.returncode}.")
    raw = json.loads(result_path.read_text(encoding="utf8"))
    ids, frames = job["node_ids"], raw["frames"]
    if raw["backend"] != "cpu" or raw["node_ids"] != ids or len(frames) != job["increments"]:
        raise ValueError("Thermal result backend, node mapping or step count differs from the input.")
    for i, frame in enumerate(frames, 1):
        temps = frame["temperature_K"]
        if (frame["time_s"] != i * job["time_step_s"] or len(temps) != len(ids)
                or not all(type(t) in (int, float) and math.isfinite(t) for t in temps)):
            raise ValueError("Invalid thermal result timestamp or nodal temperature field.")

    doc = step.Document
    doc.openTransaction("Import MFEM thermal results")
    try:
        mesh = ObjectsFem.makeMeshResult(doc, "MFEMThermalMesh")
        mesh.FemMesh = step.Mesh.FemMesh
        analysis.addObject(mesh)
        results = []
        for i, frame in enumerate(frames, 1):
            time = frame["time_s"]
            result = ObjectsFem.makeResultMechanical(doc, "MFEMThermalResult")
            result.Label = f"{step.Label} at {time:.9g} s" if time else f"{step.Label} (steady)"
            result.Mesh = mesh
            result.NodeNumbers = ids
            result.Temperature = frame["temperature_K"]
            prop(result, "Link", "ThermalStep", step, "Thermal")
            prop(result, "Time", "FrameTime", f"{time:.17g} s", "Thermal")
            prop(result, "Integer", "ThermalIncrement", i, "Thermal")
            prop(result, "String", "ThermalBackend", raw["backend"], "Thermal")
            prop(result, "String", "TemperatureUnit", "K", "Thermal")
            fill_femresult_stats(result)
            analysis.addObject(result)
            results.append(result)
        doc.recompute()
        doc.commitTransaction()
    except Exception:
        doc.abortTransaction()
        raise
    return results


class ThermalStepCommand:
    def GetResources(self):
        return dict(MenuText="Thermal step", ToolTip="Select a Tet10 mesh to add a thermal step, or select a step to solve")

    def IsActive(self):
        import FreeCAD as App
        return App.ActiveDocument is not None

    def Activated(self):
        import FreeCAD as App
        import FreeCADGui as Gui
        from PySide import QtWidgets

        try:
            selection = Gui.Selection.getSelection()
            if len(selection) != 1:
                raise ValueError("Select one Tet10 analysis mesh or an MFEM thermal step.")
            item = selection[0]
            if hasattr(item, "ThermalExecutable"):
                with TemporaryDirectory(prefix="mfem-thermal-") as output:
                    selected = solve_thermal_step(item, output)[-1]
            else:
                analysis = analysis_for(item)
                if analysis is None:
                    raise ValueError("Select a Tet10 volume mesh in a FEM analysis.")
                selected = make_thermal_step(analysis, item)
            Gui.Selection.clearSelection()
            Gui.Selection.addSelection(selected)
        except Exception as exc:
            App.Console.PrintError(f"MFEM thermal: {exc}\n")
            QtWidgets.QMessageBox.warning(None, "MFEM thermal", str(exc))
