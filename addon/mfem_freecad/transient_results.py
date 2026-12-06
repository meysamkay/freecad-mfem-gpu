# SPDX-License-Identifier: MIT
"""Import selected accepted transient frames into a FreeCAD FEM analysis."""

import math

import FreeCAD as App
import ObjectsFem

from .model import prop


FIELDS = ("displacement_mm", "velocity_mm_per_s", "acceleration_mm_per_s2")


def import_transient_frames(analysis, source_mesh, node_ids, frames):
    doc = analysis.Document
    fm = source_mesh.FemMesh
    if source_mesh.Document != doc or len(node_ids) != len(fm.Nodes) or set(node_ids) != set(fm.Nodes):
        raise ValueError("Transient result node mapping does not match the analysis mesh")
    frames = list(frames)
    if not frames:
        raise ValueError("Transient results require at least one accepted frame")
    previous_step, previous_time = -1, -1.
    for frame in frames:
        step, time = frame["step"], frame["time_s"]
        if (type(step) is not int or step <= previous_step or not math.isfinite(time)
                or time < 0 or time <= previous_time):
            raise ValueError("Transient frame steps and timestamps must increase")
        previous_step, previous_time = step, time
        for key in FIELDS:
            values = frame[key]
            if len(values) != len(node_ids) or any(len(row) != 3 or not all(math.isfinite(v) for v in row)
                                                   for row in values):
                raise ValueError(f"Invalid transient nodal field {key}")

    mesh = ObjectsFem.makeMeshResult(doc, "MFEMTransientMesh")
    mesh.FemMesh = fm
    analysis.addObject(mesh)
    results = []
    for frame in frames:
        result = ObjectsFem.makeResultMechanical(doc, "MFEMTransientFrame")
        result.Label = f"MFEM transient at {frame['time_s']:.9g} s"
        result.Mesh = mesh
        result.NodeNumbers = node_ids
        result.DisplacementVectors = [App.Vector(*row) for row in frame["displacement_mm"]]
        result.DisplacementLengths = [math.hypot(*row) for row in frame["displacement_mm"]]
        prop(result, "Integer", "AcceptedStep", frame["step"], "Transient")
        prop(result, "Float", "TimeSeconds", frame["time_s"], "Transient")
        prop(result, "VectorList", "VelocityVectors", [App.Vector(*row) for row in frame["velocity_mm_per_s"]],
             "Transient", "Nodal velocities in mm/s")
        prop(result, "VectorList", "AccelerationVectors", [App.Vector(*row) for row in frame["acceleration_mm_per_s2"]],
             "Transient", "Nodal accelerations in mm/s²")
        analysis.addObject(result)
        results.append(result)
    doc.recompute()
    return results
