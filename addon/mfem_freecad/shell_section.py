# SPDX-License-Identifier: MIT
"""Persistent sections and ply results for the flat shell/solid reference."""

import json
import math

import FreeCAD as App
import ObjectsFem

from .model import prop
from .gmsh_tet10 import face_edges


def make_section(analysis, mesh):
    section = analysis.Document.addObject("App::FeaturePython", "MFEMShellSection")
    section.Label = "MFEM shell section"
    prop(section, "Link", "Mesh", mesh, "Section")
    prop(section, "IntegerList", "FaceNodeIDs", [], "Section", "Tri6 corners then midsides 01, 12, 20")
    prop(section, "Length", "Offset", "0 mm", "Section", "Signed offset along the positive shell normal")
    prop(section, "Float", "ShearFactor", 5 / 6, "Section")
    prop(section, "String", "PlyStack", "[]", "Section",
         "JSON rows ordered along the positive normal with thickness_mm, angle_rad, E1_MPa, E2_MPa, "
         "nu12, G12_MPa, G13_MPa and G23_MPa")
    analysis.addObject(section)
    return section


def section_payload(section):
    nodes = list(section.FaceNodeIDs)
    mesh = section.Mesh
    if not mesh or len(nodes) != 6 or len(set(nodes)) != 6:
        raise ValueError("Shell section needs a mesh and six distinct Tri6 node IDs")
    # FreeCAD may renumber elements when it reopens a FEM mesh.
    fm = mesh.FemMesh
    selected = face_edges(nodes)
    matches = [face for face in fm.Faces if len(conn := fm.getElementNodes(face)) == 6
               and face_edges(conn) == selected]
    if len(matches) != 1:
        raise ValueError("Shell section node IDs must identify one Tri6 face in the linked mesh")
    plies = json.loads(section.PlyStack)
    keys = {"thickness_mm", "angle_rad", "E1_MPa", "E2_MPa", "nu12", "G12_MPa", "G13_MPa", "G23_MPa"}
    if not isinstance(plies, list) or not plies or any(
        not isinstance(ply, dict) or set(ply) != keys or not all(_finite(x) for x in ply.values())
        for ply in plies
    ):
        raise ValueError("Shell section needs a nonempty stack of finite ply properties")
    shear, offset = section.ShearFactor, section.Offset.getValueAs("mm").Value
    if not math.isfinite(shear) or shear <= 0 or not math.isfinite(offset):
        raise ValueError("Invalid shell offset or shear factor")
    return {"face_node_ids": nodes, "offset_mm": offset, "shear_factor": shear, "plies": plies}


def _finite(value):
    return type(value) in (int, float) and math.isfinite(value)


def _row(row, size):
    return isinstance(row, list) and len(row) == size and all(_finite(x) for x in row)


def import_shell_result(analysis, section, node_ids, raw):
    definition = section_payload(section)
    fm = section.Mesh.FemMesh
    face_node_ids = raw["face_node_ids"]
    ply = raw["ply_index"]
    fraction = raw["ply_fraction"]
    displacement = raw["displacement_mm"]
    rotations = raw["shell_rotation_rad"]
    stress = raw["ply_stress_MPa"]
    if (face_node_ids != definition["face_node_ids"] or type(ply) is not int or not 0 <= ply < len(definition["plies"])
            or not _finite(fraction) or not 0 <= fraction <= 1 or not _row(stress, 3)
            or len(node_ids) != len(fm.Nodes) or set(node_ids) != set(fm.Nodes)
            or len(displacement) != len(node_ids) or not all(_row(row, 3) for row in displacement)
            or len(rotations) != 6 or not all(_row(row, 2) for row in rotations)):
        raise ValueError("Shell result field or mesh mapping is invalid")

    doc = analysis.Document
    mesh = ObjectsFem.makeMeshResult(doc, "MFEMShellResultMesh")
    mesh.FemMesh = fm
    result = ObjectsFem.makeResultMechanical(doc, "MFEMShellSolidResult")
    result.Label = "MFEM shell/solid result"
    result.Mesh = mesh
    result.NodeNumbers = node_ids
    result.DisplacementVectors = [App.Vector(*row) for row in displacement]
    result.DisplacementLengths = [math.hypot(*row) for row in displacement]
    prop(result, "Link", "ShellSection", section, "Shell")
    prop(result, "IntegerList", "ShellNodeIDs", face_node_ids, "Shell")
    prop(result, "VectorList", "ShellRotationsRad", [App.Vector(*row, 0) for row in rotations], "Shell")
    prop(result, "Integer", "PlyIndex", ply, "Shell", "Zero-based ply index")
    prop(result, "Float", "PlyFraction", fraction, "Shell")
    prop(result, "FloatList", "PlyStressMPa", stress, "Shell", "Centroid stress (sigma_11, sigma_22, tau_12)")
    prop(result, "String", "ActionBackend", raw["action_backend"], "Shell")
    analysis.addObject(mesh)
    analysis.addObject(result)
    doc.recompute()
    return result
