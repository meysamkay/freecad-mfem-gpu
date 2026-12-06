# SPDX-License-Identifier: MIT
"""Run native and Abaqus Hex8 CPU jobs and export VTK result bundles."""

import argparse
from itertools import chain
import json
import math
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

from import_abaqus import import_deck

JOB_FIELDS = {
    "schema_version", "units", "analysis", "device", "nodes", "node_ids", "elements",
    "element_ids", "material", "region_materials", "dirichlet", "loads", "solver",
    "boundary_faces", "abaqus",
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def ids(values, count, name):
    check(isinstance(values, list) and len(values) == count
          and all(type(i) is int and 0 <= i < 2**64 for i in values)
          and len(set(values)) == count, f"{name} must contain one distinct nonnegative ID per row.")
    return values


def vectors(rows, count, name):
    check(isinstance(rows, list) and len(rows) == count
          and all(isinstance(row, list) and len(row) == 3
                  and all(type(v) in (int, float) and math.isfinite(v) for v in row)
                  for row in rows), f"{name} must contain one finite vector per node.")
    return rows


def nodal_forces(rows, count):
    result = [[0., 0., 0.] for _ in range(count)]
    for item in rows:
        node, component, value = item["node"], item["component"], item["value"]
        check(type(node) is int and 0 <= node < count and type(component) is int
              and 0 <= component < 3 and type(value) in (int, float) and math.isfinite(value),
              "Invalid nodal force entry.")
        result[node][component] += value
    return vectors(result, count, "Nodal forces")


def array(parent, name, kind, values, components=1):
    field = ET.SubElement(parent, "DataArray", Name=name, type=kind,
                          NumberOfComponents=str(components), format="ascii")
    field.text = " ".join(map(str, values))


def exchange(job, result):
    """Pair the solved mesh with result fields only after checking row identity."""
    points, elements = job["nodes"], job["elements"]
    npoint, ncell = len(points), len(elements)
    node_ids = ids(job.get("node_ids", list(range(npoint))), npoint, "node_ids")
    abaqus = job.get("abaqus", {})
    if "element_ids" in abaqus and "element_ids" in job:
        check(abaqus["element_ids"] == job["element_ids"], "Conflicting source element IDs.")
    element_ids = ids(abaqus.get("element_ids", job.get("element_ids", list(range(ncell)))),
                      ncell, "element_ids")
    connectivity = [element["nodes"] for element in elements]
    regions = [element["region"] for element in elements]
    check(result["status"] == "converged" and result["schema_version"] == 2
          and result["device"] == "cpu" and result["units"] == job["units"]
          and result["element_type"] == "hex8", "Expected a converged CPU Hex8 result.")
    check(result["nodes"] == npoint and result["elements"] == ncell and result["node_ids"] == node_ids
          and result["element_connectivity"] == connectivity and result["element_regions"] == regions,
          "Result mesh IDs, connectivity or regions disagree with the input.")
    coordinates = vectors(points, npoint, "Coordinates")
    displacement = vectors(result["displacement"], npoint, "Displacement")
    applied = nodal_forces(job.get("loads", []), npoint)
    reactions = nodal_forces(result["reactions"], npoint)

    vtk = ET.Element("VTKFile", type="UnstructuredGrid", version="0.1", byte_order="LittleEndian")
    grid = ET.SubElement(vtk, "UnstructuredGrid")
    piece = ET.SubElement(grid, "Piece", NumberOfPoints=str(npoint), NumberOfCells=str(ncell))
    point = ET.SubElement(piece, "PointData", Vectors="displacement_mm")
    array(point, "node_id", "UInt64", node_ids)
    array(point, "displacement_mm", "Float64", chain.from_iterable(displacement), 3)
    array(point, "applied_force_N", "Float64", chain.from_iterable(applied), 3)
    array(point, "support_reaction_N", "Float64", chain.from_iterable(reactions), 3)
    cell = ET.SubElement(piece, "CellData", Scalars="region_id")
    array(cell, "element_id", "UInt64", element_ids)
    array(cell, "region_id", "Int32", regions)
    array(ET.SubElement(piece, "Points"), "coordinates_mm", "Float64",
          chain.from_iterable(coordinates), 3)
    cells = ET.SubElement(piece, "Cells")
    array(cells, "connectivity", "Int64", chain.from_iterable(connectivity))
    array(cells, "offsets", "Int64", range(8, 8 * ncell + 1, 8))
    array(cells, "types", "UInt8", [12] * ncell)  # VTK_HEXAHEDRON
    ET.indent(vtk)
    metadata = {
        "schema": "mfem_mesh_result_v1", "units": job["units"], "element_type": "hex8",
        "device": result["device"], "operator_backend": result["operator_backend"],
        "node_ids": node_ids, "element_ids": element_ids, "element_regions": regions,
    }
    for key in ("material", "region_materials", "abaqus"):
        if key in job:
            metadata[key] = job[key]
    return ET.ElementTree(vtk), metadata


def case_input(path):
    suffix = path.suffix.lower()
    if suffix == ".inp":
        return "abaqus", import_deck(path.read_text(encoding="utf-8-sig"))
    if suffix == ".json":
        return "native", read_json(path)
    raise ValueError("Case input must be an Abaqus .inp deck or native .json job.")


def run_case(solver, path, directory):
    kind, job = case_input(path)
    check(isinstance(job, dict) and job.get("schema_version") == 2
          and job.get("units") == "mm_N_MPa" and job.get("device", "cpu") == "cpu"
          and job.get("analysis", "linear_elastic") == "linear_elastic"
          and isinstance(job.get("elements"), list) and job["elements"]
          and all(isinstance(row, dict) and row.get("type") == "hex8" for row in job["elements"]),
          "Exchange supports linear Hex8 CPU jobs with schema version 2 and mm_N_MPa units.")
    extra = sorted(set(job).difference(JOB_FIELDS))
    check(not extra, f"Unsupported exchange job fields {', '.join(extra)}.")
    job_path, result_path = directory / "job.json", directory / "result.json"
    write_json(job_path, job)
    run = subprocess.run([str(solver), str(job_path), str(result_path)], capture_output=True, text=True)
    (directory / "solver.log").write_text(run.stdout + run.stderr, encoding="utf-8")
    if run.returncode != 0:
        error = read_json(result_path).get("error") if result_path.is_file() else None
        raise ValueError(f"Solver exited with status {run.returncode}. {error or 'See solver.log.'}")
    vtk, metadata = exchange(job, read_json(result_path))
    vtk.write(directory / "result.vtu", encoding="utf-8", xml_declaration=True)
    write_json(directory / "metadata.json", metadata)
    return kind


def run_batch(solver, manifest, output):
    request = read_json(manifest)
    check(isinstance(request, dict) and request.get("schema") == "mfem_exchange_batch_v1",
          "Expected an mfem_exchange_batch_v1 manifest.")
    cases = request.get("cases")
    check(isinstance(cases, list) and cases, "The batch requires a nonempty cases list.")
    names = set()
    for case in cases:
        check(isinstance(case, dict) and isinstance(case.get("id"), str)
              and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", case["id"])
              and isinstance(case.get("input"), str) and case["input"],
              "Each case requires a safe directory ID and an input path.")
        check(case["id"].casefold() not in names, f"Duplicate batch case ID {case['id']}.")
        names.add(case["id"].casefold())
    check(solver.is_file(), f"Solver executable does not exist at {solver}.")
    output.mkdir(parents=True, exist_ok=False)
    entries = []
    for case in cases:
        case_id = case["id"]
        directory = output / case_id
        entry = {"id": case_id, "input": case["input"]}
        try:
            directory.mkdir()
            kind = run_case(solver, (manifest.parent / case["input"]).resolve(), directory)
            entry.update(status="converged", source_format=kind, job=f"{case_id}/job.json",
                         result=f"{case_id}/result.json", vtu=f"{case_id}/result.vtu",
                         metadata=f"{case_id}/metadata.json")
        except (OSError, UnicodeError, ValueError, KeyError, TypeError, AttributeError, OverflowError) as error:
            entry.update(status="failed", error=str(error))
        entries.append(entry)
    write_json(output / "batch.json", {"schema": "mfem_exchange_batch_result_v1", "cases": entries})
    return all(entry["status"] == "converged" for entry in entries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("solver", "manifest", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    try:
        complete = run_batch(args.solver.resolve(), args.manifest.resolve(), args.output.resolve())
    except (OSError, UnicodeError, ValueError) as error:
        parser.exit(1, f"Mesh exchange batch. {error}\n")
    return 0 if complete else 1


if __name__ == "__main__":
    raise SystemExit(main())
