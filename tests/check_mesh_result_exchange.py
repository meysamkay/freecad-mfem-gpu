# SPDX-License-Identifier: MIT
"""Compare independently ordered native and Abaqus models through a VTK reader."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader


ROOT = Path(__file__).resolve().parents[1]


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def native_job():
    # Independent construction by x station, followed by ascending node label
    # and reverse element order relative to the source deck.
    sections = [(101, 12, 181, 82), (23, 64, 103, 104), (70, 91, 92, 93)]
    coordinates = {}
    for x, plane in enumerate(sections):
        for label, (y, z) in zip(plane, ((0, 0), (1, 0), (0, 1), (1, 1))):
            coordinates[label] = [x, y, z]
    ordered = sorted(coordinates)
    index = {tuple(coordinates[label]): row for row, label in enumerate(ordered)}
    elements = []
    for x in (1, 0):
        connectivity = [(x, 0, 0), (x + 1, 0, 0), (x + 1, 1, 0), (x, 1, 0),
                        (x, 0, 1), (x + 1, 0, 1), (x + 1, 1, 1), (x, 1, 1)]
        elements.append({"type": "hex8", "region": 2 - x,
                         "nodes": [index[point] for point in connectivity]})
    return {
        "schema_version": 2, "units": "mm_N_MPa", "device": "cpu",
        "nodes": [coordinates[label] for label in ordered], "node_ids": ordered,
        "elements": elements, "element_ids": [6, 75],
        "region_materials": [
            {"region": 1, "young_modulus": 2000, "poisson_ratio": 0},
            {"region": 2, "young_modulus": 1000, "poisson_ratio": 0},
        ],
        "dirichlet": [{"node": index[(0, y, z)], "component": dof, "value": 0}
                      for z in (0, 1) for y in (0, 1) for dof in range(3)]
                     + [{"node": index[(2, 0, 1)], "component": 1, "value": 0}],
        "loads": [{"node": index[(2, y, z)], "component": 0, "value": 2.5}
                  for z in (0, 1) for y in (0, 1)],
    }


def read_vtu(path, job, metadata):
    reader = vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.Update()
    mesh = reader.GetOutput()
    assert reader.GetErrorCode() == 0
    assert mesh.GetNumberOfPoints() == len(job["nodes"]) == 12
    assert mesh.GetNumberOfCells() == len(job["elements"]) == 2
    assert metadata["schema"] == "mfem_mesh_result_v1"
    assert (metadata["units"], metadata["device"], metadata["element_type"]) == ("mm_N_MPa", "cpu", "hex8")
    assert metadata["operator_backend"] in ("cpu_assembled", "cpu_matrix_free")
    point_data, cell_data = mesh.GetPointData(), mesh.GetCellData()
    point_labels = point_data.GetArray("node_id")
    assert [point_labels.GetValue(i) for i in range(12)] == metadata["node_ids"] == job["node_ids"]
    element_labels = cell_data.GetArray("element_id")
    regions = cell_data.GetArray("region_id")
    assert [element_labels.GetValue(i) for i in range(2)] == metadata["element_ids"]
    assert [regions.GetValue(i) for i in range(2)] == metadata["element_regions"]
    cells = {}
    for row, element in enumerate(job["elements"]):
        assert mesh.GetCellType(row) == 12
        cell = mesh.GetCell(row)
        assert cell.GetNumberOfPoints() == 8
        assert [cell.GetPointId(i) for i in range(8)] == element["nodes"]
        cells[element_labels.GetValue(row)] = (
            regions.GetValue(row), [point_labels.GetValue(cell.GetPointId(i)) for i in range(8)])
    points = {point_labels.GetValue(i): mesh.GetPoint(i) for i in range(12)}
    assert [mesh.GetPoint(i) for i in range(12)] == list(map(tuple, job["nodes"]))
    fields = {}
    for name in ("displacement_mm", "applied_force_N", "support_reaction_N"):
        data = point_data.GetArray(name)
        assert data.GetNumberOfTuples() == 12 and data.GetNumberOfComponents() == 3
        fields[name] = {point_labels.GetValue(i): data.GetTuple3(i) for i in range(12)}
    return points, cells, fields


def check(executable, output):
    fixture = ROOT / "tests/fixtures/abaqus_two_region_hex8.inp"
    write_json(output / "native.json", native_job())
    cases = [{"id": "native", "input": "native.json"},
             {"id": "imported", "input": os.path.relpath(fixture, output)}]
    command = [sys.executable, str(ROOT / "scripts/exchange_batch.py"), str(executable)]

    def launch(name, entries):
        request = output / f"{name}.json"
        write_json(request, {"schema": "mfem_exchange_batch_v1", "cases": entries})
        return subprocess.run([*command, str(request), str(output / name)],
                              capture_output=True, text=True)

    run = launch("accepted", cases)
    assert run.returncode == 0, run.stderr
    root = output / "accepted"
    report = read_json(root / "batch.json")
    assert report["schema"] == "mfem_exchange_batch_result_v1"
    assert [(row["id"], row["source_format"], row["status"]) for row in report["cases"]] == [
        ("native", "native", "converged"), ("imported", "abaqus", "converged")]
    native, imported = report["cases"]
    n_job, a_job = [read_json(root / row["job"]) for row in (native, imported)]
    n_metadata, a_metadata = [read_json(root / row["metadata"]) for row in (native, imported)]
    assert n_metadata["element_ids"] == [6, 75] and a_metadata["element_ids"] == [75, 6]
    assert a_metadata["abaqus"] == a_job["abaqus"]
    assert a_metadata["abaqus"]["element_sets"] == {"ROOT": [75], "TIP": [6], "ALL_SOLIDS": [6, 75]}
    assert n_metadata["region_materials"] == a_metadata["region_materials"]
    assert n_metadata["operator_backend"] == a_metadata["operator_backend"]
    p_native, e_native, fields_native = read_vtu(root / native["vtu"], n_job, n_metadata)
    p_imported, e_imported, fields_imported = read_vtu(root / imported["vtu"], a_job, a_metadata)
    assert p_native == p_imported and e_native == e_imported
    for field, tolerance in (("displacement_mm", 1e-12), ("applied_force_N", 1e-9),
                             ("support_reaction_N", 1e-9)):
        error = max(abs(a - b)
                    for node in p_native
                    for a, b in zip(fields_native[field][node], fields_imported[field][node]))
        assert error <= tolerance
        print(f"{field}: maximum native/imported difference {error:.3g}")
    assert abs(fields_imported["displacement_mm"][93][0] - .015) < 1e-12
    assert abs(sum(force[0] for force in fields_imported["support_reaction_N"].values()) + 10.) < 1e-9
    for entry in report["cases"]:
        raw = read_json(root / entry["result"])
        metadata = read_json(root / entry["metadata"])
        assert raw["status"] == "converged"
        for key in ("node_ids", "element_regions", "device", "operator_backend", "units"):
            assert raw[key] == metadata[key]
    print("PASS VTK geometry, connectivity, labels, regions, materials and source metadata")

    sys.path.insert(0, str(ROOT / "scripts"))
    from exchange_batch import exchange

    raw["node_ids"].reverse()
    try:
        exchange(a_job, raw)
    except ValueError as error:
        assert "disagree with the input" in str(error)
    else:
        raise AssertionError("Exporter paired fields with the wrong node order")

    previous_report = (root / "batch.json").read_bytes()
    assert launch("accepted", cases).returncode == 1
    assert (root / "batch.json").read_bytes() == previous_report
    (output / "unsupported.inp").write_text("*Include, input=missing.inp\n", encoding="utf-8")
    invalid = native_job()
    invalid["elements"][0]["nodes"] = [200]
    write_json(output / "invalid.json", invalid)
    failed = launch("partial", [{"id": "bad-deck", "input": "unsupported.inp"},
                                cases[1], {"id": "bad-solve", "input": "invalid.json"}])
    assert failed.returncode == 1
    partial = output / "partial"
    errors = read_json(partial / "batch.json")["cases"]
    assert [row["status"] for row in errors] == ["failed", "converged", "failed"]
    assert "Unsupported Abaqus keyword *INCLUDE" in errors[0]["error"]
    assert "Solver exited with status" in errors[2]["error"]
    assert (partial / "bad-solve" / "solver.log").is_file()
    assert all("vtu" not in row and not (partial / row["id"] / "result.vtu").exists()
               for row in (errors[0], errors[2]))
    assert (partial / "imported" / "result.vtu").read_bytes() == (root / "imported" / "result.vtu").read_bytes()
    print("PASS batch order, isolated failures, retained outputs and reproducible VTU")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    check(args.executable.resolve(), args.output.resolve())
