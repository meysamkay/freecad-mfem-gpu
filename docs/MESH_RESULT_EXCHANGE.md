# Hex8 mesh and result exchange

The [batch runner](../scripts/exchange_batch.py) accepts native MFEM v2 CPU Hex8 jobs and decks in the [Abaqus subset](ABAQUS_SUBSET.md). It runs the existing CPU solver and writes one result bundle per converged case. The Abaqus subset supplies isotropic elasticity. Native jobs retain their supported linear Hex8 material definitions. Give the runner self-contained jobs in mm, N and MPa. Native `element_ids` are optional exchange labels. Missing node or element labels use their zero-based row numbers.

Save a manifest such as the following next to the input files.

```json
{
  "schema": "mfem_exchange_batch_v1",
  "cases": [
    {"id": "native", "input": "native.json"},
    {"id": "imported", "input": "model.inp"}
  ]
}
```

```bash
python scripts/exchange_batch.py build-cpu/mfem-solid cases.json results/exchange-run
```

Relative input paths start at the manifest directory. Case IDs allow letters, digits, underscores and hyphens, starting with a letter or digit. The runner requires a fresh output directory. It runs cases in manifest order and records each outcome in `batch.json`. The batch exits 1 if any case fails, and later cases still run. A failed case includes its diagnostic and keeps the solver log when the solver was invoked. Converged entries identify their files with paths relative to the output root.

| File | Content |
| --- | --- |
| `job.json` | Native input used for the solve, including source labels and Abaqus metadata when present. |
| `result.json` | Original solver result, including per-DOF reactions and solver diagnostics. |
| `result.vtu` | VTK unstructured grid with undeformed coordinates in mm, Hex8 connectivity, persistent node and element IDs, region IDs, displacement vectors in mm and applied and support-reaction vectors in N. Nodes without a force entry have a zero vector for that field. |
| `metadata.json` | Exchange schema, units, actual backend and operator path, ordered source IDs and region IDs, native material definitions, and the imported Abaqus groups, sections and step when present. |

The exporter checks the returned node order, connectivity and regions against the solved job before pairing any fields with the mesh. Compare models that use different row order by persistent node and element IDs. The VTU uses standard ASCII point, cell and connectivity arrays. [VTK XML format](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html)
