# Abaqus input-deck subset

The importer converts a flat Abaqus input deck into one MFEM v2 CPU job for the final equilibrium of a linear static step. Supply coordinates in mm, forces in N and elastic moduli in MPa. Use one globally numbered mesh of ordinary full-integration `C3D8` bricks. Connectivity is passed to Hex8 in its original local order. For a small working deck, see the [two-material fixture](../tests/fixtures/abaqus_two_region_hex8.inp) and the [Abaqus solid element reference](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEELMRefMap/simaelm-r-3delem.htm).

```bash
python scripts/import_abaqus.py model.inp > job.json &&
  build-cpu/mfem-solid job.json result.json
```

The importer writes JSON only after the deck passes its checks. It returns exit status 1 on import failure and writes the diagnostic to stderr. Use a new output path when converting a deck.

| Abaqus keyword | Accepted input |
| --- | --- |
| `*HEADING` | Optional descriptive text. |
| `*NODE` | One label and three global Cartesian coordinates per row. Optional `NSET=name`. |
| `*ELEMENT` | `TYPE=C3D8` with one element label and eight node labels on one row. Optional `ELSET=name`. |
| `*NSET`, `*ELSET` | Named lists of explicit labels. Repeated set declarations append distinct members. |
| `*MATERIAL`, `*ELASTIC` | One named material followed by one isotropic row containing Young’s modulus and Poisson ratio. `TYPE=ISOTROPIC` is optional. |
| `*SOLID SECTION` | `ELSET=name, MATERIAL=name`, with an optional blank data row. Every element belongs to exactly one section. Auxiliary element sets may overlap. |
| `*BOUNDARY` | Direct displacement on a node label or node set. Enter the first DOF, optional last DOF and optional value. The last DOF defaults to the first and the default displacement is zero. DOFs 1–3 are global translations. Only zero values are accepted before the step. Within the step, a new prescribed value may be nonzero. Optional `TYPE=DISPLACEMENT`. |
| `*STEP`, `*STATIC`, `*END STEP` | Exactly one step with optional `NAME` and `NLGEOM=NO`. `*STATIC` immediately follows `*STEP` and accepts an optional row with up to four nonnegative time controls. The job represents final equilibrium, so these controls are read without transferring incrementation. |
| `*CLOAD` | Inside the static step, enter a node label or node set, a global DOF from 1 to 3, and the final force. A set receives that force on each member. |

The subset uses positive integer labels, case-insensitive keywords and unquoted names consisting of letters, digits, underscores or hyphens, starting with a letter or underscore. It accepts whole-line `**` comments, blank lines and real values with `E` or `D` exponents. Repeated load or boundary rows for the same expanded node and DOF are rejected. See the Abaqus references for [input syntax](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEMODRefMap/simamod-c-inputsyntax.htm), [boundary conditions](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEPRCRefMap/simaprc-c-boundary.htm), [elastic data](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEKEYRefMap/simakey-r-elastic.htm), [solid sections](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEKEYRefMap/simakey-r-solidsection.htm), [static controls](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEKEYRefMap/simakey-r-static.htm) and [concentrated loads](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEKEYRefMap/simakey-r-cload.htm).

The job keeps node and element declaration order. Its `node_ids` map mesh rows to original Abaqus labels. Region numbers follow section declaration order. The importer records original element labels, element and node sets, section assignments, and the step name under `abaqus`. Keep the job alongside the results to retain this source metadata.

Unsupported keywords, options and input forms fail with their source line. Examples include parts and instances, includes, generated or nested sets, reduced-integration or hybrid elements, distributed loads, amplitudes, output requests, plasticity, and multiple steps. Unsupported options include `GENERATE`, `OP`, and `AMPLITUDE`. Provide restraints sufficient to remove rigid motion. The native solver validates brick geometry.
