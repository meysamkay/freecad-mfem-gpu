# MFEM Solid 0.1.0 candidate capabilities

This matrix applies to the frozen MFEM 4.8.0 Linux x86-64 packages identified by candidate manifest SHA-256 `26b129dc2a095c41521ddd12311fb3bd7d72f87f763906f7c3940e1ec90ec936`. FreeCAD tests used 1.1.4 and the **MFEM Solid** workbench. CUDA tests used an RTX 3060 (SM86), driver 615.78.08. The CUDA package also contains the same CPU runtime. [Candidate manifest](../results/w42d1-9GorHv/candidate.sha256) · [Passing CPU IDs](../results/w42d1-9GorHv/run-cpu-4iVHi2/status.tsv) · [Passing CUDA IDs](../results/w42d1-9GorHv/run-cuda-rBpnGp/status.tsv) · [Test tolerances](../results/w42d1-9GorHv/test-registry.md)

## Packaged solver configurations

| Entry point and validated configuration | Backend | Passing case |
| --- | --- | --- |
| `mfem-solid` v1 Tet4, homogeneous compressible neo-Hookean elasticity, prescribed displacement, dead traction and rigid-plane penalty contact | CPU and CUDA | [TET4-ANALYTIC CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET4-ANALYTIC.log) · [CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/TET4-ANALYTIC.log) · [Independent CalculiX CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/CCX-CONTACT.log) · [Independent CalculiX CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/CCX-CONTACT.log) |
| `mfem-solid` v1 Tet4, one planar small-sliding deformable pair | CPU and CUDA | [TET4-PLANAR CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET4-PLANAR.log) · [CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/TET4-PLANAR.log) |
| `mfem-solid` v1 Tet4 named pairs and self-contact, including the tested Coulomb reversal, free tangential DOF and restart | CPU and CUDA | [TET4-COULOMB CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET4-COULOMB.log) · [CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/TET4-COULOMB.log) · [CPU objectivity](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET4-CONTACT-OBJECTIVITY.log) · [CPU cutback/restart](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET4-CONTACT-RESTART.log) |
| `mfem-solid` v2 curved Tet10 isotropic linear elasticity with nodal stress | CPU and CUDA | [TET10-LINEAR CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET10-LINEAR.log) · [CPU stress](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET10-STRESS.log) · [TET10-CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/TET10-CUDA.log) |
| `mfem-solid` v2 Tet10 rotated orthotropy and separate pressure/body-load cases | CPU | [TET10-ORTHO](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET10-ORTHO.log) · [TET10-SURFACE](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET10-SURFACE.log) |
| `mfem-solid` v2 nonlinear neo-Hookean Tet10, tested two-material and curved Tri6 normal/Coulomb gate, cutback and restart | CPU and CUDA | [TET10-NONLINEAR](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET10-NONLINEAR.log) · [CPU contact and energy](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/TET10-FRICTION-ENERGY.log) · [TET10-FRICTION-CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/TET10-FRICTION-CUDA.log) |
| `mfem-solid` v2 homogeneous Hex8 and Hex27 manufactured elastic cases | CPU and CUDA | [HEX-CONVERGENCE](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/HEX-CONVERGENCE.log) · [HEX-CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/HEX-CUDA.log) |
| `mfem-solid` v2 Wedge6, Pyramid5 and tested Hex8/hybrid transitions | CPU | [HYBRID-CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/HYBRID-CPU.log) |
| `mfem-thermal` Tet10 thermal gap/pressure-dependent contact, closing and opening | CPU | [THERMAL-CONTACT](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/THERMAL-CONTACT.log) |
| `mfem-thermoelastic` coupled Tet10 conduction and deformation histories | CPU and CUDA | [THERMOELASTIC CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/THERMOELASTIC.log) · [CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/THERMOELASTIC.log) |
| `mfem-consolidation` mixed Tet10 displacement and corner-pressure Terzaghi column | CPU and CUDA | [CONSOLIDATION CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/CONSOLIDATION.log) · [CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/CONSOLIDATION.log) |
| `mfem-fracture` cohesive and crack-growth batches with supplied stress intensity | CPU and CUDA | [FRACTURE-BATCH CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/FRACTURE-BATCH.log) · [CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/FRACTURE-BATCH.log) |
| `mfem-forming-fatigue` strip forming/remap/springback and strain-life rainflow/SWT coupon cases | CPU and CUDA | [FORMING-FATIGUE CPU](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/FORMING-FATIGUE.log) · [CUDA](../results/w42d1-9GorHv/run-cuda-rBpnGp/logs/FORMING-FATIGUE.log) |

CUDA is qualified for the listed cases and stages. For example, named-contact geometry search, projection and history handling use the host in the integrated Coulomb benchmarks. The linked logs record the actual split. The FreeCAD exporter restricts named pairs to CPU Tet4 or nonlinear CPU Tet10. CLI qualification applies to the JSON input path.

For a Hex20 or Hex27 mesh in FreeCAD, remesh with first-order Hex8 elements. To keep Hex27 elements, use a v2 JSON job with the MFEM CLI. The development bridge's preflight names the selected mesh and its unsupported order before launch. [Preflight test](../tests/check_freecad_hex_order_preflight.py) · [Passing check](../results/w44d4-KelcE5/qt/check.log)

## Installation, tutorials and migration

| Workflow | Passing case |
| --- | --- |
| Clean installation and automatic solver lookup in the MFEM workbench, supplied tension GUI example, headless tension and rigid contact, accepted result save/reopen | [CPU install and parity](../results/w42d2-S8z2jk/cpu-all-9savYW/check.log) · [SM86 CUDA install and parity](../results/w42d2-S8z2jk/cuda-all-PC7Pc3/check.log) |
| Fresh first-order Gmsh model with native fixed and displacement face restraints, packaged CPU solve and saved result | [Fresh box control](../results/w42d3-t5l17M/fresh-box.log) |
| CAD face restraints, area-weighted loads and rigid-support geometry/persistence | [Face export](../results/w42d3-t5l17M/face_export.log) · [Rigid support](../results/w42d3-t5l17M/contact_faces.log) |
| Model diagnostics for stale faces, unsupported backend/contact combinations and conflicting restraints | [Frozen package preflight](../results/w42d3-t5l17M/preflight.log) |
| Open pre-package FCStd, replace its checkout executable override with package lookup, rerun existing v1 contact and reopen the migrated result | [Legacy migration](../results/w42d3-t5l17M/migration.log) |

Stock native FEM startup with the current system VTK, independent-user acceptance, HIP, two-device MPI, Windows, macOS and other NVIDIA architectures remain outside this candidate's qualified profile. Earlier checkpoints for standalone research operators are historical references. [Native FEM and independent-user blockers](DAILY_DEVELOPMENT_TASKS.md#2026-11-26--w41d4-native-failure-repeated-and-remaining-work-ordered) · [User guide](USER_GUIDE.md)
