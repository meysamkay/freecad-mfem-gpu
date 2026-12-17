# MFEM Solid for FreeCAD

Use MFEM from the **FEM** workbench for static solid mechanics on CPU or CUDA.
The add-on uses FreeCAD analysis objects, meshes, material cards, constraints
and mechanical results. It runs a separate MFEM executable.

**Try it immediately.** After installation, open
[NativeCantilever.FCStd](examples/NativeCantilever.FCStd), switch to FEM
and double-click **Solver MFEM**. The file includes a mesh, steel material,
support, loads and a solved mechanical result. Click **Solve** to rerun it.

## Solve an existing FEM model

1. Install the add-on and restart FreeCAD. If you use a checkout, build the
   solver first and link the checkout's `addon` directory into the active
   FreeCAD profile's `Mod` directory as `MFEM`. See the
   [installation and first model guide](docs/USER_GUIDE.md).
2. Switch to **FEM** and activate an analysis. Select **Solve → Solver MFEM**
   beside CalculiX and Elmer, or use its blue M toolbar button. Other solvers
   can stay in the analysis. MFEM selects the new solver in the tree.
3. Use a Gmsh or Netgen volume mesh, a **Solid Material**, supports and
   loads in that analysis. Double-click **SolverMFEM** to see the inputs.
   **Add FEM object…** opens FreeCAD's own creation commands.
4. Click **Check model**, then **Solve**. Alternatively, select the MFEM
   solver in the tree and use the FEM **Solve → Run Solver** command.
   **Solve → Solver Job Control** opens the same panel as a double-click.
5. Double-click the new mechanical result to inspect displacement and, on
   supported elements, stress. **Inspect data…** in Job Control shows
   forces, nodal values and solver history and exports CSV.

| Volume mesh | Default analysis | Device |
| --- | --- | --- |
| First-order tetrahedra (Tet4) | Finite-strain neo-Hookean elasticity | CPU or CUDA |
| Second-order tetrahedra (Tet10) without contact | Linear elasticity by default | CPU or CUDA |
| Tet4 or Tet10 with FEM Contact | Nonlinear contact, selected automatically | CPU or CUDA |
| Tet10 with **Nonlinear Tet10** selected | Finite-strain neo-Hookean elasticity | CPU in the panel |
| Hex8 | Linear elasticity | CPU or CUDA |
| Wedge6, Pyramid5, mixed first-order bricks, wedges and pyramids | Linear elasticity | CPU |

Native inputs include fixed and prescribed translations, total force on
vertices, edges or faces, face pressure, self-weight and **Contact**.
Open [NativeContact.FCStd](examples/NativeContact.FCStd) and double-click
**Solver MFEM** to check or rerun two-block compression. **Contact results…**
shows the force, pressure and penetration at each accepted increment.
See [setting up contact](docs/USER_GUIDE.md#7-native-contact) for mesh settings.
The
[user guide](docs/USER_GUIDE.md) covers assignments, contact restrictions,
units, working directories and error messages. The optional **MFEM Solid**
workbench retains the examples and advanced tools for existing documents.
`LaunchMFEM.FCMacro` opens the checkout's tension example.

This is experimental engineering software. Check mesh convergence and validate
the chosen model against independent references. The
[frozen 0.1.0 candidate](docs/CANDIDATE_CAPABILITIES.md) records earlier
qualification tests. Use the current source and matching binaries for the
FEM integration described here.

## Build reproducibly

Linux prerequisites: CMake >=3.24, C++ compiler, make, git, curl, tar, Python 3.
FreeCAD is needed only for the add-on, not the native solver or numerical tests.
All downloaded/build dependencies stay in `deps` and `build-*`.

```sh
cd /home/meysam/Work/freecad-mfem-gpu
bash scripts/bootstrap.sh cpu
bash scripts/bootstrap.sh cuda
```

The CUDA build downloads CUDA 12.8 components from NVIDIA and an isolated GCC 13
compiler from conda-forge. Allow approximately 6 GB for the dependencies/builds
on this machine, plus temporary download space. Nothing requires root. The
compiler lock pins exact package URLs; MFEM's commit and the JSON header checksum
are verified. CUDA component hashes are verified against NVIDIA's manifest.
The default CUDA architecture is **86** (RTX 3060); change
`-DCMAKE_CUDA_ARCHITECTURES=86` in scripts/build.sh for another target GPU.
The executable's local runtime library paths refer to this checkout; rebuild if
moving it. `cmake --install` alone is not a redistributable CUDA binary package.

CPU-only builds do not require NVIDIA libraries. CUDA builds support both `cpu`
and `cuda` jobs; requesting CUDA never silently falls back to CPU.

```sh
build-cuda/mfem-solid --capabilities
build-cpu/mfem-solid examples/tension.json results/tension.json
python tests/validate.py build-cuda/mfem-solid cpu cuda
python tests/benchmark.py
python tests/cancellation.py
PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/freecad_workflow.py
PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/face_export.py
```

## Test the FEM integration

On the tested Linux installation, run the following from this checkout.
The GUI test starts its own profile, generates a mesh, exercises the real
FEM menu, toolbar and both solve paths, saves and reopens the result, and
compares the same model with CalculiX when `ccx` is installed. Set
`MFEM_GMSH` to the Gmsh executable if it is outside PATH. To test a package,
pass its top-level directory to the script.

```sh
bash scripts/test_native_fem.sh
MFEM_TEST_DEVICE=cuda bash scripts/test_native_fem.sh
bash scripts/test_fem_models.sh cpu
# With CUDA and Netgen configured
MFEM_TEST_NETGEN=1 bash scripts/test_fem_models.sh cpu cuda
```

## Verified results and compatibility

See [validation report](docs/VALIDATION.md), [implementation/status](STATUS.md),
[numerical formulation](docs/ARCHITECTURE.md), and [JSON contract](docs/CONTRACT.md).
Measured 82,944-tet tension solve: CPU 29.44 s, CUDA 2.54 s (two-run medians,
single-thread CPU comparison, including startup/preprocessing). Small meshes
are faster on CPU. These are local measurements, not general performance claims.

| Component | Verified configuration |
|---|---|
| OS | Arch Linux x86-64 |
| FreeCAD | 1.1.4, Python 3.14.8, Qt 6 |
| MFEM | 4.8, serial (no MPI/METIS), double precision |
| CPU build | GCC 16.2.1 |
| CUDA build | CUDA 12.8.93 nvcc, isolated GCC 13.4, sm_86 |
| GPU/driver | RTX 3060 12 GB, NVIDIA 615.78.08 |
| Other platforms/backends | Not validated; no HIP/AMD GPU build provided |

Project code is MIT licensed. Dependency licensing and verified upstream sources
are recorded in docs/ARCHITECTURE.md.
