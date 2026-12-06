# MFEM Solid for FreeCAD

A working experimental FreeCAD FEM add-on for finite-strain solid mechanics,
with real MFEM CUDA kernels and frictionless rigid/deformable contact. This repository
contains the native solver, FreeCAD task panels, runnable examples, build scripts,
and numerical/GPU validation evidence.

The frozen 0.1.0 candidate covers the tested Linux x86-64 CPU and SM86 CUDA
configurations. See the [candidate capabilities and passing cases](docs/CANDIDATE_CAPABILITIES.md),
the [package installation and user guide](docs/USER_GUIDE.md), and the
[planar two-body tutorial](docs/DEFORMABLE_CONTACT.md).

## Developer checkout quick start

These steps use checkout builds and macros. Package users should follow the
installation guide above.

1. Open FreeCAD, then run `LaunchMFEM.FCMacro` using **Macro → Macros → Execute**.
   It loads the project locally and opens a ready-to-solve tension example.
2. Choose **cpu** or **cuda** and press **Solve**. CUDA is available on this
   machine's RTX 3060. The GUI stays responsive and provides **Cancel solve**.
3. A deformed, displacement-colored result mesh appears. The native FEM result
   object also contains averaged Cauchy, von Mises and principal stresses.
   Use FreeCAD's result controls to choose other fields/deformation scales.
4. Each run's input, log and result are saved under `results/freecad/run-*`.

For the contact example, use FreeCAD's Python console:

```python
import sys
sys.path.insert(0, '/home/meysam/Work/freecad-mfem-gpu/addon')
from mfem_freecad.example import create
from mfem_freecad.gui import SolverPanel
FreeCADGui.Control.showDialog(SolverPanel(create('contact')))
```

To load the full workbench without installing globally, execute in the console:

```python
exec(open('/home/meysam/Work/freecad-mfem-gpu/addon/InitGui.py').read())
FreeCADGui.activateWorkbench('MFEMWorkbench')
```

The macro already adds the module path and registers commands. For persistent
installation, link this project's `addon` directory into the FreeCAD user Mod
folder as `MFEMSolid`, then restart. Keep the project layout intact: the default
executable and examples are resolved relative to the add-on. The MFEM add-on link is installed in this machine's FreeCAD user module folder.

## Your own Tet4 tutorial model

- Create a FEM analysis and a **first-order tetrahedral volume mesh** in FreeCAD.
  Set Gmsh's element order to 1. Select the mesh and use **Add MFEM solver**.
- Select CAD faces and use **Prescribed displacement**. Zero checked components
  fixes those directions; unchecked components remain free. Provide enough
  constraints to remove all rigid-body motion. Native FEM fixed and constant
  translational displacement constraints also work.
- Select loaded faces and use **Surface force**; enter total X/Y/Z forces in N.
  Force is distributed using reference triangle areas. Native FEM force objects
  are supported on faces using their direction and total force. Suppressed
  constraints are skipped. Pressure, custom amplitudes, displacement formulas
  and flow coupling are rejected. With no mesh assigned, the solver selects
  the sole mesh in its analysis.
- Set Young modulus (MPa) and Poisson ratio in the solver panel. A single native
  FEM material takes precedence. Use one material for this tutorial.
- For contact, use **Contact between faces** to choose deformable faces and a
  planar rigid support in the view or dropdowns. The editor shows the initial
  gap and derives the plane automatically. Double-click the contact to edit it.
  Mesh only the deformable body; the support defines an infinite stationary
  rigid plane. Set contact stiffness in N/mm³ and check penalty sensitivity.
  For two deformable bodies, choose **Deformable bodies (small sliding)** and
  mesh both separate solids in one compound. See the two-body guide above.
- Open **Solve / settings** or double-click the MFEM solver. Choose an executable,
  backend, increments and tolerance. The mesh must remain unchanged during a run.
- Successful solves automatically open FreeCAD's native result controls with
  displacement colouring and deformation scale 1. Original body geometry and
  old result meshes are hidden. Uncheck **Open results automatically after
  solving** to stay in the solver panel instead.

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

To run the native GUI integration test on this machine:

```sh
QT_QPA_PLATFORM=xcb LIBGL_ALWAYS_SOFTWARE=1 freecad \
  --user-cfg "$PWD/results/test-user.cfg" \
  --system-cfg "$PWD/results/test-system.cfg" "$PWD/tests/native_gui.FCMacro"
```

The software-rendering settings affect only the test's GUI; the solver still
uses CUDA. The macro solves, saves a document and viewport image, then exits.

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

## Native FEM solver menu

With `addon` installed in FreeCAD's user `Mod` directory, restart FreeCAD and
switch to **FEM**. Activate your analysis, then choose **MFEM** from the existing
solver submenu. Double-click SolverMFEM or use **Solver Job Control** to configure
and run it. The command adds to the active analysis, including when a document
contains multiple analyses.

Use the standard Gmsh or Netgen mesher with **first-order tetrahedra**. The solver
uses the analysis mesh; no MFEM-specific mesh is needed. Native fixed,
constant translational displacement and face force constraints are supported.
Use standard FEM material objects as usual. Native pressure, general contact,
spatial formulas and custom amplitudes remain unsupported and report errors.

The [stock FreeCAD control](docs/DAILY_DEVELOPMENT_TASKS.md#2026-11-26--w41d4-native-failure-repeated-and-remaining-work-ordered)
reproduced a VTK NumPy registration error (`KeyError: float32`) without the
add-on. The candidate's GUI evidence covers the MFEM Solid workbench.
Native FEM menu registration still requires a compatible stock profile.
