# MFEM Solid release roadmap

This document covers the initial package. The [general-purpose solver roadmap](SOLVER_ROADMAP.md) covers second-order elements, general frictional contact, advanced nonlinear analysis, dynamics and coupled physics.

## First release

A FreeCAD FEM user can install MFEM Solid, open a supplied example or set up a supported model, run it on CPU or an available CUDA device, and interpret the result through the FreeCAD GUI. The first release targets one clean, explicitly supported Linux/FreeCAD configuration.

Use the current mechanics scope as the release baseline: first-order tetrahedra, one homogeneous compressible neo-Hookean material, prescribed displacements and dead surface forces, frictionless rigid-plane contact, and the validated planar small-sliding two-body contact case. The existing tension and contact examples, CPU/CUDA regressions and GUI macros are starting points. The current [validation report](VALIDATION.md) records prior runs and their constraints.

The solver session owns C++ mechanics, nonlinear algorithms, device kernels and numerical regressions. The parallel add-on track owns the FreeCAD workflow, installation and release acceptance. Start from the current working tree and coordinate before changing shared contract fields, examples or tests. Use recorded result and event fixtures to build and test the UI while the solver work proceeds.

## Milestones in dependency order

### 1. Make installation and launch reproducible

- Build and test a local release package in a fresh FreeCAD profile, outside the source checkout. Provide a supported CPU install path, metadata, icons, a versioned solver lookup and a documented uninstall/update path. Validate the CUDA install path separately, including runtime dependencies and the declared GPU architecture coverage. Move the installed package to another directory and verify its supported runtime layout.
- Use executable capabilities to populate backend options and distinguish a missing executable, an incompatible contract, a build without CUDA and a CUDA runtime/device failure. Select a usable CPU default and display the backend used for every run. Provide file pickers and a way to rerun the capability check.
- Verify standard FEM startup and MFEM menu registration without the test-only VTK workaround. Reproduce the documented `KeyError: float32` issue and resolve it through a compatible environment or supported dependency fix before declaring that configuration supported.

**Exit check** — From a fresh supported profile, the user can follow the install guide, find MFEM in FEM, and run tension on CPU without a macro or console command. A CUDA-equipped supported host also solves it on CUDA, and a CPU-only host gets usable backend choices.

### 2. Make supported model setup discoverable

- Give the solver panel a model summary and a **Check model** action. Show the target analysis, mesh and element order, effective material and its source, active restraints and loads, and each contact face and initial gap. Put tolerances, executable and output overrides under advanced settings.
- Reuse the exporter’s checks so preflight and execution agree. Identify offending objects and corrections for cases such as a missing or ambiguous mesh, unsupported element order, stale CAD face references, conflicting prescribed displacements and unsupported contact geometry. Check mesh quality and restraint adequacy where reliable, with warnings for heuristic findings. Make contact selection, mode, units and penalty controls discoverable from FEM.
- Offer **Open example** for tension, rigid support and two deformable bodies. Include a tutorial for creating a model with the standard FreeCAD FEM mesher and supported native objects, and verify it against a document with multiple analyses.

**Exit check** — A FreeCAD FEM user can set up and solve a fresh model from the guide. Wrong element order, a stale face selection and conflicting displacements each produce a useful correction before the solver launches.

### 3. Make runs understandable and recoverable

- Present plain-language run status, load progress and convergence details. Retain the raw log and add one-click access to the run directory. Surface failures with specific next actions and keep the last accepted result accessible after a failed or cancelled run.
- Exercise cancellation, missing or incompatible executables, malformed output, overlapping launches, document closure and model edits during a run. Import only results that match the captured model and pass contract validation. Test a new solve after each recoverable failure.
- Agree with the solver session on the job, result and progress formats and compatibility policy. Record what the UI can rely on for capabilities, requested versus actual backend, termination reasons, accepted increments and rejected attempts. Wire up any new increment controls and adaptive progress once solver support is verified. Qualify the fixed-step path against the release cases until then.

**Exit check** — The user can tell whether a run converged, failed or was cancelled, find the relevant diagnostics, and rerun after a correction. Editing the model or closing the document during a run never attaches a result to the wrong model.

### 4. Make results usable after the solve

- Keep FreeCAD’s native displacement and stress views. Add a compact run summary with backend, achieved load, runtime, force balance and support reaction. Show contact force and penetration when contact is active. Label units and distinguish nodal averaged stress from element stress. Expose a convergence/contact history using the data the solver returns and offer CSV export for it.
- Link each accepted result to its solver and run metadata. Restore the latest result from the solver panel after save/reopen, preserve access after reruns, and give the user control of CAD and result mesh visibility. Verify that saving and moving an FCStd document preserves native result viewing and clearly reports any unavailable external logs.

**Exit check** — A user can reopen a solved two-body document, plot displacement or von Mises stress, and find or export the reaction, contact force and penetration. The displayed and exported values match the solver output.

### 5. Qualify and package the release candidate

- Run one clean release-candidate build through CPU and CUDA numerical suites, contract and FreeCAD bridge regressions, and native GUI solve, cancel and save/reopen checks. Record package version, FreeCAD version, hardware and driver. Report benchmark timing against the measured CPU configuration.
- Add a bending refinement study with a reference displacement and a contact mesh/penalty sweep that tracks force balance, response and penetration. Set acceptance criteria before running the studies. Include a supported difficult solve and a controlled nonconvergence case. If adaptive stepping is in scope, require a case that recovers from a rejected step and reaches full load.
- Have someone who did not build the add-on follow the installation guide and complete both a supplied contact example and a fresh model. Fix blockers, retest the package, and synchronize the README, user guide, compatibility matrix and known limitations. Keep local packaging and testing separate from any public distribution decision.

**Exit check** — The same versioned package passes fresh installation, native FEM startup, the example workflows and the supported fresh-model workflow. Numerical evidence and install records are captured for every advertised configuration. Scope any configuration with missing evidence out of the release claims.

## Deferred scope

General curved and large-sliding contact, friction, mixed materials, higher-order elements, native pressure, additional platforms and GPU backends can each be qualified as separate milestones. Production qualification requires application-specific validation beyond this release.

## Start here

1. Start with clean-profile FEM startup and a portable CPU install. In parallel, use current contract fixtures to design the preflight and results summaries.
2. Agree on the solver handoff before either session changes the contract. Write down which features are required for the release candidate and which can follow.
3. Connect the new UI to the agreed solver build, then qualify the exact package against the release checks.
