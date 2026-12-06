# Daily development backlog for MFEM Solid

This is the execution schedule for the [general-purpose solver roadmap](SOLVER_ROADMAP.md). The solver agent owns the queue, including FreeCAD delivery tasks that depend on solver features. The [first-release roadmap](RELEASE_ROADMAP.md) can ship the existing baseline earlier. The queue starts from the working-tree code already in progress.

## Cadence for one ChatGPT Plus account

- Each planned week groups four implementation tasks, with time reserved for finishing carryover, integration checks and evidence. Week numbers are sequencing units. The 42 planned weeks are an initial sizing estimate. Tasks can run back-to-back when subscription usage allows.
- Use one focused local Codex session per task. Provide its ID, the related previous checkpoint and the relevant files or fixtures. Check **Settings → Usage** or CLI `/status` before starting and near the end of a session. Two Codex tabs on the same account draw from the same allowance. Five-hour and weekly limits can both apply, and a long or complex session can use substantially more allowance than a short one. These slots are planning estimates. [OpenAI's Codex limits guide](https://help.openai.com/en/articles/11369540-using-codex-with-your-chatgpt-plan), [OpenAI's usage-window guidance](https://help.openai.com/en/articles/20001516-managing-usage-with-gpt-6-astra-in-work-and-codex).
- Aim for one reviewable change and one focused check per slot. Use the efficient available model for routine work and stronger reasoning for formulation or difficult debugging when allowance permits. If a slot proves too large, split it into ordered suffix tasks such as `W03D2a` for an assembled reference check and `W03D2b` for integration. Keep the parent open until its listed check passes. Run long builds and benchmark suites locally and bring the agent a compact summary or log excerpt.
- At the end of each group, finish the earliest incomplete dependency and run the checks affected by that group's work. Review the diff, run the relevant integration suite and update status. When usage is tight, prioritize local checks and the handoff. This plan assumes included usage only.
- Use the listed order unless an earlier task is blocked. Select an independent small task when possible and preserve its real dependencies. Hardware qualification requires access to the named device. Record missing hardware as a blocker for that claim and continue other work.

## Daily handoff

The local Herdr dispatcher uses `mfem-dev` for routine tasks and leaves `mfem-numerics` available for focused formulation reviews. It assigns the next unchecked task when the current checkbox passes, the developer is idle, and a live Codex account reading shows more than 20% remaining in both the five-hour and weekly windows. If either balance is 20% or lower or the reading is unavailable, it checks again in four minutes. Check `results/herdr-dispatch/state.json` and the dispatcher pane for status. Create `results/herdr-dispatch/pause` to pause new assignments and remove the file to resume. If Herdr or the dispatcher stops, run `python3 scripts/herdr_dispatch.py` from another Herdr pane to resume from saved state. An unchecked dispatched task needs a verified result or a reviewed retry before the dispatcher advances.

On this machine, the dispatcher runs with `--supervisor mfem-supervisor`. When a dispatched task stays unchecked and the developer stops or blocks, it requests one review per dispatch from the named Codex pane, subject to the same usage threshold. Keep the developer, supervisor and dispatcher panes open for automated handoffs. The user crontab starts `mfem-herdr-watchdog.service` at :00 and :30 each hour. The service reads the dispatcher's heartbeat and raises a local desktop notification when a task needs review or the heartbeat goes stale. Check the schedule with `crontab -l` and the check log with `journalctl --user -u mfem-herdr-watchdog.service`. To stop periodic checks, remove the MFEM watchdog entry using `crontab -e`.

Start the next local Codex session with this prompt:

> Read docs/DAILY_DEVELOPMENT_TASKS.md. Take the first unchecked task whose prerequisites are met. Inspect the working tree and preserve in-flight changes. Implement that task, run its listed check, and update the checkbox only when the check passes. Leave the task ID, files changed, check command and outcome, and next task or blocker in a dated checkpoint at the bottom of this file.

Each task ends with its acceptance check after the dash. If a scheduled feature already exists in the working tree, verify it against that check and record the evidence. Prefer narrow diffs and existing fixtures. For numerical checks, record the reference, error norm and tolerance before declaring a pass. Use current regressions whenever the task changes a shared path. Coordinate with the other tab before touching a shared contract or file that is actively being edited.


## Foundation and second-order solids

### Week 01 — Baseline and contract

- [x] **W01D1** Capture the current solver diff and run the smallest existing CPU contact regression — record the exact baseline and any in-flight ownership.
- [x] **W01D2** Write a versioned Tet10 job fixture with region and curved Tri6 face tags — document source-to-contract node ordering.
- [x] **W01D3** Implement reader dispatch and a v1 compatibility adapter — existing P1 jobs retain their result semantics.
- [x] **W01D4** Validate Tet10 connectivity, references and region IDs — bad indices, duplicate local nodes and orphan face tags fail clearly.

### Week 02 — Quadratic reference geometry

- [x] **W02D1** Implement Tet10 basis values and gradients — nodal interpolation, partition of unity and derivative sums pass.
- [x] **W02D2** Implement Tet10 quadrature and isoparametric Jacobians — integrate reference monomials and reject inverted curved geometry.
- [x] **W02D3** Implement Tri6 face orientation and surface quadrature — integrate constant traction over planar and curved fixtures.
- [x] **W02D4** Add per-region material lookup and a linear isotropic constitutive kernel — a two-region affine case gives the expected reactions.

### Week 03 — Assembled Tet10 solver

- [x] **W03D1** Implement Tet10 element residual for linear elasticity — one curved element passes the affine displacement patch.
- [x] **W03D2** Implement assembled Tet10 tangent and constraints — matrix action matches finite differences and midside DOFs are pinned.
- [x] **W03D3** Integrate the assembled path with the CPU CLI — the manufactured curved-mesh solution converges under refinement.
- [x] **W03D4** Implement Tet10 stress sampling and P2 result mapping metadata — constant-stress patch preserves values and node IDs.

### Week 04 — Device Tet10 solver

- [x] **W04D1** Pack Tet10 connectivity and quadrature data for device use — compare device and host geometry on one curved mesh.
- [x] **W04D2** Implement the CUDA linear Tet10 residual — match the assembled reference on the curved fixture.
- [x] **W04D3** Implement the CUDA tangent action and a usable diagonal — match CPU action and constrained DOF behavior.
- [x] **W04D4** Run curved Tet10 CPU/CUDA solve parity and collect stage timings — record numerical tolerances and actual backend.

### Week 05 — FreeCAD Tet10

- [x] **W05D1** Map Gmsh Tet10/Tri6 node ordering in the exporter — round-trip CAD face tags and midside IDs.
- [x] **W05D2** Map Netgen Tet10/Tri6 ordering — the same face restraints select the expected midside nodes.
- [x] **W05D3** Import quadratic result meshes and stress into FreeCAD — a curved result displays and saves/reopens.
- [x] **W05D4** Exercise a native FEM curved Tet10 bending model — record error under refinement and qualify the first P2 workflow.

### Week 06 — Loads and anisotropy

- [x] **W06D1** Implement density and body-force integration — a hanging bar matches total weight and support reaction.
- [x] **W06D2** Implement fixed-direction face traction and spatially constant pressure — closed-surface resultant and curved-face tests pass.
- [x] **W06D3** Implement per-region material axes and orthotropic linear elasticity — rotated coupon stresses match the transformed reference.
- [x] **W06D4** Expose native pressure, body loads and region mapping in FreeCAD — exported job and total loads agree with controls.

### Week 07 — Hex and wedge elements

- [x] **W07D1** Add Hex8 interpolation, geometry and assembled operator — patch and inverted-element checks pass.
- [x] **W07D2** Add the Hex8 device operator — compare residual, tangent and full solve with CPU.
- [x] **W07D3** Add the first quadratic hex family, Hex27, with an assembled operator — compare manufactured convergence against Hex8.
- [x] **W07D4** Add Hex27 device action — compare tangent action, memory and convergence at matched accuracy.

### Week 08 — Hybrid meshes

- [x] **W08D1** Add a linear wedge operator and mixed-mesh DOF fixture — wedge patch and shared-face continuity pass.
- [x] **W08D2** Add a linear pyramid operator and mixed-mesh interface fixture — confirm patch accuracy and reject invalid Jacobians.
- [x] **W08D3** Add supported wedge/pyramid device dispatch or an explicit capability gap — compare a mixed-mesh action with the CPU reference where enabled.
- [x] **W08D4** Wire the qualified hex/hybrid inputs through FreeCAD and publish coverage — headless and GUI run the same supported mixed-mesh model.


## Robust implicit nonlinear analysis

### Week 09 — Steps and state

- [x] **W09D1** Implement load curves and step-local load factors — test a ramp, hold and reversal across a step boundary.
- [x] **W09D2** Introduce trial, commit and rollback state for an increment — rejected trials leave committed state unchanged.
- [x] **W09D3** Persist stable checkpoint IDs and model hashes — restart accepts a matching model and rejects a changed mesh.
- [x] **W09D4** Restore committed state and load history on restart — interrupted and uninterrupted cases agree within tolerance.

### Week 10 — Adaptive solving

- [x] **W10D1** Implement Newton failure classification and cutback — a controlled difficult case retries the same increment at a smaller size.
- [x] **W10D2** Implement accepted-step growth and increment bounds — the recovered case reaches exact final load without exceeding limits.
- [x] **W10D3** Implement force, displacement and energy convergence checks — detect false convergence in one deliberately stalled case.
- [x] **W10D4** Surface accepted and rejected increments in JSON and FreeCAD progress — a rejected attempt cannot advance accepted load.

### Week 11 — Finite strain and linear algebra

- [x] **W11D1** Implement Tet10 finite-strain neo-Hookean residual and tangent on CPU — check objectivity and directional derivatives.
- [x] **W11D2** Port the finite-strain Tet10 residual and tangent to CUDA — compare against CPU at a deformed state.
- [x] **W11D3** Implement follower pressure with a consistent tangent — pressure rotates with its surface and the directional derivative agrees.
- [x] **W11D4** Add GMRES and symmetric-indefinite solver selection with a sparse reference — solve one nonsymmetric and one indefinite fixture.

### Week 12 — Preconditioning

- [x] **W12D1** Prototype a sparse AMG preconditioner for elasticity — compare iterations over a documented mesh refinement series.
- [x] **W12D2** Prototype a GPU-compatible low-order-refined or multigrid path for high-order operators — record iterations, memory and device stages.
- [x] **W12D3** Connect the qualified preconditioner and add solver diagnostics — a difficult solve reports the selected method and residual.
- [x] **W12D4** Qualify large-deflection bending with GPU timings — compare the full load–displacement path and energy with the reference.

### Week 13 — Incompressibility and path following

- [x] **W13D1** Implement an inf-sup-stable displacement–pressure pair and CPU block residual — constant-pressure and mixed patch checks pass.
- [x] **W13D2** Implement the mixed tangent and block preconditioner — a nearly incompressible benchmark avoids volumetric locking.
- [x] **W13D3** Qualify mixed operator/device solve parity — compare pressure, displacement and iteration counts against CPU.
- [x] **W13D4** Implement arc-length predictor/corrector and branch reporting — pass an analytical snap-through limit point.


## Full mechanical contact

### Week 14 — Contact geometry

- [x] **W14D1** Define surface sets, pair controls and per-interface fields in the contract — read an old rigid-plane case and a new multi-pair fixture.
- [x] **W14D2** Implement updated-configuration broad-phase CPU search — candidate sets match brute force on translated and rotated assemblies.
- [x] **W14D3** Implement facet filtering and closest-point projection for linear faces — edge, vertex and normal tests pass.
- [x] **W14D4** Implement curved Tri6 projection and surface quadrature — verify gap and normal against a smooth reference.

### Week 15 — Contact search and dependency choice

- [x] **W15D1** Prototype the pinned Tribol CPU case for nonmatching curved surfaces — record supported formulations, MPI and integration constraints.
- [x] **W15D2** Prototype the Tribol or native GPU candidate path — record device residency, friction/tangent gaps and the integration decision.
- [x] **W15D3** Implement or integrate device broad-phase candidate generation — compare candidate sets and overflow behavior with CPU.
- [x] **W15D4** Implement or integrate device narrow-phase projection — compare curved and linear face gap, normal and surface coordinates.

### Week 16 — Finite sliding normal contact

- [x] **W16D1** Assemble CPU surface-to-surface penalty residual on moving rigid/deformable surfaces — verify action/reaction and opening.
- [x] **W16D2** Extend the CPU residual to two deformable curved surfaces — check sliding across facets and rigid-motion invariance.
- [x] **W16D3** Implement the normal-contact linearization and active-set refresh — tangent passes directional checks away from switching.
- [x] **W16D4** Port normal forces and tangent action to CUDA — compare active set, force and solve on a curved nonmatching case.

### Week 17 — Multiple bodies and self-contact

- [x] **W17D1** Add configurable automatic pairing and pair exclusions — a three-body fixture finds only intended interfaces.
- [x] **W17D2** Implement self-contact adjacency exclusion and normal orientation — a folded surface contacts itself without adjacent-facet artifacts.
- [x] **W17D3** Implement initial gap and interference handling — a press-fit fixture recovers the expected initial contact state.
- [x] **W17D4** Integrate multi-pair and self-contact with cutback/restart — accepted histories match across interruption and rollback.

### Week 18 — Friction

- [x] **W18D1** Implement a tangential history update and local Coulomb stick–slip return map — check stick threshold, sliding and reversal.
- [x] **W18D2** Transport tangential history across surface motion and facet changes — verify objective traction during rigid rotation.
- [x] **W18D3** Add the consistent friction linearization and coupled normal/tangent solve — validate the nonsymmetric tangent and frictional dissipation.
- [x] **W18D4** Port friction evaluation and state updates to CUDA — compare forces, slip and history through opening and reclosure.

### Week 19 — Other contact formulations

- [x] **W19D1** Add rough/no-slip and tied interface constraints — verify tangential constraint and patch transfer on separate meshes.
- [x] **W19D2** Add augmented Lagrangian normal enforcement — verify penetration and force convergence as augmentation proceeds.
- [x] **W19D3** Implement an assembled mortar multiplier reference on nonmatching faces — verify traction patch and global balance.
- [x] **W19D4** Qualify a device path for the chosen mortar operator or document its precise backend boundary — compare residuals and memory.

### Week 20 — Contact workflow and validation

- [x] **W20D1** Expose general-contact named sets, automatic pair suggestions and friction settings in FreeCAD — save/reopen the interface definitions.
- [x] **W20D2** Expose gap, pressure, slip and pair forces over accepted increments — check selected GUI values against output.
- [x] **W20D3** Run Hertz and sliding refinement studies — compare contact pressure, integrated force, penetration and dissipation.
- [x] **W20D4** Run a multi-body self-contact and frictional reversal regression on CPU/CUDA — verify force balance, objective motion and actual stage backends.


## Constitutive models

### Week 21 — Plasticity

- [x] **W21D1** Introduce quadrature-point material state layout with CPU/device serialization — rejected increments cannot mutate accepted state.
- [x] **W21D2** Implement a small-strain J2 return map with isotropic hardening — uniaxial loading/unloading agrees with the reference curve.
- [x] **W21D3** Implement and check its consistent tangent — verify one material-point derivative and a structural iteration history.
- [x] **W21D4** Implement kinematic hardening and cyclic validation — reproduce the prescribed reversal and Bauschinger response.

### Week 22 — Finite-strain plasticity

- [x] **W22D1** Implement finite-strain J2 kinematics and state update — verify superposed rigid motion and isochoric plastic flow.
- [x] **W22D2** Implement the finite-strain plastic tangent on CPU — compare against directional differences and a structural reference.
- [x] **W22D3** Port finite-strain J2 update and tangent action to CUDA — compare state and energy across unloading and restart.
- [x] **W22D4** Qualify a multi-material Tet10, frictional, nonlinear assembly — compare force and energy histories for the first roadmap gate.

### Week 23 — Rubber and time dependence

- [x] **W23D1** Add a Mooney–Rivlin material update and tangent — compare uniaxial and biaxial homogeneous deformation.
- [x] **W23D2** Add a generalized Maxwell viscoelastic update — compare relaxation against the analytical solution.
- [x] **W23D3** Add the first power-law creep model — verify constant-load strain history and time refinement.
- [x] **W23D4** Port or qualify device execution for the three material paths — compare local state and tangent outputs against CPU.

### Week 24 — Material data and damage

- [x] **W24D1** Add tabulated temperature/rate dependence with interpolation rules — check bounds and values at discontinuities and knots.
- [x] **W24D2** Add a characteristic-length regularized damage model — compare dissipated energy across two meshes.
- [x] **W24D3** Add material editing and calibrated parameter import in FreeCAD — round-trip units, axes and fitted properties.
- [x] **W24D4** Qualify temperature/rate and damage GPU paths — run a material-point series and a structural sensitivity case.


## Structural elements, stability and dynamics

### Week 25 — Beams and constraints

- [x] **W25D1** Implement truss and beam reference elements with section axes — pass tension, bending and torsion reference cases.
- [x] **W25D2** Add shear deformation and beam locking checks — slender and thick beam limits agree with references.
- [x] **W25D3** Implement multipoint constraints, rigid links and connectors — verify their reactions and elimination with a small coupled system.
- [x] **W25D4** Qualify a beam/mixed-constraint GPU operator path — compare patch responses and constraints against CPU.

### Week 26 — Shells and composites

- [x] **W26D1** Implement membrane and shell kinematics with thickness and offsets — pass membrane and bending patches.
- [x] **W26D2** Add a shell formulation with shear and membrane locking control — verify a thin-shell benchmark.
- [x] **W26D3** Add laminate stacking and ply stress recovery — compare laminate stiffness and one ply field with a reference.
- [x] **W26D4** Implement shell device actions and FreeCAD section setup — qualify a shell/solid assembly with saved result fields.

### Week 27 — Preload and stability

- [x] **W27D1** Implement joint/bolt preload steps and locked pretension — a bolted contact assembly preserves preload after loading.
- [x] **W27D2** Implement geometric stiffness for eigenvalue buckling — compare the first modes against Euler and a plate reference.
- [x] **W27D3** Implement imperfection seeding and postbuckling continuation — compare the benchmark path with a reference.
- [x] **W27D4** Qualify GPU operators and eigenanalysis coverage for stability — report actual stage backends and match CPU modes.

### Week 28 — Modal and frequency response

- [x] **W28D1** Implement consistent/lumped mass operators and initial modes — analytical frequencies and mass normalization pass.
- [x] **W28D2** Add prestressed modes from a converged checkpoint — compare the frequency shift in a loaded beam.
- [x] **W28D3** Implement harmonic response with damping — check amplitude and phase around resonance.
- [x] **W28D4** Implement response-spectrum combinations and GPU eigensolve or operator path — validate modal participation and report the backend split.

### Week 29 — Implicit dynamics

- [x] **W29D1** Implement Newmark and generalized-alpha time integration — compare free vibration and controlled numerical damping.
- [x] **W29D2** Add initial conditions, Rayleigh damping and time-dependent loads — transient energy and phase match the reference.
- [x] **W29D3** Connect contact and committed material rollback to implicit transient steps — a rebound case conserves the expected energy budget.
- [x] **W29D4** Qualify CPU/CUDA implicit transient convergence and restart — compare time histories and timestamped FreeCAD results.

### Week 30 — Explicit dynamics

- [x] **W30D1** Implement central difference stepping and a lumped-mass device update — a wave propagation case matches travel time.
- [x] **W30D2** Implement stable time-step estimation and controlled mass scaling — report added mass and verify step stability limits.
- [x] **W30D3** Integrate dynamic contact and report kinetic/internal/contact energies — a deformable impact passes momentum and energy checks.
- [x] **W30D4** Qualify explicit impact and prestress transfer on CPU/CUDA — compare refined trajectories and expose energy history in FreeCAD.


## Thermal and selected multiphysics

### Week 31 — Heat transfer

- [x] **W31D1** Implement conduction and heat capacity reference operators — manufactured steady and transient solutions converge.
- [x] **W31D2** Implement flux, convection and radiation face terms — check boundary heat balance and radiation tangent.
- [x] **W31D3** Port thermal operators to GPU — compare curved P2 diffusion and deformed-face boundary terms where supported.
- [x] **W31D4** Add FreeCAD thermal steps and results — a convection example opens and reruns from a saved document.

### Week 32 — Coupled thermomechanics

- [x] **W32D1** Implement thermal expansion and sequential field transfer — validate a heated constrained bar.
- [x] **W32D2** Implement gap/pressure-dependent thermal contact conductance — check interface heat balance during closing and opening.
- [x] **W32D3** Convert frictional dissipation to partitioned interface heat and verify conservation — benchmark a sliding interface.
- [x] **W32D4** Implement coupled thermal/mechanical residual and block tangent — compare fully coupled CPU/GPU histories and energy.

### Week 33 — Additional physics

- [x] **W33D1** Implement a bounded thermo-electric conduction/Joule heating workflow — compare electrical current and generated heat against a reference.
- [x] **W33D2** Implement a first mixed pore-pressure consolidation workflow — verify Terzaghi consolidation and report supported GPU stages.
- [x] **W33D3** Implement a structural-acoustic coupling benchmark — verify the frequency response and interface sign conventions.
- [x] **W33D4** Qualify device/reference paths and FreeCAD or headless setup for each selected coupling — publish the supported combinations.


## Durability, forming and engineering workflows

### Week 34 — Fracture

- [x] **W34D1** Implement cohesive traction–separation with irreversible history — verify work of separation and unloading.
- [x] **W34D2** Implement J-integral or stress-intensity recovery — compare against a reference crack with path/refinement checks.
- [x] **W34D3** Implement one qualified crack-growth method — reproduce a reference crack path and growth criterion.
- [x] **W34D4** Qualify device cohesive/fracture operators and expose crack results — compare energies, crack front or growth metrics across backends.

### Week 35 — Fatigue and forming

- [x] **W35D1** Implement rainflow cycle counting and damage accumulation — compare a known sequence and fatigue-life dataset.
- [x] **W35D2** Implement strain-life evaluation with mean-stress correction — compare against the published coupon reference.
- [x] **W35D3** Implement forming state transfer and springback steps — check conservative remapping and springback under refinement.
- [x] **W35D4** Qualify forming/fatigue script and GUI workflows and close the general structural gate — capture reference histories and backend coverage.

### Week 36 — Adaptivity and optimization

- [x] **W36D1** Implement an error estimator and one supported refinement/coarsening workflow — compare error versus DOFs on a benchmark.
- [x] **W36D2** Implement parameter sweeps and result aggregation — rerun a reproducible model family headless and from FreeCAD.
- [x] **W36D3** Implement sensitivity calculation for a supported procedure — finite-difference checks pass on a small design.
- [x] **W36D4** Implement a first shape or topology optimization workflow — reproduce objective reduction and constraint satisfaction.

### Week 37 — Extensibility and exchange

- [x] **W37D1** Implement a versioned user-material extension interface and test fixture — match a built-in law and expose supported devices.
- [x] **W37D2** Add a custom element/operator extension example — CPU reference and capability reporting pass.
- [x] **W37D3** Implement a documented Abaqus input-deck subset importer — verify element groups, material, loads and explicit unsupported-keyword diagnostics.
- [x] **W37D4** Complete supported mesh/result exchange and batch interoperability — compare native and imported results including metadata.


## GPU scale, usability and release

### Week 38 — HIP qualification

- [ ] **W38D1** Bring up a pinned HIP build with the baseline operator and contact fixtures — capture real device execution and parity.
- [ ] **W38D2** Qualify Tet10 finite-strain and nonlinear materials on HIP — compare residual, state and solve with CPU.
- [ ] **W38D3** Qualify finite-sliding friction and thermal operators on HIP — measure device execution and numerical error.
- [ ] **W38D4** Run the supported HIP feature matrix against independent references — record hardware and scope any missing combination.

### Week 39 — Distributed execution

- [x] **W39D1** Add MPI mesh partitioning, ownership and stable global IDs — compare a two-rank reference operator against one rank.
- [ ] **W39D2** Implement device halo exchange for the distributed structural operator — verify two GPUs produce the same global result.
- [x] **W39D3** Implement distributed contact candidate exchange and pair ownership — cross-partition forces balance without duplicate pairs.
- [ ] **W39D4** Qualify distributed structural/contact/thermal scaling — compare one/two or more GPUs and capture memory and communication.

### Week 40 — FreeCAD release workflow

- [x] **W40D1** Build versioned CPU/CUDA package paths and capability detection — fresh supported FreeCAD finds MFEM and runs the GUI example.
- [x] **W40D2** Implement model preflight with named selections and object-specific errors — exercise a stale face reference and unsupported combination.
- [x] **W40D3** Finish cancellation, retry and last-accepted-result handling — edited/closed documents receive no stale result.
- [x] **W40D4** Verify reopened results, probes, histories, animation and export — saved GPU results match exported values after reopening.

### Week 41 — Packaging and performance

- [ ] **W41D1** Run clean-profile install/update/move tests and native FEM registration without the VTK test workaround — record the supported profile.
- [x] **W41D2** Benchmark structural, frictional contact and thermal cases against a tuned multicore CPU baseline — document wall time, memory and backend stages.
- [ ] **W41D3** Run independent user install/example/fresh-model acceptance — record and prioritize any reproducible blocker.
- [x] **W41D4** Fix the highest-severity acceptance blocker or split remaining defects into ordered tasks — repeat the failing workflow.

### Week 42 — Final qualification

- [x] **W42D1** Freeze the exact release candidate and run analytic and independent-reference suites across the advertised combinations — store test IDs and tolerances.
- [x] **W42D2** Run native GUI and headless end-to-end workflows on each supported OS/device configuration — archive result and install evidence.
- [x] **W42D3** Verify the capability matrix, manuals, tutorials and migrations against the same package — link every advertised feature to a passing case.
- [x] **W42D4** Re-run the final acceptance gates on the candidate after fixes — record the package checksum, supported combinations and completed roadmap gates.


## Post-W42 continuation (candidate plan)

W43–W45 are a proposed, host-executable continuation after the original 42-week estimate. They target the remaining gap between the solver's tested CLI combinations and the FreeCAD workbench's end-to-end workflows. The available qualification host is Linux x86-64, FreeCAD 1.1.4, Gmsh 4.15.2, and one NVIDIA RTX 3060 (SM86, driver 615.78.08). Keep W42D1–W42D4 artifacts and the frozen 0.1.0 package immutable; build new development or candidate packages in separate result directories. These tasks do not complete Roadmap Gate 3 or qualify platforms and devices that are unavailable here.

### Week 43 — FreeCAD nonlinear Tet10 and device controls

- [x] **W43D1** Wire the existing `AnalysisMode` property into a Default/Nonlinear Tet10 selector in `addon/mfem_freecad/gui.py` — a new `tests/check_nonlinear_mode_panel.py` verifies save/reopen persistence and actionable preflight rejection for CUDA or non-Tet10 nonlinear jobs before any process starts.
- [x] **W43D2** Expose the existing adaptive increment bounds, growth, cutbacks and accepted-subincrement history properties in `addon/mfem_freecad/gui.py` — a new `tests/check_nonlinear_controls_panel.py` checks field ranges, document round-trip, exported `job.json` values and clear validation errors for invalid bounds.
- [x] **W43D3** Add `tests/check_packaged_nonlinear_tet10_gui.py` for a CAD-derived Gmsh Tet10 model using the installed Linux CPU package — require convergence, imported native stress/displacement, saved/reopened FCStd and CPU CLI parity for displacement, reactions and accepted history within recorded tolerances.
- [x] **W43D4** Add `tests/check_packaged_tet10_cuda_gui.py` for a FreeCAD-exported linear Tet10 model — run the same saved job through packaged CPU and SM86 CUDA, require actual CUDA Tet10 stages, compare displacement/stress/reactions against the declared tolerances, and verify imported results after FCStd reopen.

### Week 44 — FreeCAD Hex8 and hybrid solid workflows

- [x] **W44D1** Add `tests/check_hex8_freecad_export.py` for FreeCAD Hex8 node ordering, region/material mapping, face restraints and a surface load — compare the exported v2 job with a checked fixture and reject unsupported mixed families with a mesh-specific error.
- [x] **W44D2** Add `tests/check_packaged_hex8_gui.py` and run a saved FreeCAD Hex8 model through the installed CPU and CUDA packages — verify actual CUDA execution, displacement/reaction parity, native result import and FCStd save/reopen on the RTX 3060.
- [x] **W44D3** Extend `tests/check_hybrid_freecad.py` to exercise packaged Wedge6, Pyramid5 and mixed Hex8 workflows — CPU export/solve/result import passes, while CUDA requests for unsupported hybrid combinations fail before process launch with the supported backend named.
- [x] **W44D4** Add `tests/check_freecad_hex_order_preflight.py` for Hex20/Hex27 rejection and supported alternatives — `addon/mfem_freecad/bridge.py` reports the selected mesh and correction, and `docs/CANDIDATE_CAPABILITIES.md` links that behavior to the passing test.

### Week 45 — FreeCAD frictional contact workflows

- [x] **W45D1** Add `tests/check_packaged_contact_setup.py` using the isolated-profile install from `results/w42d2-S8z2jk/run-workflow.sh` — create Tet4 named surfaces and a Coulomb pair through the installed workbench, save/reopen the FCStd and verify face links, coefficients, units and exported pair IDs against an independent fixture.
- [x] **W45D2** Add `tests/check_packaged_freecad_contact_gui.py` and solve the Tet4 Coulomb fixture through the installed FreeCAD workbench on CPU — verify force balance, slip/reversal, CPU CLI parity and accepted result/link/history after save/reopen; retain CUDA named-pair rejection in the bridge because the current FreeCAD exporter does not advertise that combination.
- [x] **W45D3** Extend `tests/check_tet10_freecad_adaptive_contact.py` to run the supported curved named-contact case through the installed CPU workbench — check friction history, cutback/restart and imported results; verify legacy contact and CUDA nonlinear Tet10 fail preflight before launch with specific corrections.
- [x] **W45D4** Freeze a new candidate containing the W43–W45 workbench changes — replay `scripts/test.sh`, the 19 CPU and 11 CUDA candidate cases, and the new installed GUI workflows; checksum the package, install records and support matrix, and keep all external blockers listed below open.

### External blockers (remain deferred)

These are not W43–W45 on-host tasks. Keep their existing checkboxes open and their `deferred.json` reasons intact until the named resource is available and the exact native acceptance passes.

| Existing task | External requirement | Completion evidence required |
| --- | --- | --- |
| W41D1 | A compatible stock FreeCAD/VTK profile that enters FEM without the `KeyError: 'float32'` workaround. | Clean-profile stock FEM startup followed by native MFEM registration, analysis insertion and solver edit checks. |
| W41D3 | An independent tester and a profile that passes W41D1. | Tester who did not build the add-on completes install, supplied examples and a fresh native FEM model through solve and save/reopen. |
| W39D2, W39D4 | At least two distinct supported NVIDIA SM86 devices for MPI and scaling. | Staged multi-rank parity and structural/contact/thermal scaling with device UUIDs, memory and communication evidence. |
| W38D1–W38D4 | A supported AMD gfx1100 host with a compatible ROCm/HIP toolchain; W38D2–W38D4 depend on W38D1. | Native HIP execution and parity for baseline, Tet10/nonlinear materials, friction/contact, thermal and the scoped feature matrix. |

W43–W45 are candidate plans for local integration work; their presence does not accept the deferred items or close Gate 3. Project completion still requires the [solver roadmap completion gates](SOLVER_ROADMAP.md#product-completion-gates), including the compatible profile, independent user and required hardware qualifications above.

## Completion

Use the three completion gates in the [solver roadmap](SOLVER_ROADMAP.md) to confirm the integrated nonlinear, general structural and broad engineering releases. The project is complete when the advertised capability matrix is backed by acceptance results from the exact versioned package. Any failed or unverified required combination becomes a follow-up task and keeps the relevant gate open.

## Checkpoints

Add one dated entry per session with the task ID, files or commit, recorded check, and next action. Link substantial numerical or install evidence from the validation report.

### 2026-11-19 — W01D1

- Baseline was `main` at `5a499a7cb642362ba620337c836b0eb463b7fea1` with an empty staged diff. The ignored run directory `results/w01d1-8F6imo/` contains the exact unstaged patch, status, SHA-256 manifest and source copies, including the modified `solver/main.cpp` and untracked `solver/deformable_contact.hpp`. [Baseline evidence](../results/w01d1-8F6imo/baseline/)
- The original solver pane retains ownership of the in-flight changes. Session `01a1f3b1-be65-75c3-be69-13e6fbe59469` changed only this backlog. The numerics reviewer is preparing W01D2 independently in read-only mode.
- Source verification passed. Built the captured source in isolation with GCC 16.2.1, CMake 4.4.4, Release mode and `MFG_CUDA=OFF`, using the existing CPU MFEM archive with dependency checkout at `a01719101027383954b69af1777dc828bf795d62`. The single-backend contact regression exited `0` and reported CPU execution. [Build log](../results/w01d1-8F6imo/build.log) · [Regression report](../results/w01d1-8F6imo/source/results/deformable-tests/report.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python results/w01d1-8F6imo/source/tests/deformable_contact.py results/w01d1-8F6imo/build/mfem-solid cpu
  ```

- Compression force was `10.027207789601817 N` against the independent uniaxial neo-Hookean reference of `10.027207789602187 N`. The absolute relative force error was `3.68e-14` against a `1e-7` tolerance. The directional tangent relative error was `1.74e-11` against a `1e-6` tolerance. All nine cases met their assertions.
- Existing binary provenance was checked separately. `cmp` confirmed `build-cpu/mfem-solid` was byte-identical to the isolated rebuild, with SHA-256 `c6362b96f916543a09603ec4e9e2c68c55b5953d971b2d1f3d2860fa8e7cda04`.
- Next dependency is W01D2, a versioned Tet10 job fixture with region and curved Tri6 face tags and documented source-to-contract node ordering. Use the numerics reviewer's preparation when available.

### 2026-11-19 — W01D2

- Added [the v2 job fixture](../tests/fixtures/curved_tet10_v2.json) for one curved Tet10 in region `7` with outward Tri6 tag `11`, [fixture notes](TET10_V2_FIXTURE.md), and [a standalone check](../tests/check_curved_tet10_fixture.py). Verified the FreeCAD gather and outward face slot order against the installed FreeCAD test and pinned MFEM source. The original solver pane retains ownership of the in-flight changes.
- `python tests/check_curved_tet10_fixture.py` passed. Exact rational evaluation matched the analytic parent Jacobian at all four corners, fixing its affine entries throughout the parent and giving `det J = 1 mm³`. The oriented face area vector at `(u,v) = (1/4,1/2)` was `(-1/8,-1/4,-1) mm²`, with zero error in every component.
- Next dependency is W01D3, reader dispatch and a v1 compatibility adapter that preserves existing P1 result semantics. Session `01a1f3b1-be65-75c3-be69-13e6fbe59469` stopped after W01D2.

### 2026-11-19 — W01D3

- Added [version dispatch and the v1 adapter](../solver/job_reader.hpp) and wired them into the [CLI and P1 solver](../solver/main.cpp). The adapter preserves Tet4 node order and uses region `1`, the MFEM default attribute. The v2 reader preserves the Tet10 connectivity, region and Tri6 tags. The CLI returns exit `2` for a decoded Tet10 job until a Tet10 solver is available.
- Acceptance passed on an isolated CPU build. Ran the existing mechanics and deformable-contact suites against both the W01D1 executable and the candidate. All 25 v1 result and report files matched with zero differences after excluding `wall_seconds`. [Comparison](../results/w01d3-2TRm05/p1-comparison.log)

  ```bash
  run=results/w01d3-2TRm05
  python "$run/candidate/tests/validate.py" "$run/build/mfem-solid" cpu
  python "$run/candidate/tests/deformable_contact.py" "$run/build/mfem-solid" cpu
  ```

- The [focused reader check](../results/w01d3-2TRm05/reader-check.log) verified v1 normalization, W01D2 v2 fixture decoding and CLI dispatch. `python tests/check_curved_tet10_fixture.py` also passed.
- Next dependency is W01D4, validation of Tet10 connectivity, references and region IDs, including duplicate nodes and orphan face tags.

### 2026-11-19 — W01D4

- The [v2 reader](../solver/job_reader.hpp) now checks Tet10 and Tri6 connectivity sizes, integer node references, duplicate local nodes, and positive region IDs within MFEM's `int` range. Tagged Tri6 faces must match the outward order of a unique Tet10 owner, with cyclic rotations accepted. Prescribed-displacement and load node references are also checked.
- `python tests/check_tet10_validation.py results/w01d4-bD2ibZ/build/mfem-solid` passed all 23 [CLI cases](../results/w01d4-bD2ibZ/tet10-validation.log), including bad indices, duplicate nodes and orphan or interior face tags. `python tests/check_curved_tet10_fixture.py` also passed.
- Both CPU suites passed using an isolated build. All 25 v1 result and report files matched W01D3 exactly after excluding `wall_seconds`. [P1 comparison](../results/w01d4-bD2ibZ/p1-comparison.log)
- Next dependency is W02D1, Tet10 basis values and gradients with nodal interpolation, partition of unity and derivative sums as the acceptance checks.

### 2026-11-19 — W02D1

- Added the [quadratic Tet10 basis](../solver/tet10_basis.hpp) and [standalone check](../tests/check_tet10_basis.cpp). The evaluator returns values and gradients in reference coordinates and uses the MFEM H1 node order verified in W01D2.
- Compared all 100 nodal values against the Kronecker delta. At four interior and boundary sample points, compared the basis sum with one and each gradient sum with zero. Maximum absolute errors were `0`, `0`, and `2.22e-16`, respectively, against a `1e-14` tolerance. The maximum difference from centered derivatives of the quadratic values was `1.82e-14` against a `1e-12` tolerance. `python tests/check_curved_tet10_fixture.py` also passed. [Basis check output](../results/w02d1-mACXiO/basis.log)

  ```bash
  g++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_tet10_basis.cpp -o results/w02d1-mACXiO/check_tet10_basis
  results/w02d1-mACXiO/check_tet10_basis
  ```

- Next dependency is W02D2, Tet10 quadrature and isoparametric Jacobians with reference monomial integration and rejection of inverted curved geometry.

### 2026-11-19 — W02D2

- Added [Tet10 volume quadrature and isoparametric Jacobians](../solver/tet10_geometry.hpp) and wired geometry validation into the [v2 CLI path](../solver/main.cpp). The evaluator uses MFEM's positive-weight degree-five rule and the W02D1 reference gradients. The validator bounds the cubic determinant with Bernstein coefficients and bisects uncertain reference cells. It conservatively rejects geometry whose positivity remains unresolved at the refinement limit.
- The [geometry check](../tests/check_tet10_geometry.cpp) passed. Maximum absolute errors were `2.78e-17` for the 56 analytic monomial integrals, `2.22e-16` for the W01D2 Jacobian entries and `5.55e-17` for the analytic curved volume `5/24 mm³`, each against `1e-14`. A curved element with `det J = (r - 0.24)(r - 0.26)` was positive at every quadrature point and inverted inside the reference tetrahedron. Both the geometry check and the CLI rejected it. [Geometry output](../results/w02d2-EiyXIl/geometry.log) · [CLI output](../results/w02d2-EiyXIl/geometry-cli.log)

  ```bash
  g++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_tet10_geometry.cpp deps/mfem-build-cpu/libmfem.a -o results/w02d2-EiyXIl/check_tet10_geometry
  results/w02d2-EiyXIl/check_tet10_geometry
  ```

- `python tests/check_tet10_validation.py results/w02d2-EiyXIl/build/mfem-solid` passed all 23 CLI cases. Both CPU regression suites passed on the isolated build. All 25 v1 result and report files matched W01D4 apart from `wall_seconds`. [P1 comparison](../results/w02d2-EiyXIl/p1-comparison.log)
- Next dependency is W02D3, Tri6 face orientation and surface quadrature for constant traction on planar and curved fixtures.

### 2026-11-19 — W02D3

- Added the [Tri6 surface evaluator](../solver/tri6_surface.hpp) for oriented corner and midside slots. It computes the signed area vector and integrates a fixed global traction per unit physical area into six consistent nodal forces using MFEM's positive-weight degree-ten triangle rule.
- The [standalone check](../tests/check_tri6_surface.cpp) passed on the planarized face and the curved W01D2 face. Maximum Euclidean error was `1.67e-16 N` for the exact planar nodal forces and resultant (`1e-14 N` tolerance). Curved resultant error was `7.78e-12 N` against traction times an independently integrated area (`1e-10 N` tolerance). Signed area-vector error was `1.13e-16 mm²` (`1e-14 mm²` tolerance), including reversed winding. Cyclic reordering preserved nodal forces within `2.72e-16 N` (`1e-14 N` tolerance). The W01D2 fixture check also passed. [Surface output](../results/w02d3-Dq5DmG/surface.log)

  ```bash
  g++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_tri6_surface.cpp deps/mfem-build-cpu/libmfem.a -o results/w02d3-Dq5DmG/check_tri6_surface
  results/w02d3-Dq5DmG/check_tri6_surface tests/fixtures/curved_tet10_v2.json
  ```

- Next dependency is W02D4, per-region material lookup and a linear isotropic constitutive kernel checked against two-region affine reactions.

### 2026-11-19 — W02D4

- Added [v2 material lookup](../solver/job_reader.hpp) and [small-strain isotropic stress](../solver/linear_isotropic.hpp). A v2 job supplies either `material` for all regions or `region_materials`, an array of objects with `region`, `young_modulus` (MPa) and `poisson_ratio`. Each used region has one material. Missing and duplicate assignments and invalid elastic constants produce errors.
- The [standalone affine check](../tests/check_region_materials.cpp) used two Tet10s sharing a face, with `(E, ν)` values `(1000, 0.25)` and `(1440, 0.2)` and prescribed field `u = (0.01x + 0.02y, 0, 0)`. Compared stress components to closed-form Hooke's law and integrated `σn` using Tri6 quadrature for the face reaction resultants. Maximum component errors were `8.88e-16 MPa` for stress and `5.33e-15 N` for reactions, against `1e-12` in each respective unit. The shared-face reactions canceled exactly. The check also covered homogeneous fallback and material input errors. [Affine results](../results/w02d4-3A2CAv/region-materials.log)

  ```bash
  g++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_region_materials.cpp deps/mfem-build-cpu/libmfem.a -o results/w02d4-3A2CAv/check_region_materials
  results/w02d4-3A2CAv/check_region_materials tests/fixtures/curved_tet10_v2.json
  ```

- All 23 Tet10 CLI validation cases and both v1 CPU regression suites passed on the isolated build. All 25 v1 result and report files matched W02D2 apart from `wall_seconds`. [P1 comparison](../results/w02d4-3A2CAv/p1-comparison.log)
- Next dependency is W03D1, the Tet10 element residual for linear elasticity and its curved affine displacement patch.

### 2026-11-19 — W03D1

- Added the [Tet10 element residual](../solver/tet10_elasticity.hpp). It uses the [existing Jacobian map](../solver/tet10_geometry.hpp), small-strain isotropic stress and degree-five volume quadrature to return all 30 internal nodal force components for a validated element.
- The [curved affine patch](../tests/check_tet10_residual.cpp) passed on the W01D2 fixture. The reference was independent Tri6 integration of the analytic constant-stress boundary traction over all four faces. The maximum absolute nodal force component error was `9.77e-15 N`, the maximum rigid-motion residual component was `1.32e-14 N`, and the affine resultant norm was `1.09e-15 N`, all within `1e-12 N`. [Patch output](../results/w03d1-hEr3qJ/residual.log)

  ```bash
  g++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_tet10_residual.cpp deps/mfem-build-cpu/libmfem.a -o results/w03d1-hEr3qJ/check_tet10_residual
  results/w03d1-hEr3qJ/check_tet10_residual tests/fixtures/curved_tet10_v2.json
  ```

- The Tet10 geometry check, all 23 CLI validation cases and both v1 CPU suites passed. All 25 v1 result and report files matched W02D4 apart from `wall_seconds`. [P1 comparison](../results/w03d1-hEr3qJ/p1-comparison.log)
- Next dependency is W03D2, assembled tangent and constraints with a finite-difference action check and pinned midside DOFs.

### 2026-11-19 — W03D2

- Added the [local Tet10 tangent](../solver/tet10_elasticity.hpp) using the same physical gradients and constitutive law as the residual. The [sparse assembly](../solver/tet10_assembly.hpp) accumulates element contributions at node-major global DOFs. Dirichlet elimination is symmetric and shifts the RHS for nonzero prescribed values.
- The [assembly check](../tests/check_tet10_assembly.cpp) used two curved elements with separate materials and a shared face. The relative L2 difference between matrix action and the centered residual difference was `1.39e-13` (`1e-9` tolerance). Both nonzero midside constraints had exact unit rows and columns and the prescribed RHS entries. The solved midside displacement error was `6.94e-18 mm` (`1e-12 mm` tolerance) and the full displacement max error was `1.37e-15 mm` (`1e-10 mm` tolerance). The W03D1 affine patch also passed. [Assembly output](../results/w03d2-bDAMH6/assembly.log) · [Patch output](../results/w03d2-bDAMH6/residual.log)

  ```bash
  g++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_tet10_assembly.cpp deps/mfem-build-cpu/libmfem.a -o results/w03d2-bDAMH6/check_tet10_assembly
  results/w03d2-bDAMH6/check_tet10_assembly tests/fixtures/curved_tet10_v2.json
  ```

- Next dependency is W03D3, integrating the assembled path with the CPU CLI and checking convergence under curved-mesh refinement.

### 2026-11-19 — W03D3

- Routed v2 Tet10 jobs through the [assembled CPU linear solve](../solver/tet10_cpu_solve.hpp) in the [CLI](../solver/main.cpp). The path accepts nodal loads and prescribed displacements, supports `max_linear`, `relative_tolerance` and `absolute_tolerance`, and returns v2 displacement and reaction output after checking free-DOF equilibrium. `--capabilities` reports `tet10_cpu`. The v2 path rejects CUDA and contact requests.
- The [manufactured CLI check](../tests/check_tet10_cli.py) used the exact quadratic map `(x,y,w) → (x,y,w − xy/4)` and analytic displacement `u = (0.01z³,0,0)` with equivalent nodal loads computed independently from `−div σ`. The displacement L2 errors on `48`, `384` and `3072` elements were `2.67050e-5`, `3.34065e-6` and `4.17658e-7 mm`. Observed orders were `2.9989` and `2.9997` against a minimum of `2.7`. Peak force imbalance was `1.33e-10 N` against `1e-8 N`, and every prescribed displacement matched exactly. [Convergence output](../results/w03d3-CfHi3h/convergence.log)

  ```bash
  python tests/check_tet10_cli.py results/w03d3-CfHi3h/build/mfem-solid results/w03d3-CfHi3h/manufactured
  ```

- The manufactured check also verified failure on unsupported CUDA and contact requests and a one-iteration solve limit. All 23 Tet10 CLI validation cases and the W03D2 assembly check passed. Both v1 CPU suites passed, and all 25 result and report files matched W03D1 apart from `wall_seconds`. [P1 comparison](../results/w03d3-CfHi3h/p1-comparison.log)
- Next dependency is W03D4, Tet10 stress sampling and P2 result mapping metadata checked against a constant-stress patch.

### 2026-11-19 — W03D4

- Added [Tet10 stress output and P2 mapping](../solver/tet10_results.hpp) to the [v2 CPU result](../solver/tet10_cpu_solve.hpp). Stress components use `[xx, yy, zz, xy, xz, yz]` in MPa. Element stresses are volume averages. Nodal stresses sample all ten local nodes and average incident samples by element volume. An unused input node retains its row with a null stress.
- The result reports `element_type`, `element_connectivity` in MFEM H1 Tet10 order and `element_regions` in input element order. Connectivity indexes the original zero-based node rows. `node_ids` aligns with the displacement and stress rows, echoing unique nonnegative integer input IDs or using row indices when IDs are absent.
- `python tests/check_tet10_results.py results/w03d4-oUBrbV/build/mfem-solid` passed. On the permuted W01D2 curved patch, the maximum absolute constant stress error against analytic Hooke's law was `7.37e-14 MPa` (`1e-11 MPa` tolerance). An independently specified linear stress field matched the node samples to `2.13e-14 MPa` and the element mean to `7.11e-15 MPa`. The check preserved reordered connectivity, original displacement rows and sparse node IDs, including an ID above `2^53`. [Stress check output](../results/w03d4-oUBrbV/stress.log)
- The curved refinement check, W03D1 affine residual patch and all 23 Tet10 CLI validation cases passed. All 25 v1 result and report files matched W03D3 apart from `wall_seconds`. [P1 comparison](../results/w03d4-oUBrbV/p1-comparison.log)
- Next dependency is W04D1, packing Tet10 connectivity and quadrature data for device use and comparing host and device geometry.

### 2026-11-20 — W04D1 (CUDA run blocked)

- Added [device-ready Tet10 buffers](../solver/tet10_device_data.hpp) for element connectivity, node coordinates, and the shared MFEM quadrature weights and reference gradients. The packed evaluator computes Jacobian columns and determinant from the same buffers on either backend.
- The [geometry check](../tests/check_tet10_device_data.cpp) ran on the host against both the CPU build and the CUDA-compiled executable. For two curved elements and 14 quadrature points per element, connectivity matched exactly and the maximum absolute errors in Jacobians, determinants and weighted determinants were all `0` against a `1e-13` tolerance. [Host check](../results/w04d1-oxR05P/cpu.log) · [CUDA build running on host](../results/w04d1-oxR05P/cuda-build-host.log)
- The CUDA executable compiled for SM 86. Its CUDA check exited `2` before kernel launch because `cudaGetDeviceCount` returned `cudaErrorNoDevice` with zero visible devices. `/dev/nvidiactl`, `/dev/nvidia0` and `/dev/nvidia-uvm` were absent in the session. W04D1 remains unchecked pending a real CUDA comparison. [Build command](../results/w04d1-oxR05P/build_cuda.sh) · [CUDA runtime output](../results/w04d1-oxR05P/cuda.log)

  ```bash
  results/w04d1-oxR05P/check_cuda tests/fixtures/curved_tet10_v2.json cuda
  ```

- Next dependency is access to a CUDA device for the W04D1 comparison. W04D2 follows the passing comparison.

### 2026-11-20 — W04D1 (CUDA acceptance)

- Reran `results/w04d1-oxR05P/check_cuda tests/fixtures/curved_tet10_v2.json cuda` in the host session with an RTX 3060 and driver `615.78.08`. The executable reported CUDA device and memory execution and passed all 28 quadrature points. Max absolute errors in the Jacobian, determinant and weighted determinant were each zero against a `1e-13` tolerance. [Host CUDA retry](../results/w04d1-oxR05P/cuda-host-retry.log)
- W04D1 is accepted. Next queued task is W04D2, the CUDA linear Tet10 residual against the assembled reference.

### 2026-11-20 — W04D2 (CUDA acceptance)

- Added the [CUDA-capable Tet10 residual](../solver/tet10_device_residual.hpp) and exposed the two Lamé coefficients from the [linear isotropic material](../solver/linear_isotropic.hpp). The operator uses the W04D1 packed quadrature and connectivity to compute unconstrained internal nodal forces, with atomic accumulation at shared nodes.
- The [residual check](../tests/check_tet10_device_residual.cpp) used two curved Tet10 elements with separate materials and compared the kernel against the assembled CPU matrix for two displacement fields and a rigid mode. Both CPU builds passed. The local CUDA attempt reported `cudaErrorNoDevice`. The host RTX 3060 run of the same executable reported `cuda,cpu` device and `host-std,cuda` memory and passed with relative L2 error `3.03436e-16` (tolerance `1e-12`), maximum component error `2.20764e-13 N` and maximum rigid-mode residual `1.21995e-14 N` (each against `1e-10 N`). [CPU output](../results/w04d2-SW5VW2/cpu.log) · [Host CUDA output](../results/w04d2-SW5VW2/cuda-host-validation.log)

  ```bash
  results/w04d2-SW5VW2/check_cuda tests/fixtures/curved_tet10_v2.json cuda
  ```

- Next dependency is W04D3, CUDA tangent action and diagonal checked against CPU action and constrained DOF behavior.

### 2026-11-20 — W04D3 (CUDA run blocked)

- Extended the [Tet10 device operator](../solver/tet10_device_residual.hpp) to use the linear residual as the symmetric tangent action and assemble its exact quadrature diagonal. Essential DOFs and prescribed values are shared with the [assembled CPU path](../solver/tet10_assembly.hpp). MFEM's constrained operator provides unit constrained rows and columns, unit diagonal entries, and RHS elimination for nonzero displacements.
- The [tangent check](../tests/check_tet10_device_tangent.cpp) passed on two curved Tet10s with different materials using both the CPU build and the CUDA build in CPU mode. The largest relative L2 error against assembled CPU action, transpose, diagonals and eliminated RHS was `1.96e-16` (tolerance `1e-12`). All constrained diagonal entries were positive and both prescribed midside DOFs matched exactly. The W03D2 assembly, W04D2 residual, 23 CLI validation cases and curved refinement checks also passed. [Host output](../results/w04d3-v3NE6v/cpu.log)
- The CUDA check compiled for SM 86. Local execution exited `2` before launch because `cudaGetDeviceCount` returned `cudaErrorNoDevice` with zero visible devices. W04D3 remains unchecked pending the exact host CUDA run below. [Executable and fixture checksums](../results/w04d3-v3NE6v/host-check.sha256) · [Local CUDA output](../results/w04d3-v3NE6v/cuda.log)

  ```bash
  results/w04d3-v3NE6v/check_cuda tests/fixtures/curved_tet10_v2.json cuda
  ```

- Next dependency is a passing host CUDA run of this check. W04D4 follows that acceptance.

### 2026-11-20 — W04D3 (CUDA acceptance)

- Verified both recorded SHA-256 checksums. Ran `results/w04d3-v3NE6v/check_cuda tests/fixtures/curved_tet10_v2.json cuda` on the host RTX 3060 with driver `615.78.08`. The executable confirmed CUDA device and memory execution and exited successfully. The maximum relative L2 error against assembled CPU results was `2.338e-16` against a `1e-12` tolerance across tangent, transpose, diagonal and eliminated RHS checks. The diagonal was positive, and both prescribed midside DOFs passed the exact row, diagonal and RHS assertions. [Host CUDA output](../results/w04d3-v3NE6v/cuda-host-validation.log)
- W04D3 is accepted. The dispatcher can start W04D4 for end-to-end curved Tet10 CPU/CUDA solve parity and stage timings.

### 2026-11-20 — W04D4 (CUDA run blocked)

- Wired the [matrix-free Tet10 solve](../solver/tet10_cpu_solve.hpp) into the v2 CLI for native CUDA. Results record the actual operator backend and synchronized wall times for operator setup, constraints, preconditioner, solve, equilibrium and postprocessing. Setup and stress postprocessing run on the CPU.
- The [parity check](../tests/check_tet10_solve_parity.py) uses the same manufactured 384-element curved Tet10 mesh, loads and prescribed displacements on both backends. Acceptance uses maximum absolute errors of `1e-10 mm` in displacement, `1e-8 N` in reactions and `1e-7 MPa` in stress. The force-balance and free-residual L2 limits are both `1e-8 N`, and prescribed DOFs and mapping metadata must match exactly.
- The CUDA-compiled CLI completed the assembled CPU run in 87 iterations with free residual `3.59e-11 N` and all six timing stages reported. The separate matrix-free CPU smoke test matched displacement to `3.64e-15 mm`, reactions to `1.48e-12 N` and stress to `5.49e-11 MPa`. All 23 CLI validation cases and the curved refinement check passed. All 25 v1 results matched W03D4 apart from timing. [Local parity attempt](../results/w04d4-FnJq7G/local-parity.log) · [Matrix-free CPU output](../results/w04d4-FnJq7G/matrix-free-host.log) · [P1 comparison](../results/w04d4-FnJq7G/p1-comparison.log)
- The SM 86 build succeeded. The local CUDA solve exited `2` before device initialization because CUDA reported zero visible devices. W04D4 remains unchecked pending the host parity run and CUDA stage timings. [Executable, check and generated fixture checksums](../results/w04d4-FnJq7G/host-check.sha256) · [Curved CUDA input](../results/w04d4-FnJq7G/parity/cuda.job.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_solve_parity.py results/w04d4-FnJq7G/build-cuda/mfem-solid results/w04d4-FnJq7G/host-parity
  ```

- Next dependency is the passing host CUDA run with both backends and all stage timings recorded. W05D1 follows acceptance.

### 2026-11-20 — W04D4 (CUDA acceptance)

- Verified the five recorded SHA-256 checksums and reran the end-to-end check from the host on an RTX 3060 with driver `615.78.08`. Regenerated CPU and CUDA jobs matched the recorded fixtures byte for byte. Both solves converged in 87 iterations. Maximum CPU/CUDA differences were `3.01e-17 mm` displacement, `4.53e-14 N` reaction and `2.64e-13 MPa` stress against tolerances of `1e-10 mm`, `1e-8 N` and `1e-7 MPa`, respectively. Force imbalance and free residual were below `3.60e-11 N` on both backends. Prescribed DOFs and result mapping passed exact comparisons. [Parity output and all six stage timings](../results/w04d4-FnJq7G/host-parity.log) · [Parity report](../results/w04d4-FnJq7G/host-parity/parity.json)
- The CUDA result reported matrix-free CUDA constraint handling, diagonal preconditioning, linear solve and equilibrium evaluation. Operator setup and postprocessing used CPU. On this 384-element run, the timed linear solve stage was `12.28 ms` assembled CPU and `60.23 ms` matrix-free CUDA. These single small-mesh timings qualify the instrumented stages.
- W04D4 is accepted. The next task is W05D1, mapping Gmsh Tet10/Tri6 ordering in the FreeCAD exporter.

### 2026-11-20 — W05D1

- The [FreeCAD exporter](../addon/mfem_freecad/bridge.py) now emits v2 for native Gmsh Tet10 meshes. The [mapping](../addon/mfem_freecad/gmsh_tet10.py) gathers FreeCAD UNV midsides into MFEM H1 order, normalizes corner orientation with the corresponding midside permutation, and uses outward owner order for Tri6 connectivity. Every exterior facet retains its CAD `FaceN` index as `tag: N` and is checked against the native Tri6 edge-to-midside association. The original FreeCAD IDs are serialized as `node_ids`.
- The [round-trip check](../tests/check_gmsh_tet10_export.py) generated a cylinder with Gmsh 4.15.2, exported it, saved and reopened the FreeCAD document, and matched the re-export exactly. It verified all 194 Tet10s, 140 exterior Tri6s, 3 CAD tags and 417 node IDs, including 148 curved midside IDs. The CPU CLI preserved connectivity, node IDs and all prescribed displacements exactly. Its global force imbalance was `4.52e-9 N` against `1e-6 N`. [Round-trip output](../results/w05d1-4cFcAd/round-trip.log)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/check_gmsh_tet10_export.py results/w04d4-FnJq7G/build-cpu/mfem-solid results/w05d1-4cFcAd/round-trip
  ```

- Existing first-order FreeCAD face export, workflow, native constraints and contact-face checks passed. The v2 export handles prescribed displacements. Quadratic face loads and contact produce explicit errors at export.
- Next dependency is W05D2, Netgen Tet10/Tri6 ordering and midside selection for the same CAD face restraints.

### 2026-11-20 — W05D2

- Enabled v2 Tet10 export for the current FreeCAD Netgen mesh object in the [bridge](../addon/mfem_freecad/bridge.py). FreeCAD's `NetgenTools` converts raw Tet10 and Tri6 connectivity to SMESH order before the exporter reads it. Both meshers therefore use the [same verified SMESH-to-MFEM mapping](../addon/mfem_freecad/gmsh_tet10.py), including outward face orientation and edge-to-midside checks.
- The [shared round-trip check](../tests/check_gmsh_tet10_export.py) ran the same cylinder and CAD restraints with Netgen `v6.2.2601` and Gmsh `4.15.2`. Netgen exported 46 Tet10s, 52 Tri6s and 127 node IDs, including 58 curved midsides. The fixed and displaced CAD faces each selected exactly the expected 16 midside IDs for Netgen and 40 for Gmsh. Both jobs re-exported identically after document reopen and preserved prescribed displacements exactly through the CPU solve. Euclidean global force imbalances were `4.43e-9 N` and `4.47e-9 N`, respectively, against `1e-6 N`. The Netgen fixture uses `OptimizeVolume` with gluing disabled for the single CAD solid. [Netgen output](../results/w05d2-SlDPIU/netgen-round-trip.log) · [Gmsh output](../results/w05d2-SlDPIU/gmsh-round-trip.log)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/check_gmsh_tet10_export.py results/w04d4-FnJq7G/build-cpu/mfem-solid results/w05d2-SlDPIU/netgen netgen
  ```

- The four existing first-order FreeCAD export, workflow, constraint and contact checks passed. Next dependency is W05D3, importing quadratic result meshes and stress into FreeCAD.

### 2026-11-20 — W05D3

- The [result importer](../addon/mfem_freecad/bridge.py) now validates v2 Tet10 node IDs, connectivity and six nodal stress components before creating FreeCAD result objects. The native result mesh copies the source Tet10 volumes and Tri6 facets. The [solver panel](../addon/mfem_freecad/gui.py) checks the current v2 export for mesh or CAD tag changes before importing.
- The [round-trip check](../tests/check_tet10_freecad_result.py) used the solved W05D2 curved Netgen cylinder. It passed in headless FreeCAD and through the live GUI solver completion path. Before and after reopening, all 127 node IDs, 46 Tet10 volumes and 52 Tri6 faces matched the source exactly. Maximum absolute displacement and stress component errors against the CPU result were `0 mm` and `0 MPa`, against `1e-12` in each unit. The live GUI displayed von Mises stress on the deformed mesh. After reopening, the test reapplied the native stress and deformation displays and captured the viewport. [GUI report](../results/w05d3-PvQSj0/gui/report.json) · [Reopened document](../results/w05d3-PvQSj0/gui/QuadraticResult.FCStd) · [Reopened stress view](../results/w05d3-PvQSj0/gui/stress-reopened.png)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/check_tet10_freecad_result.py results/w05d2-SlDPIU/netgen/CurvedNetgenTet10.FCStd results/w05d2-SlDPIU/netgen/result.json results/w05d3-PvQSj0/headless
  ```

- The live FreeCAD check called the same script's `main` via `runpy.run_path`, using the same document and result and `results/w05d3-PvQSj0/gui` as output. Both runs rejected malformed node IDs, connectivity and stress before creating objects. The four first-order FreeCAD checks also passed. Next dependency is W05D4, native curved Tet10 bending and mesh refinement.

### 2026-11-20 — W05D4

- The [native bending check](../tests/check_tet10_freecad_bending.py) used a FreeCAD cylinder of radius `1 mm` and length `3 mm`, curved Gmsh Tet10 meshes, a native fixed face, and native displacement constraints imposing tip translation and axial rotation by node ID. With `E = 1000 MPa`, `ν = 0` and curvature `κ = 0.01 mm⁻¹`, the exact traction-free pure bending field is `u = (κz²/2, 0, −κxz)`. The reference tip moment is `EκπR⁴/4 = 7.85398163 N·mm`.
- At target sizes `0.9`, `0.6` and `0.4 mm` (87, 267 and 905 Tet10s), the Euclidean displacement RMS over non-end nodes decreased from `1.96e-5` to `5.40e-6` to `1.13e-6 mm`. Relative tip moment error decreased from `1.96e-4` to `8.75e-5` to `1.95e-5`. The finest errors met the `1e-5 mm` displacement and `5e-3` relative moment tolerances. Global force imbalance was below `3.1e-10 N` in both series against `1e-6 N`. [Refinement report](../results/w05d4-BCxOa7/series/report.json) · [GUI refinement report](../results/w05d4-BCxOa7/gui-series/report.json)
- Qualified the CPU workflow for this displacement-driven, small-strain P2 bending case. The native FreeCAD GUI imported stress and displacement for the finest mesh and displayed von Mises stress after saving and reopening the model. [Finest FreeCAD result](../results/w05d4-BCxOa7/gui-series/level-3/CurvedTet10Bending.FCStd) · [Reopened stress view](../results/w05d4-BCxOa7/gui-series/level-3/stress-reopened.png)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/check_tet10_freecad_bending.py results/w04d4-FnJq7G/build-cpu/mfem-solid results/w05d4-BCxOa7/series
  ```

- Next dependency is W06D1, density and body-force integration checked against a hanging bar's weight and support reaction.

### 2026-11-20 — W06D1

- The v2 reader accepts optional `density_kg_per_m3` in the homogeneous or per-region material. A job with `body_acceleration_mm_per_s2` supplies a constant, three-component acceleration and requires density for every used region. The [Tet10 volume integration](../solver/tet10_body_force.hpp) uses the reference geometry Jacobian and degree-five quadrature to add consistent forces to the nodal loads. Results with acceleration report the body contribution separately as `body_force_N` and include it in `applied_force_N`.
- The [hanging-bar check](../tests/check_tet10_body_force.py) used two 50 mm layers with densities `7800` and `2700 kg/m³` and a `100 mm²` cross-section. The analytic weight was `0.515025 N`. Maximum Euclidean body-force, applied-force or support-reaction error was `9.53e-14 N` against `1e-9 N`. Maximum nodal displacement error against the exact piecewise-quadratic axial solution was `9.59e-16 mm` against `1e-10 mm`. The homogeneous-density case with a three-axis acceleration and an added nodal load passed, as did missing-density and malformed-input checks. [Hanging-bar report](../results/w06d1-JDF9i9/hanging-bar/report.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_body_force.py results/w06d1-JDF9i9/build-cpu/mfem-solid results/w06d1-JDF9i9/hanging-bar
  ```

- The CUDA build also passed the hanging-bar check in CPU mode. All 23 Tet10 CLI validation cases, the stress mapping check and curved refinement passed. All 25 v1 result and report files matched W04D4 apart from timing. Next dependency is W06D2, fixed-direction face traction and spatially constant pressure.

### 2026-11-20 — W06D2

- V2 `surface_loads` entries specify an integer exterior face `tag` and either a global three-component `traction_MPa` or scalar `pressure_MPa`. Loads add across entries. The [Tri6 integration](../solver/tri6_surface.hpp) computes consistent nodal forces on the reference geometry. Positive pressure is inward and negative pressure represents suction. The [Tet10 load path](../solver/tet10_surface_load.hpp) reports `surface_force_N` separately and includes it in `applied_force_N`.
- The [closed and curved surface check](../tests/check_tet10_surface_load.py) applied `2 MPa` to all four faces of the curved W01D2 Tet10. The maximum Euclidean resultant or support error against zero was `7.21e-13 N` against `1e-9 N`. The analytic hydrostatic displacement and stress checks differed by at most `1.70e-14 mm` and `2.31e-11 MPa`, against `1e-11 mm` and `1e-8 MPa`. Single curved-face pressure nodal forces matched exact barycentric integrals within `5.55e-17 N`. The combined fixed-direction traction and pressure case matched the independent reference-area and oriented-normal integrals within `7.78e-12 N` against `1e-9 N`. [Surface-load report](../results/w06d2-eje6RG/surface/report.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_surface_load.py results/w06d2-eje6RG/build-cpu/mfem-solid results/w06d2-eje6RG/surface
  ```

- Both builds passed the new check in CPU mode. Existing Tri6 orientation, hanging-bar, Tet10 CLI validation and curved refinement checks passed. All 25 v1 result and report files matched W06D1 apart from timing. Next dependency is W06D3, per-region material axes and orthotropic elasticity checked on a rotated coupon.

### 2026-11-20 — W06D3

- V2 material entries can select `model: "orthotropic"` with `young_moduli` in MPa ordered 1, 2, 3 and `poisson_ratios` and `shear_moduli` ordered 12, 13, 23. The shear moduli are in MPa. Poisson ratio ij gives the negative transverse strain along j per unit axial strain along i under uniaxial stress. The optional `axes` contains three right-handed orthonormal material directions in global coordinates, one per row. Omitted axes align with the global basis. The [constitutive kernel](../solver/linear_elastic.hpp) checks compliance stability and rotates stiffness into global coordinates once per material. The assembled and matrix-free operators and stress recovery share that law.
- The [coupon check](../tests/check_tet10_orthotropic.py) solved aligned and rotated Tet10s in separate regions with a force-driven midside node on each. Against the transformed compliance reference, maximum displacement error was `9.54e-18 mm` against `1e-11 mm`. Maximum element and nodal stress errors were `4.88e-15 MPa` and `2.66e-14 MPa` against `1e-8 MPa`. Force imbalance was `3.21e-15 N` against `1e-9 N`. The check also rejected left-handed or nonorthogonal axes, unstable normal compliance and negative shear modulus. [Coupon report](../results/w06d3-CsVA50/coupon/report.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_orthotropic.py results/w06d3-CsVA50/build-cpu/mfem-solid results/w06d3-CsVA50/coupon
  ```

- Both builds passed the coupon in CPU mode. The CPU matrix-free operator passed the same reference, and mixed isotropic/orthotropic CPU matrix-free parity with the assembled solve was within `2.85e-14 MPa` for stress and `4.00e-15 N` for reaction components. The isotropic region and tangent checks, hanging bar, curved pressure and traction, Tet10 validation, stress mapping and curved refinement all passed. All 25 v1 result and report files matched W06D2 apart from timing. [Matrix-free check](../results/w06d3-CsVA50/matrix-free.log)
- The physical CUDA check exited 2 with `CUDA requested but no usable CUDA device/driver was found`. Run the compiled coupon job below on a CUDA host. Next dependency is W06D4, exposing native pressure, body loads and region mapping in FreeCAD. [Device log](../results/w06d3-CsVA50/cuda-device.log)

  ```bash
  results/w06d3-CsVA50/build-cuda/mfem-solid results/w06d3-CsVA50/coupon-cuda.job.json results/w06d3-CsVA50/coupon-cuda.result.json
  ```

### 2026-11-20 — W06D4

- The [FreeCAD exporter](../addon/mfem_freecad/bridge.py) and [native control mapping](../addon/mfem_freecad/tet10_controls.py) export constant native pressure on exterior CAD face tags, whole-mesh native self-weight and isotropic material cards with density. Pressure honors the native Reversed flag. Solid references assign Tet10 regions, and one unreferenced material can cover the remaining volumes. The [solver panel](../addon/mfem_freecad/gui.py) checks the new fields for edits before importing results.
- The [native acceptance check](../tests/check_tet10_freecad_controls.py) exported 418 Gmsh Tet10s in two solid regions. After saving and reopening the FreeCAD document, the job matched exactly. CAD face areas and pressures gave a reference surface resultant of `(0.004, 0, 0) N`. CAD solid volumes, material densities and prescribed acceleration gave a body resultant of `(0, 0.000102, -0.000136) N`. Measured Euclidean errors in surface, body, combined and support resultants were at most `1.05e-13 N` against a `1e-9 N` tolerance. Overlapping or missing material assignments, missing density, missing pressure faces and custom pressure amplitudes were rejected. [Acceptance report](../results/w06d4-FAAdyH/controls/report.json)

  ```bash
  PATH="/home/meysam/.local/opt/gmsh-4.15.2-Linux64/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/check_tet10_freecad_controls.py results/w06d3-CsVA50/build-cpu/mfem-solid results/w06d4-FAAdyH/controls
  ```

- The existing Gmsh and Netgen Tet10 round trips and the first-order FreeCAD face export, workflow, native constraints and contact checks passed. Next dependency is W07D1, Hex8 interpolation, geometry and the assembled operator.

### 2026-11-20 — W07D1

- The [Hex8 kernel](../solver/hex8.hpp) uses trilinear interpolation on `[0,1]^3` in MFEM cube vertex order `000, 100, 110, 010, 001, 101, 111, 011` and assembles with the `2×2×2` Gauss rule. The triquadratic determinant is bounded by tensor-product Bernstein coefficients with midpoint subdivision to certify a positive Jacobian throughout the cube. The [v2 reader](../solver/job_reader.hpp) accepts all-Hex8 jobs, and the [CPU solve](../solver/tet10_cpu_solve.hpp) supports nodal loads, prescribed displacements, region materials, and displacement and reaction results with node IDs and connectivity. Hex8 device requests return a CPU-only diagnostic.
- The [basis check](../tests/check_hex8_basis.cpp) gave a maximum interpolation, partition, gradient sum or unit-Jacobian error of `1.11e-16` against `1e-14`. The [CPU CLI patch](../tests/check_hex8_cli.py) used two elements sharing the warped face `x = 1 + yz/5`, with exact displacement `u = (0.01x, 0, 0) mm` and support resultant `(-10, 0, 0) N`. Maximum nodal Euclidean displacement error was `1.38e-17 mm` against `1e-11 mm`. The support resultant, individual reaction components and free-row residual were within `3.84e-15 N` against `1e-9 N`. Reversed, collapsed and folded elements were rejected. The folded element has positive determinants at the corners, the sample grid and all eight Gauss points. [Patch report](../results/w07d1-xGSMqo/hex8/report.json)

  ```bash
  c++ -std=c++17 -O2 -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_hex8_basis.cpp deps/mfem-build-cpu/libmfem.a -o results/w07d1-xGSMqo/check_hex8_basis
  results/w07d1-xGSMqo/check_hex8_basis
  PYTHONDONTWRITEBYTECODE=1 python tests/check_hex8_cli.py results/w07d1-xGSMqo/build-cpu/mfem-solid results/w07d1-xGSMqo/hex8
  ```

- The CPU and CUDA builds passed the Hex8 check in CPU mode. Tet10 CLI validation, curved refinement, stress recovery, body force, surface load and orthotropic coupon checks passed. All 25 v1 result and report files matched W06D3 apart from timing. Next dependency is W07D2, the Hex8 device operator and CPU parity.

### 2026-11-20 — W07D2 (CUDA run blocked)

- The [matrix-free operator](../solver/tet10_device_residual.hpp) and [packed quadrature data](../solver/tet10_device_data.hpp) now specialize for eight-node Hex8 and ten-node Tet10. Hex8 uses the same geometry validation and quadrature rule as assembled CPU. The Hex8 CUDA solve uses the matrix-free action and Jacobi diagonal with the existing constraint elimination. The CLI reports Hex8 CUDA build capability and the actual solve backend.
- The [parity check](../tests/check_hex8_device_parity.py) used two Hex8s with a warped shared face and nonzero prescribed displacement. It covered different isotropic materials and a mixed isotropic/rotated orthotropic assignment. Both builds passed in CPU mode. Against assembled CPU, the maximum relative L2 error across residual, tangent action, diagonal, constrained action and eliminated RHS was `2.93e-16` against `1e-12`. Maximum displacement component difference was `3.18e-15 mm` against `1e-10 mm`. Reaction error, force balance and free residual were within `6.62e-13 N` against `1e-8 N`. The assembled Hex8 patch and Tet10 packed geometry, residual, tangent, validation and refinement checks also passed. [CPU parity log](../results/w07d2-PZagsQ/cpu-parity.log)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_hex8_device_parity.py results/w07d2-PZagsQ/build-cpu/mfem-solid results/w07d2-PZagsQ/check_cpu results/w07d2-PZagsQ/cpu-parity cpu
  ```

- The CLI and operator check compiled for SM 86. The local operator check exited `2` before launch with `cudaErrorNoDevice` and zero visible devices. The direct CLI probe also exited `2` with `CUDA requested but no usable CUDA device/driver was found`. W07D2 remains unchecked pending the exact host CUDA run below. The check runs the operator comparisons and full CLI solve on both fixtures and verifies that the CLI used `cuda_matrix_free`. [Local operator log](../results/w07d2-PZagsQ/cuda-local.log) · [Local CLI log](../results/w07d2-PZagsQ/cuda-cli-local.log) · [Binary and fixture checksums](../results/w07d2-PZagsQ/host-check.sha256)

  ```bash
  sha256sum --check results/w07d2-PZagsQ/host-check.sha256
  PYTHONDONTWRITEBYTECODE=1 python tests/check_hex8_device_parity.py results/w07d2-PZagsQ/build-cuda/mfem-solid results/w07d2-PZagsQ/check_cuda results/w07d2-PZagsQ/cuda-host cuda
  ```

- Next dependency is a passing CUDA host run. W07D3 follows that acceptance.

### 2026-11-20 — W07D2 (CUDA acceptance)

- Verified all seven recorded SHA-256 checksums. Ran the checkpoint's Hex8 operator and CLI parity check on the host RTX 3060 with driver `615.78.08`. Both regenerated CPU fixtures matched the recorded jobs byte for byte. The isotropic and mixed isotropic/rotated orthotropic cases passed. The executable reported CUDA device and memory use, and the CLI reported `cuda_matrix_free` for both cases.
- The largest relative L2 error across the residual, tangent, diagonal, constrained action and eliminated RHS was `3.62e-16` against `1e-12`. Maximum CPU/CUDA displacement and reaction differences were `2.93e-15 mm` and `5.62e-13 N` against `1e-10 mm` and `1e-8 N`. Peak CUDA force imbalance and free residual were `1.09e-13 N` and `5.35e-13 N`, both below `1e-8 N`. Prescribed displacements and result mappings passed exact comparisons. [Host CUDA log](../results/w07d2-PZagsQ/cuda-host-parity.log) · [JSON report](../results/w07d2-PZagsQ/cuda-host/report.json)
- W07D2 is accepted. The next queued task is W07D3, the assembled Hex27 CPU operator and convergence check.

### 2026-11-20 — W07D3

- The [Hex27 kernel](../solver/hex27.hpp) uses tensor-product quadratic Lagrange interpolation on `[0,1]^3` in MFEM H1 order. The slots are eight corners, twelve edge midpoints, six face centers and the cell center. The assembled CPU operator uses `4×4×4` Gauss quadrature and certifies the quintic tensor-product Jacobian determinant across the parent cube with Bernstein subdivision. The v2 reader accepts all-Hex27 jobs with region materials, nodal loads and prescribed displacements. Results preserve node IDs, connectivity and regions. Hex27 device requests report that the assembled CPU backend is required.
- The [basis check](../tests/check_hex27_basis.cpp) matched MFEM values and gradients within `4.44e-16` against `1e-14`. The [manufactured convergence check](../tests/check_hex27_convergence.py) solved `u = (0.01x³, 0, 0) mm` on a unit cube with analytically derived forcing and mesh grading `x = r + r(1-r)/5`. On `2³, 4³, 8³` elements, volume RMS displacement errors were `6.70e-4, 1.68e-4, 4.22e-5 mm` for Hex8 and `3.13e-5, 4.28e-6, 5.46e-7 mm` for Hex27. Observed orders were `1.993, 1.997` and `2.872, 2.970`, within the respective acceptance ranges `[1.7, 2.3]` and `[2.7, 3.3]`. The largest reaction error against `(30, 0, 0) N` was `2.22e-12 N` against `1e-8 N`. The CLI rejected a folded Hex27 whose sampled Jacobians were positive at every Gauss point and on the validation grid. [Convergence report](../results/w07d3-HGJNjc/convergence/report.json)

  ```bash
  c++ -std=c++17 -O2 -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_hex27_basis.cpp deps/mfem-build-cpu/libmfem.a -o results/w07d3-HGJNjc/check_hex27_basis
  results/w07d3-HGJNjc/check_hex27_basis
  PYTHONDONTWRITEBYTECODE=1 python tests/check_hex27_convergence.py results/w07d3-HGJNjc/build-cpu/mfem-solid results/w07d3-HGJNjc/convergence
  ```

- Both builds passed the convergence check using the assembled CPU backend. The Hex8 patch, Hex8 CPU matrix-free parity, Tet10 CLI validation and Tet10 curved refinement passed. Next dependency is W07D4, Hex27 device action, memory and convergence at matched accuracy.

### 2026-11-20 — W07D4 (CUDA run blocked)

- The [device operator](../solver/tet10_device_residual.hpp) now specializes for Hex27 with the [same reference gradients, quadrature and geometry validation](../solver/tet10_device_data.hpp) as the assembled path. Hex27 uses the shared matrix-free tangent, residual and Jacobi diagonal with the existing constraint handling.
- The [parity check](../tests/check_hex27_device_parity.py) passed on the CPU build and CUDA build in CPU mode. Across all three Hex27 refinements, maximum relative L2 tangent error was `4.24e-16` against `1e-12`. Maximum displacement component and reaction differences were `2.78e-17 mm` and `9.37e-14 N` against `1e-10 mm` and `1e-8 N`. The Hex27 matrix-free convergence orders `2.872, 2.970` matched assembled CPU. The assembled convergence, Hex8 patch and parity, Tet10 CLI validation and orthotropic coupon checks also passed. [CPU parity report](../results/w07d4-nlGUpb/cpu-parity/report.json)
- At a shared target of `5e-5 mm` RMS, the coarsest passing Hex27 mesh used 375 DOFs and had `3.13e-5 mm` error. Hex8 used 2,187 DOFs and had `4.22e-5 mm` error. Hex27 used 531,772 assembled CSR bytes and 45,976 packed bytes. Hex8 used 1,696,252 assembled CSR bytes and 43,672 packed bytes. These counts compare persistent operator arrays and exclude solver workspace, host copies of device arrays, and allocator overhead.
- The SM 86 CLI and operator check compiled. The local operator check exited `2` before launch with `cudaErrorNoDevice` and zero visible devices. The direct local CLI probe also exited `2` with `CUDA requested but no usable CUDA device/driver was found`. W07D4 remains unchecked pending the host commands below. The check verifies CUDA matrix-free execution and compares tangent action, storage and convergence using the six generated jobs listed in the manifest. [Device log](../results/w07d4-nlGUpb/cuda-local.log) · [Executable and fixture checksums](../results/w07d4-nlGUpb/host-check.sha256)

  ```bash
  sha256sum --check results/w07d4-nlGUpb/host-check.sha256
  PYTHONDONTWRITEBYTECODE=1 python tests/check_hex27_device_parity.py results/w07d4-nlGUpb/build-cuda/mfem-solid results/w07d4-nlGUpb/check_cuda results/w07d4-nlGUpb/cuda-host cuda
  ```

- Next dependency is a passing CUDA host run. W08D1 follows that acceptance.

### 2026-11-20 — W07D4 (CUDA acceptance)

- Verified all 15 recorded SHA-256 checksums and ran the checkpoint parity command on an RTX 3060 with driver `615.78.08`. All six regenerated CPU fixtures matched the recorded inputs byte for byte. Both matched-accuracy CLI cases reported `cuda_matrix_free`. Across the Hex27 refinements, the largest CPU/CUDA tangent error was `4.26e-16` relative L2 against `1e-12`. Maximum displacement and reaction differences were `2.35e-17 mm` and `7.81e-14 N`, within `1e-10 mm` and `1e-8 N`. Hex27 CUDA convergence orders were `2.872` and `2.970`, matching assembled CPU to the shown precision.
- At the `5e-5 mm` RMS target, Hex27 met the criterion with 375 DOFs and 45,976 packed operator bytes. Hex8 met it with 2,187 DOFs and 43,672 packed bytes. The assembled CSR counts were 531,772 and 1,696,252 bytes, respectively. Counts cover persistent operator arrays only. [CUDA parity log](../results/w07d4-nlGUpb/cuda-host-parity.log) · [Convergence and storage report](../results/w07d4-nlGUpb/cuda-host/report.json)
- W07D4 is accepted. W08D1, the linear wedge operator and mixed-mesh DOF fixture, is next.

### 2026-11-20 — W08D1

- The [Wedge6 kernel](../solver/wedge6.hpp) uses linear triangle and segment factors in MFEM prism order with degree-five prism quadrature. Geometry validation checks the exact quadratic determinant minimum along each vertical reference edge, which bounds the determinant throughout the prism. The [assembled operator](../solver/tet10_assembly.hpp) dispatches by element type and shares global DOFs through node rows. The v2 reader accepts standalone Wedge6 and conforming Hex8/Wedge6 jobs on assembled CPU. Mixed results retain per-element types, regions, connectivity and the original node IDs.
- The [mixed fixture](../tests/fixtures/mixed_hex8_wedge6_v2.json) joins a 1,000 MPa Hex8 to a 2,000 MPa Wedge6 on a four-node quadrilateral. The projected exterior traction supplies `10 N` through the wedge. The exact axial strains are `0.01` and `0.005`, with continuous displacement on the interface. The [acceptance check](../tests/check_wedge6_cli.py) measured maximum nodal Euclidean displacement errors of `4.29e-17 mm` for the mixed patch and `8.68e-19 mm` for the standalone wedge against `1e-11 mm`. The mixed support resultant matched `(-10, 0, 0) N` within `1.13e-14 N` against `1e-9 N`. Both cells shared the same four unconstrained interface node rows and the interpolated displacement jump was zero. Reversing element list order passed. An inverted wedge and a wedge with positive endpoint determinants and an interior fold were rejected. [Acceptance report](../results/w08d1-ZTnHpJ/wedge/report.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_wedge6_cli.py results/w08d1-ZTnHpJ/build-cpu/mfem-solid results/w08d1-ZTnHpJ/wedge
  ```

- Both builds passed the wedge acceptance check in CPU mode. Hex8 patch, Hex27 convergence, Tet10 validation and curved refinement passed. All 25 v1 result and report files matched W07D1 apart from timing. Next dependency is W08D2, the linear pyramid operator and mixed interface fixture.

### 2026-11-20 — W08D2

- The [Pyramid5 kernel](../solver/pyramid5.hpp) uses MFEM vertex order and rational shape functions evaluated in collapsed coordinates with `3×3×3` Gauss quadrature. The pyramid-coordinate determinant is bilinear in the two base coordinates, so the four corner checks bound it throughout the reference pyramid. The assembled v2 path supports standalone Pyramid5 and linear mixtures of Hex8, Wedge6 and Pyramid5 with shared node rows. Wedge, pyramid and mixed jobs require the assembled CPU backend.
- The [mixed fixture](../tests/fixtures/mixed_hex8_pyramid5_v2.json) uses a 1,000 MPa Hex8 and a 2,000 MPa Pyramid5 joined on four unconstrained node rows. The applied `10 N` gives exact axial strains `0.01` and `0.005`. The [acceptance check](../tests/check_pyramid5_cli.py) measured maximum nodal Euclidean displacement error of `6.94e-18 mm` against `1e-11 mm`. The support resultant matched `(-10, 0, 0) N` within `5.34e-15 N` against `1e-9 N`. The standalone warped-base affine patch passed with `1.07e-18 mm` maximum displacement error. Reversed, collapsed and folded pyramids were rejected, including a fold with a positive center determinant and negative corner determinants. [Acceptance report](../results/w08d2-wGEsRx/pyramid/report.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_pyramid5_cli.py results/w08d2-wGEsRx/build-cpu/mfem-solid results/w08d2-wGEsRx/pyramid
  ```

- Both builds passed the pyramid check in CPU mode. The wedge and Hex8 patches, Hex27 convergence, Tet10 validation and curved refinement passed. All 25 v1 result and report files matched W08D1 apart from timing. Next dependency is W08D3, wedge and pyramid device dispatch or an explicit capability gap with mixed-mesh parity where supported.

### 2026-11-20 — W08D3

- The [CLI capability report](../solver/main.cpp) explicitly advertises assembled CPU support for Wedge6, Pyramid5 and mixed linear solids with `wedge6_cpu`, `pyramid5_cpu` and `mixed_linear_cpu`. The corresponding `*_cuda_compiled` flags are false on both builds. They use the same policy that rejects these CUDA requests before hardware detection. Tet10, Hex8 and Hex27 keep their existing CUDA build flags. [CUDA build capabilities](../results/w08d3-wCzVaJ/cuda-check/capabilities.json)
- The [acceptance check](../tests/check_hybrid_capabilities.py) passed on the CPU and CUDA builds. Both returned status `failed` with exit code `2` and the assembled-CPU diagnostic for standalone Wedge6, standalone Pyramid5, mixed Hex8/Wedge6 and mixed Hex8/Pyramid5 CUDA requests. The accepted CPU mixed patches matched their analytic references within `4.29e-17 mm` maximum nodal displacement error and `1.13e-14 N` support resultant error against `1e-11 mm` and `1e-9 N`, respectively. The two builds produced byte-identical CPU patch reports and rejection reports. The explicit capability gap makes these mixed jobs assembled-CPU-only. All 23 Tet10 CLI validation cases passed. [CPU check](../results/w08d3-wCzVaJ/cpu-check.log) · [CUDA build check](../results/w08d3-wCzVaJ/cuda-check.log)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_hybrid_capabilities.py results/w08d3-wCzVaJ/build-cpu/mfem-solid results/w08d3-wCzVaJ/cpu-check cpu
  PYTHONDONTWRITEBYTECODE=1 python tests/check_hybrid_capabilities.py results/w08d3-wCzVaJ/build-cuda/mfem-solid results/w08d3-wCzVaJ/cuda-check cuda
  ```

- Next dependency is W08D4, wiring qualified hex and hybrid inputs through FreeCAD with headless and GUI coverage.

### 2026-11-20 — W08D4

- The [FreeCAD bridge](../addon/mfem_freecad/bridge.py) exports Hex8, Wedge6 and Pyramid5 volumes, including conforming mixtures. The [mesh conversion](../addon/mfem_freecad/hybrid_mesh.py) normalizes orientation and distributes native forces to selected exterior Tri3 and Quad4 faces. The bridge uses native solid material assignments and supports fixed and prescribed displacements. The [solver panel](../addon/mfem_freecad/gui.py) imports native displacement results and verifies node IDs, element types and connectivity against the source mesh. Hybrid pressure, self-weight and contact remain outside this coverage.
- FreeCAD coverage is assembled CPU for Wedge6, Pyramid5 and mixtures. Homogeneous Hex8 can request the qualified solver's CUDA backend. Hex27 remains CLI-only on FreeCAD 1.1.4, whose native `FemMesh.addVolume` rejects 27 nodes. The tested FCStd/UNV round trip renumbered sparse wedge mesh IDs and preserved the wedge topology. The same native serializer dropped the Pyramid5 cell and left its apex orphaned. Pyramid5 qualification covers in-memory meshes. [Native persistence probe](../results/w08d4-Qfapan/native-persistence.log)
- The [acceptance check](../tests/check_hybrid_freecad.py) ran the same saved Hex8/Wedge6 FCStd headlessly and via the live solver panel, and built the same Hex8/Pyramid5 fixture in memory for both paths. For each model the exported jobs, displacement vectors, reactions and result mappings matched exactly between paths. Both transferred the expected `10 N` across the interface. Maximum nodal Euclidean displacement error was `1.21e-16 mm` against `1e-11 mm`. Maximum support resultant error was `2.34e-14 N` against `1e-9 N`. The panel imported and displayed both displacement results. [Headless log](../results/w08d4-Qfapan/headless-verified.log) · [Wedge panel log](../results/w08d4-Qfapan/gui-verified/wedge6/panel.log) · [Pyramid panel log](../results/w08d4-Qfapan/gui-verified/pyramid5/panel.log)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/check_hybrid_freecad.py results/w08d3-wCzVaJ/build-cpu/mfem-solid results/w08d4-Qfapan/headless-verified
  ```

  The live FreeCAD check loaded the same script with `runpy.run_path` and called `gui(kind, executable, reference, output)` for `wedge6` and `pyramid5`, using the same CPU executable, the matching subdirectory of `headless-verified` and the matching subdirectory of `gui-verified`.

- Existing first-order FreeCAD face export, workflow, native constraints and contact passed. Tet10 Gmsh and Netgen round trips, result import and native load and material checks also passed. Next dependency is W09D1, load curves and step-local load factors.

### 2026-11-20 — W09D1

- The nonlinear schema v1 Tet4 solver accepts optional top-level `load_steps`. Each entry has a positive integer `increments` and a piecewise-linear `curve` of `[fraction, factor]` pairs. Fractions increase from 0 to 1. The first factor is zero and each succeeding step starts at the preceding end factor. The [schedule](../solver/load_steps.hpp) samples each curve at uniform local increment endpoints, with at most 10,000 increments total. The factor scales nodal forces and prescribed displacements. The [solve loop](../solver/main.cpp) carries displacement across the boundary and evaluates final forces, reactions and the tangent check at the final factor. Explicit schedules take precedence over `solver.steps` and add `load_step`, `increment`, `step_fraction` and `load_factor` to progress and history. Schema v2 reports an unsupported-feature error for `load_steps`.
- The [acceptance check](../tests/check_load_steps.py) ramped from zero to 1, held across the step boundary and reversed to `-0.5`. It compared the converged Jacobian at all eight increments to the analytic unit-block response with 25 N reference axial force and 0.02 mm reference transverse displacement. Maximum Jacobian error was `1.16e-11` against `1e-10`. At reversal the applied force was exactly `-12.5 N`, the support resultant error against `+12.5 N` was `2.27e-13 N` against `1e-7 N`, and maximum nodal Euclidean displacement error was `3.01e-16 mm` against `1e-10 mm`. The final tangent check and malformed-curve rejection cases passed. [Acceptance report](../results/w09d1-Igqjdk/steps/report.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_load_steps.py results/w09d1-Igqjdk/build-cpu/mfem-solid results/w09d1-Igqjdk/steps
  ```

- Both builds passed the check in CPU mode. All 25 v1 regression results and reports matched W08D2 apart from timing. Tet10 validation and Hex27/Hex8 convergence passed. Next dependency is W09D2, trial, commit and rollback state for an increment.

### 2026-11-20 — W09D2

- The nonlinear Tet4 [increment state](../solver/increment_state.hpp) owns the committed displacement, load factor and accepted increment count. The [solve loop](../solver/main.cpp) applies prescriptions and Newton updates to a working copy, with separate line-search candidates. Convergence, contact diagnostics and the cancellation check precede commit. On failure the working copy is restored and the operator recomputes its cached geometry and stress from the committed displacement. Result history is appended after commit, and iteration progress continues to stream during an attempt.
- The [state check](../tests/check_increment_state.cpp) verified bitwise equality of the committed displacement and cache after rejection at the initial state, after an accepted increment, and after a simulated cancellation. The accepted count and factor were exactly unchanged. A subsequent attempt started from the accepted displacement. The [CLI check](../tests/check_increment_rejection.py) forced an inverted prescribed increment and a Newton iteration-limit failure after successful increments. Both returned exit status `2` and failure-only JSON. The Newton fixture reached an updated line-search candidate before rejecting the unconverged increment. [State log](../results/w09d2-7Gku4x/state.log) · [CLI rejection log](../results/w09d2-7Gku4x/rejections.log)

  ```bash
  c++ -std=c++17 -O2 -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_increment_state.cpp deps/mfem-build-cpu/libmfem.a -o results/w09d2-7Gku4x/check_increment_state
  results/w09d2-7Gku4x/check_increment_state
  PYTHONDONTWRITEBYTECODE=1 python tests/check_increment_rejection.py results/w09d2-7Gku4x/build-cpu/mfem-solid results/w09d2-7Gku4x/rejections
  ```

- Both builds passed the CLI rejection and W09D1 load-curve checks in CPU mode. All 25 v1 regression results and reports matched W09D1 apart from timing. Next dependency is W09D3, stable checkpoint IDs and model hashes.

### 2026-11-20 — W09D3

- Nonlinear Tet4 solves can opt into checkpoint metadata with `mfem-solid job.json result.json --checkpoint latest.json`. The [checkpoint writer](../solver/checkpoint.hpp) syncs a temporary file and atomically replaces the checkpoint after each committed increment. The file records format version, mesh hash, model hash, accepted increment and load factor. The ID combines the model hash and accepted increment. Hashes use MFEM's 128-bit hasher over compact, key-ordered JSON. The mesh hash covers ordered nodes and connectivity. The full model hash excludes backend selection and the optional tangent diagnostic. `mfem-solid --check-restart job.json latest.json` validates compatibility and returns `status: compatible`. Restoration of displacement and history belongs to W09D4.
- The [acceptance check](../tests/check_checkpoint_identity.py) accepted the original, reformatted and alternate-backend jobs. Repeated solves and both builds produced byte-identical checkpoint files in CPU mode, and the CUDA build validated the checkpoint from the CPU build. Validation rejected changed coordinates and connectivity as mesh mismatches, changed material and schedule as model mismatches, and a changed checkpoint factor and malformed JSON as invalid metadata. An inverted second increment left the checkpoint at the first accepted increment with factor `0.5`. The CLI also rejected aliased checkpoint/output paths. [Acceptance log](../results/w09d3-wM9W7o/checkpoint.log) · [Cross-build validation](../results/w09d3-wM9W7o/cross-build-validation.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_checkpoint_identity.py results/w09d3-wM9W7o/build-cpu/mfem-solid results/w09d3-wM9W7o/checkpoint
  ```

- Load-curve, increment rejection and Tet10 CLI validation checks passed. All 25 v1 regression results and reports matched W09D2 apart from timing. Next dependency is W09D4, restoring committed displacement and load history.

### 2026-11-20 — W09D4

- Nonlinear Tet4 checkpoint format 2 saves committed node-major displacement and accepted iteration history alongside the W09D3 identity fields. The [restart path](../solver/main.cpp) validates identity, schedule, displacement and history, restores the [committed state](../solver/increment_state.hpp), rebuilds operator caches and resumes at the next increment. The source stays read-only unless it is explicitly selected as the checkpoint destination. W09D3 metadata-only files still pass `--check-restart` and receive a diagnostic when used to restore.
- The [restart check](../tests/check_checkpoint_restart.py) sent SIGTERM after entering the second step of a 100-increment ramp, hold and reversal. Both builds, run in CPU mode, retained seven committed increments and resumed at increment eight. The resumed and uninterrupted histories matched exactly and their final checkpoint files were byte-identical. Maximum displacement, reaction and element stress differences were zero against tolerances of `1e-11 mm`, `1e-8 N` and `1e-7 MPa`. Restart from a completed checkpoint reproduced the result without another increment. Truncated displacement and incomplete history were rejected. [Restart report](../results/w09d4-PEqP90/restart/report.json) · [W09D3 checkpoint validation](../results/w09d4-PEqP90/prior-v1-validation.json)

  ```bash
  mfem-solid job.json result.json --restart interrupted.chk.json --checkpoint latest.chk.json
  PYTHONDONTWRITEBYTECODE=1 python tests/check_checkpoint_restart.py results/w09d4-PEqP90/build-cpu/mfem-solid results/w09d4-PEqP90/restart
  ```

- Checkpoint identity, increment rejection, load curves and Tet10 CLI validation passed. All 25 v1 regression results and reports matched W09D3 apart from timing. Next dependency is W10D1, Newton failure classification and increment cutback.

### 2026-11-20 — W10D1

- The nonlinear Tet4 path classifies prescribed geometry failure, nonfinite residual, linear solve failure, line-search failure and Newton iteration-limit failure. Optional `solver.max_cutbacks` sets a per-nominal-increment retry budget and defaults to zero. The [cutback loop](../solver/newton_cutback.hpp) rolls back a failed attempt, halves its remaining load-fraction interval and evaluates the original step curve at the retry fraction. After midpoint convergence it attempts the original endpoint from that working state. Result history and checkpoints advance only when the nominal endpoint converges. Cancellation and contact diagnostics retain their existing terminal behavior.
- The [acceptance check](../tests/check_newton_cutback.py) used a Tet4 block with a two-iteration Newton limit. The fixed attempt failed at local fraction `1`. With one cutback, the same increment retried at `0.5` with the curve factor `0.4`, then converged at the original factor `1`. Maximum nodal Euclidean displacement error was `6.02e-9 mm` against `1e-7 mm`. The support reaction matched `-25 N` within `5.87e-6 N` against `1e-4 N`. The completed checkpoint restored the same result. An impossible inverted endpoint exhausted its retry and left the previous checkpoint at increment 1 with zero displacement and factor. [Acceptance report](../results/w10d1-CsTWkE/cutback/report.json) · [Retry log](../results/w10d1-CsTWkE/cutback/adaptive.log)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_newton_cutback.py results/w10d1-CsTWkE/build-cpu/mfem-solid results/w10d1-CsTWkE/cutback
  ```

- Both builds passed the cutback check in CPU mode. Rollback, load curves, increment rejection, restart and Tet10 CLI validation passed. All 25 v1 regression results and reports matched W09D4 apart from timing. Next dependency is W10D2, accepted-step growth and increment bounds.

### 2026-11-20 — W10D2

- Optional `solver.adaptive` takes `min_increment`, `max_increment` and `growth_factor`. Sizes are step-local fractions and satisfy `0 < min_increment <= max_increment <= 1`, with growth of at least one. The [bounded solver](../solver/newton_cutback.hpp) caps the first proposal, grows the next proposal from a converged subincrement, and uses the W10D1 cutback budget on Newton failure. It adjusts the proposal to leave a feasible remainder and lands exactly on the nominal endpoint. History and checkpoints continue to commit at nominal endpoints. The W10D1 path remains available when `solver.adaptive` is omitted.
- The [acceptance check](../tests/check_adaptive_increment_bounds.py) used bounds `[0.05, 0.9]` and growth factor `1.2`. The failed `0.9` trial cut back to `0.45`. The recovered increment used spans `0.45, 0.50, 0.05` and reached factor `1` with exactly `25 N` applied. Maximum nodal Euclidean displacement error was `6.01e-13 mm` against `1e-7 mm`. The support reaction error was `5.86e-10 N` against `1e-4 N`. Infeasible bounds and a failure at the minimum were rejected, and the latter kept the prior committed checkpoint. [Acceptance report](../results/w10d2-rEYGEP/bounds/report.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_adaptive_increment_bounds.py results/w10d2-rEYGEP/build-cpu/mfem-solid results/w10d2-rEYGEP/bounds
  ```

- Both builds passed the acceptance check in CPU mode with identical reports. W10D1 cutback, restart, load curves and Tet10 CLI validation passed. All 25 v1 regression files matched W10D1 apart from timing. Next dependency is W10D3, force, displacement and energy convergence checks.

### 2026-11-20 — W10D3

- Optional `solver.convergence` enables `displacement_tolerance_mm` and `energy_tolerance_N_mm` in nonlinear Tet4 jobs. The [Newton loop](../solver/main.cpp) uses the existing force residual tolerance and, after it passes, solves for the current free-DOF correction. An increment also needs the correction L2 norm and absolute residual work `|r · Δu|` below their respective tolerances. A failed correction gate at the Newton iteration limit can use the existing cutback path. Omitting the object keeps the existing force-only stopping rule.
- The [acceptance check](../tests/check_nonlinear_convergence.py) used a soft Tet4 block where force-only stopping left a `0.105 mm` error. With one allowed Newton update, the force residual was `2.40e-6 N` against `1e-3 N`, yet the remaining correction was `9.95e-3 mm` and residual work was `2.26e-8 N·mm`, above `1e-8 mm` and `1e-10 N·mm`. Both correction gates rejected the stalled case independently and kept the prior checkpoint. With enough Newton iterations, the same model passed all three gates and matched analytic displacement within `4.23e-11 mm` and support reaction within `3.85e-14 N`. [Acceptance report](../results/w10d3-mvbKmh/convergence/report.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_nonlinear_convergence.py results/w10d3-mvbKmh/build-cpu/mfem-solid results/w10d3-mvbKmh/convergence
  ```

- Both builds passed in CPU mode with identical reports. Cutback, increment bounds, restart and Tet10 CLI validation passed. All 25 v1 regression files matched W10D2 apart from timing. Next dependency is W10D4, accepted and rejected increment progress in JSON and FreeCAD.

### 2026-11-20 — W10D4

- The nonlinear Tet4 [CLI](../solver/main.cpp) streams `increment_accepted` after nominal commit and any requested checkpoint write. It streams `increment_rejected` when a trial fails, including failed retries. Both records give the trial factor and fraction plus the committed increment count and load factor. Rejections add a reason and message. Result and checkpoint schemas retain their existing fields. The [FreeCAD panel](../addon/mfem_freecad/gui.py) uses accepted events to update progress and the accepted load label. A rejection adds a readable diagnostic while leaving the bar and accepted factor unchanged. Iteration-only solver binaries retain the previous progress fallback.
- The [acceptance check](../tests/check_increment_progress.py) used a recovered cutback and an exhausted inversion. The CLI rejection records and on-disk checkpoints agreed at the last committed value in both runs. In live FreeCAD, each rejection left the bar at `50%` and the accepted load factor at `0.1`. The recovered run moved to `100%` with accepted factor `1` only after a commit event. The terminal failure stayed at `50%`. The GUI test supplied the CLI-only cutback settings through its fixture harness and ran the actual solver process and panel parser. [Recovery observations](../results/w10d4-E732CB/gui/recovered/observed.json) · [Terminal rejection observations](../results/w10d4-E732CB/gui/rejected/observed.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_increment_progress.py results/w10d4-E732CB/build-cpu/mfem-solid results/w10d4-E732CB/cli
  ```

  The live FreeCAD check loaded that script with `runpy.run_path` with the repository's `tests` and `addon` directories on the Python path, then called `gui(executable, output)` with the same CPU executable and `results/w10d4-E732CB/gui`.

- Both builds passed in CPU mode and emitted identical event records. Restart, increment rejection, convergence, adaptive bounds and Tet10 validation passed. The saved Hex8/Wedge6 model still ran in the live panel. All 25 v1 regression files matched W10D3 apart from timing. Next dependency is W11D1, finite-strain neo-Hookean Tet10 residual and tangent on CPU.

### 2026-11-20 — W11D1

- The [Tet10 CPU operator](../solver/tet10_neo_hookean.hpp) evaluates the compressible neo-Hookean first Piola stress `P = μF + (λ log det F − μ)F⁻ᵀ` and its analytic consistent tangent. It integrates over the reference geometry, validates both reference and deformed Tet10 maps, and assembles nodal internal force and optional sparse tangent using isotropic region coefficients. The interface evaluates the operator at a supplied displacement for use by a nonlinear solve.
- The [acceptance check](../tests/check_tet10_neo_hookean.cpp) compared the curved element's `1.23` stretch against analytic Piola traction integrated over its boundary. Maximum force component error was `1.78e-14 N`. The two-element rigid motion residual L2 norm was `2.74e-13 N`, both within `1e-10 N`. Under a superposed rotation of the deformed state, residual and tangent covariance errors were `9.81e-16` and `5.77e-16` relative L2 against `1e-12`. The centered directional derivative error decreased from `1.37e-7` at `1e-4 mm` to `2.16e-11` at `1e-6 mm`, within the fine-step tolerance `1e-8`. The tangent at zero displacement agreed with the small-strain assembly within `1.76e-16` relative L2. An inverted deformation was rejected. [Acceptance log](../results/w11d1-8YXHY5/check.log)

  ```bash
  c++ -std=c++17 -O2 -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_tet10_neo_hookean.cpp deps/mfem-build-cpu/libmfem.a -o results/w11d1-8YXHY5/check_tet10_neo_hookean
  results/w11d1-8YXHY5/check_tet10_neo_hookean tests/fixtures/curved_tet10_v2.json
  ```

- The existing curved Tet10 linear residual and assembly checks passed. Next dependency is W11D2, porting the finite-strain Tet10 operator to CUDA and comparing it against the deformed CPU reference.

### 2026-11-20 — W11D2 (CUDA validation pending)

- The [Tet10 device operator](../solver/tet10_neo_hookean_device.hpp) computes neo-Hookean internal force and its matrix-free tangent action at a supplied displacement. It reuses the packed Tet10 geometry and quadrature and shares the CPU reference and deformed geometry validation. Each element uses its region's isotropic coefficients.
- The [parity check](../tests/check_tet10_neo_hookean_device.cpp) extends the W01D2 curved fixture to two elements with distinct materials sharing a curved face. At the non-affine deformed state, the CPU build and the CUDA build in CPU mode each agreed with the assembled CPU reference to `1.66176e-16` relative L2 for internal force and `2.75593e-16` for tangent action, within `1e-12` for each. Both rejected an inverted deformation. The W11D1 CPU objectivity and derivative check also passed after sharing the geometry validation. [CPU build](../results/w11d2-gh0Ktr/check-cpu.log), [CUDA build in CPU mode](../results/w11d2-gh0Ktr/cuda-build-cpu-mode.log), [W11D1 rerun](../results/w11d2-gh0Ktr/check-w11d1.log)
- W11D2 remains unchecked. The built CUDA check (`sm_86`) exited with status 2 before launching a kernel. The CUDA runtime reported `cudaErrorNoDevice (no CUDA-capable device is detected), visible devices=0`. The next dependency is running this exact binary and fixture on the CUDA host and verifying both errors against `1e-12`. [Local CUDA log](../results/w11d2-gh0Ktr/cuda-local.log), [Binary, fixture and source checksums](../results/w11d2-gh0Ktr/host-check.sha256)

  ```bash
  results/w11d2-gh0Ktr/check_cuda tests/fixtures/curved_tet10_v2.json cuda
  ```

### 2026-11-20 — W11D2 (CUDA acceptance)

- Verified all five recorded SHA-256 checksums and ran the exact check on the host RTX 3060 with driver `615.78.08`. The check reported CUDA device and memory execution and passed on the curved two-material Tet10 fixture. Relative L2 errors against the assembled CPU reference were `2.24e-16` for the residual and `3.03e-16` for tangent action, both within `1e-12`. The inverted deformation was rejected. [Host CUDA output](../results/w11d2-gh0Ktr/cuda-host-validation.log)
- W11D2 is accepted. The next queued task is W11D3, follower pressure and its consistent tangent.

### 2026-11-20 — W11D3

- The [Tet10 follower pressure operator](../solver/tet10_follower_pressure.hpp) assembles external nodal force and an optional sparse tangent for a tagged face set at the supplied displacement and pressure in MPa. Positive pressure is inward. It uses the current oriented area and differentiates both surface tangents in the [Tri6 geometry](../solver/tri6_surface.hpp). The nonlinear equilibrium caller subtracts both external contributions from the internal force and tangent. The existing CLI pressure path still evaluates its loads on the reference surface.
- The [acceptance check](../tests/check_tet10_follower_pressure.cpp) applied `2 MPa` to the curved W01D2 face, including a duplicate cyclic listing. Zero-displacement force agreed with the existing reference-geometry load to `2.77e-17` relative L2. After rotating the non-affine deformed surface by 90 degrees and translating it, the nodal loads agreed with the rotated reference to `8.72e-17` relative L2. Both errors were within `1e-12`. The tangent action agreed with a centered directional difference at `1e-5 mm` to `2.75e-12` relative L2 against `1e-9`. The tested action differed from its transpose by `1.03922` relative L2, exceeding the `1e-2` check threshold for this single-face load. [Acceptance log](../results/w11d3-Fa681i/check_tet10_follower_pressure.log)

  ```bash
  c++ -std=c++17 -O2 -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_tet10_follower_pressure.cpp deps/mfem-build-cpu/libmfem.a -o results/w11d3-Fa681i/check_tet10_follower_pressure
  results/w11d3-Fa681i/check_tet10_follower_pressure tests/fixtures/curved_tet10_v2.json
  ```

- The existing Tri6 orientation and traction check and W11D1 CPU objectivity and derivative check also passed. Next dependency is W11D4, selecting solvers for nonsymmetric and symmetric-indefinite tangents. [Tri6 log](../results/w11d3-Fa681i/check_tri6_surface.log), [W11D1 log](../results/w11d3-Fa681i/check_tet10_neo_hookean.log)

### 2026-11-20 — W11D4

- The nonlinear Tet4 CLI accepts `solver.linear_method` with `cg` for SPD tangents, `minres` for symmetric-indefinite tangents, or `gmres` for nonsymmetric tangents. The caller selects the method. CG with Jacobi remains the default. MINRES and GMRES run unpreconditioned and must satisfy the true Newton correction residual tolerance. [Solver selection](../solver/linear_solver.hpp), [Newton correction](../solver/main.cpp)
- The [acceptance check](../tests/check_linear_solver.cpp) solved two four-DOF sparse fixtures against Eigen SparseLU, a test-only reference. GMRES solved the nonsymmetric system in four iterations with relative L2 solution error `1.46e-16` and true relative L2 residual `2.43e-16`. MINRES solved the symmetric-indefinite system, which includes a zero-diagonal block with eigenvalues `-2` and `2`, in four iterations with errors `2.43e-16` and `3.95e-16`, respectively. Both measures were within `1e-12`. [Acceptance log](../results/w11d4-rLiWDw/check.log)

  ```bash
  c++ -std=c++17 -O2 -Isolver -isystem /usr/include/eigen3 -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_linear_solver.cpp deps/mfem-build-cpu/libmfem.a -o results/w11d4-rLiWDw/check_linear_solver
  results/w11d4-rLiWDw/check_linear_solver
  ```

- A fresh CPU CLI build passed the eight-increment ramp, hold and reversal case with all three methods. GMRES and MINRES differed from default CG by at most `5.38e-17 mm` and `2.43e-17 mm` in nodal displacement, within `1e-10 mm`. The default result matched W10D4 apart from timing, and an invalid method string failed with the allowed values. The CLI accepted/rejected increment and nonlinear convergence regressions passed. Next dependency is W12D1, a sparse AMG prototype and iteration counts under refinement. [CLI method log](../results/w11d4-rLiWDw/cli-methods.log), [Increment log](../results/w11d4-rLiWDw/progress.log), [Convergence log](../results/w11d4-rLiWDw/convergence.log)

### 2026-11-20 — W12D1

- The [CPU sparse AMG prototype](../solver/sparse_amg.hpp) accepts a finalized SPD elasticity matrix with interleaved XYZ DOFs. It aggregates nodes by stiffness coupling, smooths the three translational modes with damped Jacobi, and builds sparse Galerkin coarse matrices. Each V-cycle pairs forward and backward Gauss–Seidel sweeps and uses Cholesky at 96 DOFs or fewer. A level with insufficient coarsening uses symmetric smoothing. The prototype is exercised through the MFEM solver interface.
- The [refinement check](../tests/check_sparse_amg.cpp) uses Q1 hexahedra on a `2 × 1 × 1 mm` elastic block clamped at `x = 0`, with `E = 1000 MPa` and `ν = 0.3`. Each axis doubles its cell count per refinement. The RHS is the constrained stiffness applied to the nodal displacement `(0.001xy, 0.003x², -0.002xz)` in mm, which gives an exact discrete reference. Both CG variants stop at the same true relative force residual of `1e-8`. The maximum relative displacement error across all eight solves was `2.36e-9` against `1e-6`. [Iteration and error log](../results/w12d1-HnZrTD/check.log)

  | Cells along x × y × z | DOFs including constraints | AMG levels | Jacobi CG iterations | AMG CG iterations |
  | --- | ---: | ---: | ---: | ---: |
  | 4 × 2 × 2 | 135 | 2 | 46 | 20 |
  | 8 × 4 × 4 | 675 | 3 | 105 | 26 |
  | 16 × 8 × 8 | 4,131 | 3 | 202 | 39 |
  | 32 × 16 × 16 | 28,611 | 4 | 396 | 51 |

  ```bash
  c++ -std=c++17 -O2 -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_sparse_amg.cpp deps/mfem-build-cpu/libmfem.a -o results/w12d1-HnZrTD/check_sparse_amg
  results/w12d1-HnZrTD/check_sparse_amg
  ```

- Next dependency is W12D2, a GPU-compatible low-order-refined or multigrid prototype for high-order operators.

### 2026-11-20 — W12D2 (CUDA validation pending)

- The [Hex27 LOR prototype](../solver/hex27_lor.hpp) assembles eight Hex8 children per parent from the existing Hex27 nodal coordinates, materials and DOFs. It eliminates the prescribed rows and columns in the low-order matrix. Outer PCG uses the existing matrix-free Hex27 operator. The preconditioner applies a fixed five-term Chebyshev approximate inverse through MFEM's device CSR kernel, with a row-sum spectral bound from the assembled low-order matrix.
- The [check](../tests/check_hex27_lor.cpp) used the three W07D4 curved Hex27 manufactured jobs, with `2³`, `4³` and `8³` elements. Both builds passed in CPU mode. Both methods met the same true relative force residual tolerance of `1e-8`. Their largest relative L2 displacement difference was `1.22e-8` against `1e-6`, and each preserved the prescribed components within `1e-12 mm`. [CPU check](../results/w12d2-oN15IJ/check-cpu.log), [CUDA build in CPU mode](../results/w12d2-oN15IJ/cuda-build-cpu-mode.log)

  | Hex27 DOFs | Jacobi PCG iterations | LOR PCG iterations | High-order packed bytes | Jacobi diagonal bytes | LOR CSR and vector bytes |
  | ---: | ---: | ---: | ---: | ---: | ---: |
  | 375 | 18 | 20 | 45,976 | 6,000 | 121,196 |
  | 2,187 | 36 | 33 | 67,416 | 34,992 | 1,152,332 |
  | 14,739 | 69 | 56 | 223,384 | 235,824 | 9,821,012 |

- Memory values count buffer contents and exclude common Krylov and constraint buffers, allocator overhead and duplicate host/device copies. The check records stage backend and wall time for host packing and assembly, constraints and upload, preconditioner setup and warmup, both PCG solves with residual checks, and solution readback. On the largest CPU case, LOR assembly took `0.093 s`, and the measured PCG stages took `1.51 s` with Jacobi and `1.30 s` with LOR. CUDA execution stages synchronize before the timer is read.
- W12D2 remains unchecked. The exact `sm_86` binary exited with status 2 before any CUDA stage because the runtime reported `cudaErrorNoDevice (no CUDA-capable device is detected), visible devices=0`. The next dependency is the CUDA host run of these three checksummed fixtures. It must pass both residual and displacement checks and record actual backend stages and iteration counts before W12D3 connects a qualified preconditioner. [CUDA probe](../results/w12d2-oN15IJ/cuda-local.log), [Host check manifest](../results/w12d2-oN15IJ/host-check.sha256)

  ```bash
  sha256sum --check results/w12d2-oN15IJ/host-check.sha256
  results/w12d2-oN15IJ/check_cuda cuda results/w07d4-nlGUpb/cpu-parity/hex27-{2,4,8}/cpu.job.json
  ```

### 2026-11-20 — W12D2 (CUDA acceptance)

- Verified all six recorded SHA-256 checksums and ran the exact three-mesh check on the host RTX 3060 with driver `615.78.08`. CUDA Jacobi and LOR both passed the true relative residual tolerance of `1e-8`. The largest relative displacement difference was `1.22e-8` against `1e-6`, and all prescribed components passed the displacement check. [Host CUDA log](../results/w12d2-oN15IJ/cuda-host-validation.log)
- CUDA Jacobi versus LOR needed `18 → 20`, `36 → 33` and `69 → 56` iterations for 375, 2,187 and 14,739 DOFs, respectively. On the largest mesh, the synchronized PCG stages took `0.834 s` and `0.697 s`, with `0.076 s` of CPU LOR assembly measured separately. LOR CSR and vector buffers accounted for `9,821,012` bytes on that mesh. The log records all timed stage backends and buffer counts for each refinement.
- W12D2 is accepted. W12D3, connecting the qualified preconditioner and exposing solver diagnostics, is next.

### 2026-11-20 — W12D3

- The [v2 solve path](../solver/tet10_cpu_solve.hpp) accepts `solver.preconditioner: "lor"` for Hex27 on assembled CPU and matrix-free CUDA. Jacobi remains the default. Result JSON reports `linear_method`, `linear_preconditioner`, `linear_iterations`, `linear_residual_N` and `linear_force_tolerance_N`. The residual is the L2 force imbalance on the original free rows. The stage report records LOR assembly on CPU and, for CUDA, preconditioner setup and CSR upload as a mixed CPU/CUDA stage.
- The [CLI check](../tests/check_hex27_lor_cli.py) passed on both builds in CPU mode. On the curved 512-element, 14,739-DOF Hex27 case, Jacobi CG used `88` iterations and reported `5.00e-11 N`. LOR CG used `72` and reported `5.51e-11 N`. Both were within the reported `1.79e-9 N` force limit. The solutions differed by at most `9.56e-14 mm` per displacement component against `1e-10 mm`, and support reaction vectors differed by `1.03e-13 N` against `1e-8 N`. Invalid or unsupported selections were rejected. The CPU matrix-free LOR path also took `72` iterations and agreed with assembled CPU to `1.74e-17 mm` and `3.90e-14 N` on displacement and reaction. The Hex8 patch and all 23 Tet10 CLI validation cases passed. [CLI report](../results/w12d3-s3ULLn/cli-cpu/report.json), [Matrix-free parity](../results/w12d3-s3ULLn/matrix-free-parity.json)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_hex27_lor_cli.py results/w12d3-s3ULLn/build-cpu/mfem-solid results/w12d3-s3ULLn/cli-cpu cpu
  ```

- W12D3 is accepted on the difficult-solve diagnostics check. W12D2 supplies native CUDA qualification of the preconditioner. The integrated SM 86 CLI built successfully and its local CUDA probe exited `2` with `CUDA requested but no usable CUDA device/driver was found`. The exact integrated host reproduction is below. Next queued task is W12D4, large-deflection bending with load–displacement and energy comparisons. [Local CUDA result](../results/w12d3-s3ULLn/cuda-local.result.json), [Host check manifest](../results/w12d3-s3ULLn/host-check.sha256)

  ```bash
  sha256sum --check results/w12d3-s3ULLn/host-check.sha256
  results/w12d3-s3ULLn/build-cuda/mfem-solid results/w12d3-s3ULLn/lor-cuda.job.json results/w12d3-s3ULLn/cuda-host.result.json
  ```

### 2026-11-20 — W12D4 (CUDA validation pending)

- The [large-deflection bending check](../tests/check_large_deflection_bending.py) exercises the nonlinear Tet4 CLI on a `4 × 1 × 1 mm` clamped cantilever with 208 nodes and 648 Tet4 elements, `E = 1000 MPa` and `ν = 0.3`. Twelve equal increments ramp the distributed dead tip force to `8 N`. The check runs the full schedule for timing and replays its prefixes to recover all accepted displacements. It integrates compressible neo-Hookean strain energy independently from the deformed vertex coordinates and compares it with trapezoidal external work from the mean tip drop. The comparison reference is the nonlinear CPU solution on the same mesh.
- The fresh CPU build passed the entire path. At `8 N` the mean tip drop was `1.33160687 mm`, about `8.96%` below the first-increment linear extrapolation. Final strain energy was `5.07315359 N·mm` and the largest work discrepancy anywhere on the path was `0.0352%` against a `2%` limit. The largest free-DOF residual was `5.92e-10 N`, the largest force imbalance was `7.29e-12 N`, and minimum `det F` was `0.90945`. The CPU full-path solver and CLI process times were `0.358 s` and `0.361 s`, respectively. The CUDA build in CPU mode matched the CPU tip drop and energy at all 13 recorded states. The CLI increment regression also passed. [CPU reference report](../results/w12d4-55mpyO/cpu/report.json), [CUDA build in CPU mode](../results/w12d4-55mpyO/cuda-build-cpu/report.json), [Increment log](../results/w12d4-55mpyO/progress.log)

  ```bash
  PYTHONDONTWRITEBYTECODE=1 python tests/check_large_deflection_bending.py results/w12d4-55mpyO/build-cpu/mfem-solid results/w12d4-55mpyO/cpu cpu
  ```

- W12D4 remains unchecked. The exact SM 86 CLI exited `2` at device initialization with `CUDA requested but no usable CUDA device/driver was found`. CUDA load-path parity and native GPU timing remain pending. The host check compares every matched load point against absolute tolerances of `1e-7 mm` for mean tip drop and `1e-6 N·mm` for strain energy, verifies the native CUDA configuration, and reports full-path solver and process wall time from one uninterrupted run. W13D1 follows CUDA acceptance. [Local CUDA result](../results/w12d4-55mpyO/cuda-local/cuda-12.result.json), [Binary and fixture checksums](../results/w12d4-55mpyO/host-check.sha256)

  ```bash
  sha256sum --check results/w12d4-55mpyO/host-check.sha256
  PYTHONDONTWRITEBYTECODE=1 python tests/check_large_deflection_bending.py results/w12d4-55mpyO/build-cuda/mfem-solid results/w12d4-55mpyO/cuda-host cuda results/w12d4-55mpyO/cpu/report.json
  cmp results/w12d4-55mpyO/cuda-local/cuda-12.job.json results/w12d4-55mpyO/cuda-host/cuda-12.job.json
  ```

### 2026-11-20 — W12D4 (CUDA acceptance)

- Verified all six recorded SHA-256 checksums and ran the checkpoint test using the host RTX 3060 with driver `615.78.08`. The regenerated 12-increment CUDA input was byte-identical to the recorded fixture. Native CUDA converged at all 12 increments. Across the full load path, the maximum differences from the same-mesh CPU reference were `4.44e-16 mm` in mean tip deflection and `2.49e-14 N·mm` in strain energy, within `1e-7 mm` and `1e-6 N·mm`.
- At `8 N`, the CUDA mean tip drop was `1.33160687 mm` and the strain energy was `5.07315359 N·mm`. The largest relative strain energy versus external work discrepancy was `0.0352%`, below `2%`. Peak free residual and force imbalance were `5.92e-10 N` and `7.27e-12 N`. The 648-element full-path solver and process timings were `1.006 s` and `1.179 s` on CUDA, versus the recorded `0.358 s` and `0.361 s` on CPU. [CUDA check log](../results/w12d4-55mpyO/cuda-host-validation.log) · [Load path and timings](../results/w12d4-55mpyO/cuda-host/report.json)
- W12D4 is accepted. W13D1, the mixed displacement–pressure pair and CPU block residual, is next.

### 2026-11-20 — W13D1

- The [CPU mixed residual](../solver/tet10_mixed.hpp) uses the Taylor–Hood pair on conforming Tet10 meshes. Displacement uses the ten quadratic nodes per element. Continuous linear pressure uses the shared corners, numbered by input node row. The finite-strain law uses isotropic region shear coefficients and a uniform supplied inverse Lamé parameter. With tensile-positive pressure, the two blocks integrate `P = μF + (p − μ)F⁻ᵀ` and `log det F − p/λ`. A zero inverse parameter enforces incompressibility. The operator exposes both residual vectors through the CPU API. The caller handles loads, displacement constraints and the pressure gauge.
- The [patch check](../tests/check_tet10_mixed.cpp) used two Tet10s sharing the curved W01D2 face. Constant hydrostatic pressure at zero displacement matched analytic exterior traction within `8.88e-16 N`, with zero volume residual. The affine stretch-and-shear patch matched analytic traction within `3.55e-14 N` and the W11D1 displacement-only residual within `1.42e-14 N`. Its compatible pressure equation residual was `2.70e-18 mm³`. For nonconstant pressure, the exact P1 mass integral and virtual-dilation work differed by `3.47e-18 mm³` and `3.38e-14 N·mm`. The respective tolerances were `1e-10 N`, `1e-12 mm³` and `1e-10 N·mm`. The W11D1 CPU objectivity and tangent regression also passed. [Mixed patch log](../results/w13d1-KzrZmA/check_tet10_mixed.log), [W11D1 regression](../results/w13d1-KzrZmA/check_tet10_neo_hookean.log)

  ```bash
  c++ -std=c++17 -O2 -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_tet10_mixed.cpp deps/mfem-build-cpu/libmfem.a -o results/w13d1-KzrZmA/check_tet10_mixed
  results/w13d1-KzrZmA/check_tet10_mixed tests/fixtures/curved_tet10_v2.json
  ```

- Next dependency is W13D2, the mixed tangent and block preconditioner for the nearly incompressible benchmark.

### 2026-11-20 — W13D2

- The [mixed CPU linearization](../solver/tet10_mixed.hpp) assembles the displacement Hessian, divergence coupling and negative pressure mass from the W13D1 residual quadrature. The symmetric operator uses the transpose coupling and supports homogeneous displacement constraints for Newton corrections. For an SPD constrained displacement block, the MINRES block preconditioner combines the W12D1 sparse AMG V-cycle with a Jacobi inverse of the pressure mass diagonal weighted by `1/μ + 1/λ`.
- The [acceptance check](../tests/check_tet10_mixed_tangent.cpp) perturbed displacement and pressure at a deformed curved Tet10 state. The largest block-relative L2 error versus a centered difference was `5.78e-11` against `1e-8`. The bending benchmark linearizes at the undeformed state of a `4 × 1 × 1 mm` cantilever with `E = 1000 MPa`, `ν = 0.499999` and `1 N` transverse tip traction resultant. The 192-element mixed tip drop of `0.249488 mm` was `2.09%` below the 1,536-element mixed reference of `0.254801 mm`, within `10%`. The same coarse displacement-only system, solved with extended-precision sparse LDLT, gave `0.235301 mm`, `7.65%` below the reference.
- Setting the inverse Lamé parameter to zero on the 192-element mesh changed the tip drop by only `1.03e-6` relative, within `1e-4`. The coarse, refined and incompressible mixed solves took `279`, `455` and `277` MINRES iterations. Maximum true force and volume residual norms were `1.74e-8 N` and `4.59e-12 mm³` against `1e-7 N` and `1e-9 mm³`. An exploratory exactly incompressible solve on a 24-element mesh failed its true-residual check after MINRES reported convergence. The results qualify the stated meshes. The W13D1 mixed patch regression also passed. [Acceptance log](../results/w13d2-usfD6q/check_tet10_mixed_tangent.log), [W13D1 regression](../results/w13d2-usfD6q/check_tet10_mixed.log)

  ```bash
  c++ -std=c++17 -O2 -Isolver -Ideps/include -isystem /usr/include/eigen3 -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_tet10_mixed_tangent.cpp deps/mfem-build-cpu/libmfem.a -o results/w13d2-usfD6q/check_tet10_mixed_tangent
  results/w13d2-usfD6q/check_tet10_mixed_tangent tests/fixtures/curved_tet10_v2.json
  ```

- Next dependency is W13D3, mixed device-operator and solve parity against CPU.

### 2026-11-20 — W13D3 (CUDA validation pending)

- The [mixed device path](../solver/tet10_mixed_device.hpp) applies the assembled displacement, divergence, explicit transpose and pressure CSR blocks with MFEM device kernels. Assembly remains on the host. The qualified test uses the same fixed Chebyshev displacement preconditioner and pressure mass diagonal on both backends so iteration counts measure the backend comparison. The W13D2 CPU AMG path passed its regression after sharing the unchanged cantilever fixture.
- The [check](../tests/check_tet10_mixed_device.cpp) compared both tangent block actions on the curved Tet10 at a deformed state and solved the W13D2 192-element, `ν = 0.499999` cantilever with MINRES. The assembled CPU reference took `525` iterations. The device-compatible path took `533` in CPU mode on both builds and `445` in MFEM's protected-memory backend. Both candidates had zero curved action difference at reported precision. CPU-mode relative L2 solution differences were `1.18e-10` for displacement and `4.43e-10` for pressure. Protected-memory differences were `4.45e-11` and `6.00e-10`. Both passed the `1e-12` action and `1e-7` solution tolerances. Force and volume residuals passed `1e-9 N` and `1e-11 mm³`. The iteration check permits a `20%` difference to account for the observed sensitivity of this solve to reduction order. The protected-memory check also verified that both residual norms use the active backend. [CPU reference](../results/w13d3-rfznwG/reference.log), [CPU comparison](../results/w13d3-rfznwG/candidate-cpu.log), [Protected-memory comparison](../results/w13d3-rfznwG/debug.log), [W13D2 regression](../results/w13d3-rfznwG/check-w13d2.log)
- W13D3 remains unchecked. The exact `sm_86` check exited `2` before any CUDA kernel because the runtime reported `cudaErrorNoDevice (no CUDA-capable device is detected), visible devices=0`. The next dependency is a native CUDA run against the checksummed CPU reference using the command below. W13D4 follows CUDA acceptance. [CUDA probe](../results/w13d3-rfznwG/cuda-local.log), [Executable, fixture and reference manifest](../results/w13d3-rfznwG/host-check.sha256)

  ```bash
  sha256sum --check results/w13d3-rfznwG/host-check.sha256
  results/w13d3-rfznwG/check_cuda tests/fixtures/curved_tet10_v2.json cuda results/w13d3-rfznwG/host-cuda.json results/w13d3-rfznwG/reference.json
  ```

### 2026-11-20 — W13D3 (CUDA acceptance)

- Verified all seven recorded SHA-256 checksums and ran the exact checkpoint command on the host RTX 3060 with driver `615.78.08`. It confirmed CUDA device and memory use and passed. The maximum relative L2 tangent action error was `3.19e-16` against `1e-12`. Relative displacement and pressure solution differences were `6.19e-11` and `4.27e-10`, both within `1e-7`.
- CUDA MINRES converged in 515 iterations, 10 fewer than the 525-iteration CPU reference and within the permitted 105-iteration difference. True residuals were `9.28e-10 N` for force and `2.52e-13 mm³` for volume, below `1e-9 N` and `1e-11 mm³`. The clamped displacement check passed. [Host CUDA log](../results/w13d3-rfznwG/cuda-host-validation.log) · [Parity report](../results/w13d3-rfznwG/host-cuda.json)
- W13D3 is accepted. W13D4, arc-length continuation and the snap-through benchmark, is next.

### 2026-11-20 — W13D4

- The [CPU arc-length step](../solver/arc_length.hpp) uses a scaled spherical constraint, an oriented tangent predictor and a bordered Newton corrector with pivoted LU. It accepts an equilibrium callback supplying the displacement and load derivatives. The bordered solve can advance through a singular displacement tangent at a simple fold. Each accepted step reports the load trend, any maximum or minimum bracketed by adjacent tangent signs, correction count and equilibrium and radius errors. A failed correction leaves the supplied state and orientation intact. The implementation is available through the CPU solver API.
- The [analytical check](../tests/check_arc_length.cpp) traced a symmetric two-bar truss through the maximum at `0.222119909 mm` and minimum at `0.777880091 mm`. The reported brackets were `[0.219233362, 0.266954036] mm` and `[0.771416356, 0.819552169] mm`. It accepted `42` steps including `21` on the descending load branch and advanced when initialized at the exact maximum. The maximum load factor error against the closed-form relation was `2.18e-14` against `1e-11`. The equilibrium and scaled radius errors were at most `2.18e-14 N` and `6.35e-13` against `1e-12` each. A corrector limited to one iteration rejected the trial and preserved the input state. [Acceptance log](../results/w13d4-uFKyDM/check.log)

  ```bash
  c++ -std=c++17 -O2 -Wall -Wextra -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_arc_length.cpp deps/mfem-build-cpu/libmfem.a -o results/w13d4-uFKyDM/check_arc_length
  results/w13d4-uFKyDM/check_arc_length
  ```

- Next queued task is W14D1, contact surface sets, pair controls and per-interface contract fields.

### 2026-11-20 — W14D1

- The [named surface-pair contract](CONTRACT.md#named-surface-pairs) defines named exterior facet sets by element row and local face, pair IDs and slave/master roles, and per-pair normal penalty and search padding. It defines per-interface gap, penetration, active integration points, compressive pressure and force resultants. The [reader](../solver/job_reader.hpp) resolves outward Tri3 or Tri6 connectivity and validates owner counts, IDs, references and controls. This task qualifies input reading. The solve CLI still rejects a surface-pair job before solving it.
- The [reader check](../tests/check_contact_pair_reader.cpp) read the original rigid-plane job with its input intact. It resolved both pairs and all four surface sets in the [three-body fixture](../tests/fixtures/multi_pair_contact_v2.json), including both sets of pair controls and outward Tri6 connectivity. A Tet4 conversion resolved outward Tri3 connectivity. The check rejected ten malformed cases covering duplicate IDs and faces, bad element and face references, nonunique owners, missing surfaces, same-side references and invalid controls. [Reader log](../results/w14d1-nRIDyg/reader.log)

  ```bash
  c++ -std=c++17 -O2 -Wall -Wextra -Isolver -Ideps/include tests/check_contact_pair_reader.cpp -o results/w14d1-nRIDyg/check_contact_pair_reader
  results/w14d1-nRIDyg/check_contact_pair_reader examples/contact.json tests/fixtures/multi_pair_contact_v2.json
  ```

- The fresh CPU CLI reproduced the prior rigid-plane result apart from wall time. The force was `107.449472 N` and peak penetration was `0.001074495 mm`. The multi-pair fixture exited `2` with `Tet10 linear elasticity does not support contact`. All 23 Tet10 validation cases passed. Next dependency is W14D2, comparing updated-configuration broad-phase candidates against brute force. [Rigid-plane result](../results/w14d1-nRIDyg/legacy-current.json), [Surface-pair CLI result](../results/w14d1-nRIDyg/multi-pair-cli.json), [Tet10 regression](../results/w14d1-nRIDyg/tet10-validation.log)

### 2026-11-20 — W14D2

- The [CPU broad phase](../solver/contact_broad_phase.hpp) recomputes per-facet AABBs from current nodal coordinates for each search. Tri3 uses its corners. Tri6 uses the quadratic Bernstein control hull so a curved edge can extend outside the nodal bounds. A sweep along the widest assembly axis applies the pair's search padding once, includes touching bounds and returns sorted slave/master facet indices per interface. Candidate generation is available through the CPU API.
- The [brute-force check](../tests/check_contact_broad_phase.cpp) tiled the W14D1 assembly eight times. The exact candidate sets matched exhaustive facet-pair checks in the reference, globally translated, globally rotated and independently moved configurations. Each configuration had eight candidates per interface. Relative body motion specifically removed the old same-tile candidate and added the expected cross-tile candidate. Tri3 contact at exactly the padding distance was retained and a larger gap was excluded. A Tri6 edge reaching `z = 1.125 mm` beyond its `1 mm` nodal maximum retained its candidate at zero padding. The W14D1 reader regression also passed. [Broad-phase log](../results/w14d2-xz0gAC/check.log), [Reader regression](../results/w14d2-xz0gAC/reader.log)

  ```bash
  c++ -std=c++17 -O2 -Wall -Wextra -Isolver -Ideps/include tests/check_contact_broad_phase.cpp -o results/w14d2-xz0gAC/check_contact_broad_phase
  results/w14d2-xz0gAC/check_contact_broad_phase tests/fixtures/multi_pair_contact_v2.json
  ```

- Next dependency is W14D3, filtering candidates and projecting onto linear facets.

### 2026-11-20 — W14D3

- The [CPU linear-facet API](../solver/contact_linear_projection.hpp) filters the W14D2 candidate pairs using outward normals and positive separation from either face plane. It keeps opposed and perpendicular faces unless every opposing vertex lies beyond the search padding on an outward side. The closed-triangle projection returns the closest point, barycentric coordinates, feature, winding-based unit normal, signed gap and Euclidean distance. Degenerate triangles fail with a diagnostic.
- The [acceptance check](../tests/check_contact_linear_projection.cpp) verified face interior, edge and vertex projections on the original, rigidly transformed and reverse-wound triangles. Maximum component errors were `8.88e-16 mm` in the closest point, `1.11e-16` in the normal and `2.22e-16` in barycentric coordinates. Signed gap and Euclidean distance each agreed within `6.66e-16 mm`; all were within `1e-12`. Filtering retained two of four broad-phase pairs, including the negative-gap pair, and removed the same-facing and positively separated pairs before and after rigid motion. The W14D2 brute-force regression also passed. [Projection log](../results/w14d3-OKJzkD/check.log), [Broad-phase regression](../results/w14d3-OKJzkD/broad-phase.log)

  ```bash
  c++ -std=c++17 -O2 -Wall -Wextra -Isolver -Ideps/include tests/check_contact_linear_projection.cpp -o results/w14d3-OKJzkD/check_contact_linear_projection
  results/w14d3-OKJzkD/check_contact_linear_projection
  ```

- Next dependency is W14D4, curved Tri6 projection and surface quadrature.

### 2026-11-20 — W14D4

- The [CPU curved-contact API](../solver/contact_tri6.hpp) reuses the Tri6 isoparametric map. It compares stationary distances on all three closed quadratic edges with interior solutions from safeguarded Newton starts. The projection returns reference coordinates, shape values, physical position, winding-based normal, signed normal gap and Euclidean distance. Interior search is multistart on regular patches. Its result is the best converged candidate found. The contact quadrature exposes the same point data and physical area weights using the existing order-10 triangle rule.
- The [acceptance check](../tests/check_contact_tri6.cpp) compared projections to the smooth reference `X(u,v) = (v,u,-uv/2)` on the W01D2 face. It covered positive and negative gaps, interior, curved-edge and vertex projections, rigid motion, and reversed winding. Maximum position, normal and signed gap errors were `2.55e-14 mm`, `1.15e-14` and `2.78e-16 mm`, respectively. For quadrature, the maximum normal error was `1.58e-16`, and scalar and oriented area errors were `1.45e-12 mm²` and `1.13e-16 mm²`. All errors were within `1e-10` in their respective units. The existing Tri6 traction and orientation regression also passed. [Contact check](../results/w14d4-oKqkLP/check_contact_tri6.log), [Tri6 regression](../results/w14d4-oKqkLP/check_tri6_surface.log)

  ```bash
  c++ -std=c++17 -O2 -Wall -Wextra -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_tri6.cpp deps/mfem-build-cpu/libmfem.a -o results/w14d4-oKqkLP/check_contact_tri6
  results/w14d4-oKqkLP/check_contact_tri6 tests/fixtures/curved_tet10_v2.json
  ```

- Next queued task is W15D1, the pinned Tribol CPU prototype for nonmatching surfaces.

### 2026-11-20 — W15D1 (dependency fetch blocked)

- Verified the host-staged Tribol checkout at `456dd34e9045159678b315f7f499f078b1d0a12f` and its BLT submodule at `3dc63ec3766410401df7d94299245fe11f20d179`. The pinned `mfem_common_plane_ex` uses surface-to-surface common-plane contact, frictionless normal penalty, BVH binning and sequential CPU execution. Its `--order` option allows higher-order geometry through low-order refinement. The supplied example starts with flat block faces. The curved nonmatching case still needs an order-2 warped interface with unequal face subdivisions and checks for opening, nonzero compressive response and balanced forces. [Pinned common-plane example](../results/w15d1-LhfCEu/tribol/src/examples/mfem_common_plane.cpp)
- The pinned `mfem_mortar_lm_patch_ex` fixes order at 1 and uses sequential CPU single-mortar, frictionless Lagrange multipliers and no sliding. The MFEM interface describes high-order LOR as experimental and limited to methods that do not require Jacobians. Common-plane penalty returns host response forces through `getMfemResponse`. The multiplier block Jacobian interface rejects penalty, and `getMfemDfDx` requires a contact formulation object. The Energy Mortar path has separate Enzyme and redecomp requirements. These are source findings. [Pinned implicit example](../results/w15d1-LhfCEu/tribol/src/examples/mfem_mortar_lm_patch.cpp), [MFEM interface](../results/w15d1-LhfCEu/tribol/src/tribol/interface/mfem_tribol.hpp), [Jacobian and response API](../results/w15d1-LhfCEu/tribol/src/tribol/interface/mfem_tribol.cpp)
- Open MPI 5.0.11 `mpicxx` is available. The examples use an MPI-enabled double-precision MFEM `ParMesh`, coordinates in a `ParGridFunction`, boundary attribute lists for surface sets and redecomp to place spatially close faces on the same rank before the contact update. The current solver's MFEM 4.8 build has MPI disabled. A separate MPI build requires HYPRE and must match the MPI/compiler ABI used for Tribol. The stock examples use automatic mesh partitioning through `ParMeshBuilder`; this needs METIS, or a custom fixture must pass an explicit partition. The Tribol preflight using the installed serial MFEM exited `1` at missing `AXOM_DIR`. Configuring the current MFEM source for MPI independently exited `1` with missing `HYPRE_LIBRARIES HYPRE_INCLUDE_DIRS`. No contact executable was produced, so there are no curved-case measurements. [Tribol configure log](../results/w15d1-LhfCEu/tribol-configure.log), [MFEM MPI configure log](../results/w15d1-LhfCEu/mfem-mpi-configure.log)
- W15D1 remains unchecked. The following local fetches each exited `128` with `Could not resolve host: github.com`. Host staging can populate the exact source destinations below. Keep the experiment separate from the application's MFEM build. The newer MFEM pin is the pinned Tribol dependency reference for the prototype; compatibility with the application's 4.8 revision remains to be tested. [Pinned dependency versions](../results/w15d1-LhfCEu/tribol/scripts/spack/configs/versions.yaml)

  | Upstream repository | Needed revision | Isolated source destination | Reason |
  | --- | --- | --- | --- |
  | [LLNL/axom](https://github.com/LLNL/axom) | `c9ece910855f61506a7cd3623a7f2fa4fe3505e0` (Tribol's 0.14.0.2), with recursive pinned submodules | `results/w15d1-LhfCEu/sources/axom` | Required by Tribol configuration. |
  | [hypre-space/hypre](https://github.com/hypre-space/hypre) | `refs/tags/v2.33.0` | `results/w15d1-LhfCEu/sources/hypre` | Required by parallel MFEM. |
  | [mfem/mfem](https://github.com/mfem/mfem) | `a57763ace9c9ff67a57cdb4457a6d7caf79eae93` (Tribol's 4.10.0.1) | `results/w15d1-LhfCEu/sources/mfem-tribol` | Reproduces the MFEM revision in Tribol's pinned dependency recipe for the isolated MPI build. |

  [Axom fetch](../results/w15d1-LhfCEu/axom-fetch.log), [HYPRE fetch](../results/w15d1-LhfCEu/hypre-fetch.log), [MFEM fetch](../results/w15d1-LhfCEu/mfem-tribol-fetch.log)

### 2026-11-20 — W15D1 (accepted)

- The [standalone check](../tests/tribol_curved/check_tribol_curved.cpp) ran pinned Tribol on the sequential CPU backend with one Open MPI 5.0.11 rank. It used two quadratic hex surfaces with 2×2 and 3×3 interface subdivisions and a center-to-corner bow of `0.035 mm`. The upper body moved from a vertical gap of `0.04 mm` to an overlap of `0.02 mm` and then reopened. The open and reopened nodal force norms were zero at both tested low-order refinement (LOR) factors.
- At LOR factor 2 (the default for order 2), the closed vertical resultants were `−14.7366205078 N` and `+14.7366205078 N`. At factor 8 they were `−18.4758538049 N` and `+18.4758538049 N`, with a total imbalance of `3.55e-15 N`. The check passed with a `1e-10 N` open-force tolerance, a `1e-9 N` force-balance tolerance, and a `3 N` tolerance against the nominal planar scale of `20 N` for the refined result. It also required opposite compressive signs and improvement with LOR refinement. Default LOR missed the magnitude check by `5.2634 N`. A flat control at factor 2 also underpredicted the nominal force (`13.8889 N`). Force accuracy depends on LOR resolution for this fixture. [Accepted run](../results/w15d1-LhfCEu/curved-check.log), [Initial run](../results/w15d1-LhfCEu/curved-check-initial.log), [Planar control](../results/w15d1-LhfCEu/curved-probe-aligned.log)
- The measured formulation is surface-to-surface common-plane contact with frictionless kinematic penalty, BVH search and host force retrieval. Integration requires MPI-enabled, double-precision MFEM with HYPRE, a `ParMesh` and its coordinate `ParGridFunction`, boundary attributes for the two surface sets, and an updated redecomp before each contact evaluation. The one-rank check supplies an all-zero element partition because METIS is disabled. Multi-rank operation and compatibility with the application's serial MFEM 4.8 remain unverified. Pinned source inspection shows that the implicit single-mortar frictionless multiplier example fixes geometry order at 1 and uses no sliding. Tribol documents its high-order LOR path as experimental and limited to methods without Jacobians. Friction, implicit curved tangents and native solver integration remain unverified. [Common-plane example](../results/w15d1-LhfCEu/tribol/src/examples/mfem_common_plane.cpp), [Implicit mortar example](../results/w15d1-LhfCEu/tribol/src/examples/mfem_mortar_lm_patch.cpp), [MFEM interface](../results/w15d1-LhfCEu/tribol/src/tribol/interface/mfem_tribol.hpp)
- The isolated build used the staged MFEM and HYPRE installs. Tribol requires Axom's Quest target, so the pinned Axom was built separately into `install/axom-tribol` with Quest and Mint enabled. Pinned Tribol was installed into `install/tribol-cpu` with MPI and redecomp enabled, CUDA and HIP disabled, and `ENABLE_WARNINGS_AS_ERRORS=OFF` for GCC 16.2.1's `-Wmaybe-uninitialized` warning in redecomp. The MPI singleton emitted sandbox socket and interface warnings and completed with exit 0. [Axom configuration](../results/w15d1-LhfCEu/axom-quest-configure.log), [Tribol configuration](../results/w15d1-LhfCEu/tribol-curved-configure.log), [GCC warning](../results/w15d1-LhfCEu/tribol-curved-werror.log)

  ```bash
  p="$PWD/results/w15d1-LhfCEu"
  cmake -S tests/tribol_curved -B "$p/build-curved-check" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -Dtribol_DIR="$p/install/tribol-cpu/lib/cmake" -Daxom_DIR="$p/install/axom-tribol/lib/cmake" \
    -DCMAKE_PREFIX_PATH="$p/install/mfem-tribol;$p/install/hypre"
  cmake --build "$p/build-curved-check" -j 2
  timeout 60 "$p/build-curved-check/check_tribol_curved"
  ```

- Next queued task is W15D2, the GPU contact prototype and integration decision.

### 2026-11-20 — W15D2 (CUDA run blocked)

- Prototyped the native CUDA path using the existing two-interface Tet10 fixture. The prototype builds current-coordinate Tri6 Bernstein bounds in one kernel and tests two preselected padded overlaps in the next. Five buffers hold positions, connectivity, queries, intermediate bounds and flags. CUDA execution checks each allocation with `cudaPointerGetAttributes`. Connectivity and queries upload once, coordinates upload per pose, and bounds are passed directly between kernels. Only the flags return to the host for comparison. Full candidate generation, capacity and overflow, and numerical agreement near overlap boundaries remain W15D3 work. [Prototype](../tests/check_contact_candidate_cuda.cu)
- The SM 86 executable built with CUDA 12.8. Host execution of the same bound and overlap math matched the existing CPU sweep. The output flags were `1 1` at reference, `0 1` after separating the lower pair, and `1 1` after moving its Tri6 midside node so the Bernstein hull could retain the pair. The existing CPU sweep-versus-brute-force regression also passed. The CUDA invocation exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice` and zero visible devices, before buffer allocation or a kernel launch. Device residency and parity still require the CUDA host run, so W15D2 remains unchecked. [Host output](../results/w15d2-ovTBQn/host.log), [CPU regression](../results/w15d2-ovTBQn/cpu-broad-phase.log), [CUDA output](../results/w15d2-ovTBQn/cuda-local.log), [Executable and fixture checksums](../results/w15d2-ovTBQn/host-check.sha256)
- Choose native CUDA for further candidate-search development, pending runtime validation. It can reuse the solver's CUDA backend and W14 CPU reference without adopting the isolated Tribol/MPI stack. Keep W15D1 as a CPU comparison. In the pinned Tribol coupling-scheme implementation, non-sequential execution is limited to common-plane contact, which uses penalty enforcement and accepts frictionless or viscous tangential behavior but has no Coulomb stick–slip model. The MFEM multiplier block Jacobian rejects penalty schemes and the high-order LOR path is limited to methods without Jacobians. The native prototype covers search only. The existing native small-sliding stencil uses fixed reference normals and weights. Updated-configuration contact forces, a consistent sliding tangent and friction history remain open. [Pinned scheme validation](../results/w15d1-LhfCEu/tribol/src/tribol/mesh/CouplingScheme.cpp), [Pinned MFEM Jacobian API](../results/w15d1-LhfCEu/tribol/src/tribol/interface/mfem_tribol.cpp), [Native stencil](../solver/deformable_contact.hpp)

  ```bash
  out=results/w15d2-ovTBQn
  sha256sum -c "$out/host-check.sha256"
  "$out/check_contact_candidate_cuda" tests/fixtures/multi_pair_contact_v2.json cuda > "$out/cuda-host-validation.log" 2>&1
  ```

- The next dependency is the checksummed SM 86 host run, with a visible CUDA device, all five buffer checks, the three expected flag pairs and `PASS CUDA candidate prototype` at exit 0. W15D3 follows acceptance.

### 2026-11-20 — W15D2 (CUDA acceptance)

- Verified all five recorded SHA-256 checksums and ran the exact prototype on the RTX 3060 with driver `615.78.08`. CUDA confirmed device residency for positions, facets, queries, intermediate bounds and hits. The reference, separated and curved-protrusion poses returned `1 1`, `0 1` and `1 1`, respectively, matching the CPU broad phase. The executable exited 0. [Host CUDA log](../results/w15d2-ovTBQn/cuda-host-validation.log)
- W15D2 is accepted. Proceed with native CUDA candidate search for this solver. W15D3 covers full device broad-phase generation and overflow checks. Finite-sliding contact forces, the consistent tangent and friction history remain future work.

### 2026-11-20 — W15D3 (CUDA run blocked)

- Added a native CUDA broad-phase API. It rebuilds Tri3 and Tri6 bounds from current device coordinates and scans each interface's slave/master facet product on the device. Candidate rows and their required count stay in device memory for the next stage. Writes are bounded by capacity. A count above capacity signals overflow and the caller discards the unordered prefix before retrying. Capacity zero supports counting. The first implementation uses an exhaustive scan, so its work scales with the facet-pair product. Outward rounding can retain candidates just outside the CPU cutoff. [Device API](../solver/contact_broad_phase_cuda.cuh)
- The check built for SM 86. Its host path matched the CPU sweep exactly for the tiled, moved and rotated configurations (40 candidates each), the dense configuration (800), the exact padding boundary, a separated pair and a curved protrusion. It also checked the expected extra candidate one ULP outside the cutoff. Across zero, half and exact capacities, the required counts matched, the output guard was intact and exact capacity recovered the full set. The existing CPU sweep-versus-brute-force regression passed. These results exercise the shared geometry on host and the test's serial append path. The CUDA executable exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice` and zero visible devices. The device set comparison and atomic overflow behavior remain unverified, so W15D3 stays unchecked. [Acceptance check](../tests/check_contact_broad_phase_cuda.cu), [Host log](../results/w15d3-iR3ui3/host.log), [CPU regression](../results/w15d3-iR3ui3/cpu-broad-phase.log), [Local CUDA log](../results/w15d3-iR3ui3/cuda-local.log)

  ```bash
  out=results/w15d3-iR3ui3
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_contact_broad_phase_cuda" tests/fixtures/multi_pair_contact_v2.json cuda > "$out/cuda-host-validation.log" 2>&1
  ```

- The next dependency is a run of that exact binary and fixture on the CUDA host. Acceptance requires exit 0 and `PASS CUDA broad-phase sets and overflow`. W15D4 follows acceptance.

### 2026-11-20 — W15D3 (CUDA acceptance)

- Verified all six recorded SHA-256 checksums and ran the exact broad-phase check on the host RTX 3060 with driver `615.78.08`. Tiled, moved and rotated configurations matched the CPU sweep at 40 candidates each, and the dense case matched at 800. Tests at zero, half and exact capacity verified the required count, intact output guards and exact recovery with sufficient capacity. The exact padding boundary, separation and curved protrusion passed. The test also confirmed the expected conservative extra candidate one ULP outside the CPU cutoff. The executable exited 0. [Host CUDA log](../results/w15d3-iR3ui3/cuda-host-validation.log)
- W15D3 is accepted. W15D4, device narrow-phase projection, is next.

### 2026-11-21 — W15D4 (CUDA run blocked)

- Added a batched CUDA point-to-facet projector that reuses the broad phase's device coordinates and facet connectivity. It returns the signed normal gap, winding-based unit normal, reference surface coordinates, projected point and Euclidean distance. The Tri3 path checks the plane projection and closed edges. The regular Tri6 path evaluates a normalized quadratic map, compares edge stationary points and uses safeguarded Newton solves from multiple interior seeds. Each query returns its own status. Queries and results can remain on the device. [Projection API](../solver/contact_projection_cuda.cuh)
- The SM 86 build passed. Host execution of the projection math matched the existing CPU references over 12 Tri3 and 15 Tri6 queries, including interior, edge and vertex projections, rigid motion and reverse winding. The invalid facet index and degenerate triangle returned the expected status. Both existing CPU projection regressions passed. Using a tolerance of `1e-10` for each metric, maximum errors were as follows. [Acceptance check](../tests/check_contact_projection_cuda.cu), [Host log](../results/w15d4-oa7hWW/host.log), [CPU linear regression](../results/w15d4-oa7hWW/cpu-linear.log), [CPU curved regression](../results/w15d4-oa7hWW/cpu-curved.log)

  | Face | Signed gap (mm) | Normal L2 | Surface coordinates L2 | Point L2 (mm) | Distance (mm) |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | Tri3 | `5.55e-17` | `1.11e-16` | `1.24e-16` | `4.44e-16` | `1.39e-17` |
  | Tri6 | `4.16e-17` | `9.18e-15` | `1.89e-14` | `1.88e-14` | `5.55e-17` |

- The CUDA run exited `2` before allocation or launch. `cudaGetDeviceCount` reported `cudaErrorNoDevice` with zero visible devices. W15D4 remains unchecked pending device parity on the checksummed binary and fixture. [Local CUDA log](../results/w15d4-oa7hWW/cuda-local.log), [Checksums](../results/w15d4-oa7hWW/host-check.sha256)

  ```bash
  out=results/w15d4-oa7hWW
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_contact_projection_cuda" tests/fixtures/curved_tet10_v2.json cuda > "$out/cuda-host-validation.log" 2>&1
  ```

- Acceptance requires exit 0 and `PASS CUDA narrow-phase projection` from the exact host run. W16D1, the CPU surface-to-surface penalty residual, follows acceptance.

### 2026-11-21 — W15D4 (CUDA acceptance)

- Verified all eight recorded SHA-256 checksums and ran the exact check on the host RTX 3060 with driver `615.78.08`. All 12 Tri3 and 15 Tri6 CUDA projections matched the CPU reference within the `1e-10` per-metric tolerance. Across both face types, maximum errors were `6.25e-17 mm` for signed gap, `9.18e-15` for the unit normal and `1.89e-14` for surface coordinates. The two invalid-input and degenerate-facet status checks passed. The executable exited 0. [Host CUDA log](../results/w15d4-oa7hWW/cuda-host-validation.log)
- W15D4 is accepted. W16D1, the CPU surface-to-surface penalty residual, is next.

### 2026-11-21 — W16D1 (accepted)

- Added a CPU residual for frictionless Tri3 surface pairs. It rebuilds candidates from current nodal positions, uses three-point quadrature over each slave triangle's current area, and selects the nearest admissible normal projection at each point. A projection must land on the master triangle. Shared-edge ties contribute once. Negative gaps assemble equal and opposite contributions with the slave and master interpolation weights. The API returns nodal residuals in N. Physical forces have the opposite sign, including forces on prescribed rigid geometry. Partial overlap is sampled at the slave quadrature points. The residual is available as a standalone CPU API. [Implementation](../solver/contact_penalty.hpp)
- The moving rigid-master and deformable-slave check passed. The flat closed case gave physical forces of `+100 N` and `−100 N`. After lateral motion and slave deformation, the forces were `+100.623 N` and `−100.623 N`. Analytical slave nodal loads matched within `1e-10 N`. The largest net force and moment norms were `1.42e-14 N` and `2.56e-14 N mm`. Initial opening, sliding past the master edge and reopening all gave zero nodal force while broad-phase candidates remained. The existing CPU broad-phase and linear projection checks also passed. [Acceptance check](../tests/check_contact_penalty.cpp), [Penalty log](../results/w16d1-6mkqBv/check.log), [Broad-phase log](../results/w16d1-6mkqBv/broad.log), [Linear projection log](../results/w16d1-6mkqBv/linear.log)

  ```bash
  out=results/w16d1-6mkqBv
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include tests/check_contact_penalty.cpp -o "$out/check_contact_penalty"
  "$out/check_contact_penalty"
  ```

- Next queued task is W16D2, extending the CPU residual to two deformable curved surfaces.

### 2026-11-21 — W16D2 (accepted)

- Added a standalone CPU residual for pairs of deformable Tri6 surfaces. It reuses the current-coordinate broad phase, Tri6 surface quadrature and curved closest-point projection. Each slave sample uses the nearest opposed master projection, with off-normal edge projections excluded and shared-edge ties counted once. For negative gaps, the frictionless penalty uses current slave area and scatters equal and opposite contributions to both sets of six nodes. The Tri3 and Tri6 paths share residual assembly. Partial overlap is sampled at slave quadrature points. [Curved residual](../solver/contact_curved_penalty.hpp)
- The curved sliding check passed. The slave force norm held at `2.5708 N` as load transferred from the first master facet to both facets at the seam and then to the second facet. Deforming both surfaces changed the force to `2.17202 N`. Reopening gave zero nodal force. Under a common rotation and translation, the largest per-node residual error was `1.89e-14 N`. The largest net force and moment norms were `3.35e-16 N` and `2.60e-14 N mm`. The W16D1 linear penalty and W14D4 curved projection/quadrature regressions passed. [Acceptance check](../tests/check_contact_curved_penalty.cpp), [Curved log](../results/w16d2-YnWKWH/check.log), [Linear penalty log](../results/w16d2-YnWKWH/linear.log), [Tri6 projection log](../results/w16d2-YnWKWH/tri6.log)

  ```bash
  out=results/w16d2-YnWKWH
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_curved_penalty.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_contact_curved_penalty"
  "$out/check_contact_curved_penalty"
  ```

- Next queued task is W16D3, normal-contact linearization and active-set refresh.

### 2026-11-21 — W16D3 (accepted)

- Added an analytic CPU tangent action for the Tri3 and Tri6 normal-penalty residuals. It differentiates the gap, closest-point coordinates, master normal and interpolation weights, and the current slave quadrature area. The refresh APIs use the same search and active-sample selection as residual assembly. Refresh at each new configuration. Tangent actions reuse that configuration and require interior master projections on the active branch. An active edge projection reports that the smooth tangent is unavailable. [Tangent action](../solver/contact_normal_linearization.hpp), [Tri3 refresh](../solver/contact_penalty.hpp), [Tri6 refresh](../solver/contact_curved_penalty.hpp)
- Centered differences used slave-only, master-only and combined node directions. Both perturbed configurations retained the same sample and facet IDs for every comparison. At step sizes `2e-4` and `2e-5`, the largest relative L2 errors were `9.18e-8` and `9.17e-10` for Tri3, `4.29e-7` and `4.28e-9` for Tri6 before sliding, and `1.06e-6` and `1.06e-8` for Tri6 after sliding. The finer-step tolerance was `1e-7`. Opening cleared the active samples and gave a zero tangent. Reclosing restored the samples, sliding updated the master facet, and the active edge case reported the expected diagnostic. Both earlier residual regressions passed. [Acceptance check](../tests/check_contact_normal_tangent.cpp), [Directional and refresh log](../results/w16d3-t8qnF8/check.log), [Tri3 regression](../results/w16d3-t8qnF8/linear.log), [Tri6 regression](../results/w16d3-t8qnF8/curved.log)

  ```bash
  out=results/w16d3-t8qnF8
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_normal_tangent.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_contact_normal_tangent"
  "$out/check_contact_normal_tangent"
  ```

- Next queued task is W16D4, CUDA normal forces and tangent action.

### 2026-11-21 — W16D4 (CUDA run blocked)

- Added a CUDA path for regular Tri6 pairs. It consumes device broad-phase candidates, uses device closest-point projection to refresh active samples, and accumulates the normal penalty residual or its analytic tangent action into device nodal vectors. The tangent includes projection motion, normal rotation, interpolation and current slave area. It requires interior active projections. This is a standalone contact operator. The acceptance solve uses two spring-supported deformation modes with a host-driven Newton iteration and device contact work. [CUDA operator](../solver/contact_normal_cuda.cuh), [Acceptance check and embedded fixture](../tests/check_contact_normal_cuda.cu)
- The SM 86 build and host emulation passed on a nonmatching curved pair with one slave face and two master faces. The open pose had zero active samples. The left, straddling and right poses matched all 25 CPU sample IDs and their selected facets. Maximum force and tangent errors were `1.21e-14` and `2.48e-14` using L2 error divided by the greater of 1 and the CPU norm (tolerance `1e-9`). The CPU and host-emulated contact solves both took four Newton updates and reached `(0.01, -0.10) mm` within `1.39e-17 mm` of each other, against a `1e-10 mm` parity tolerance. The W16D3 CPU directional regression passed. [Host emulation](../results/w16d4-KTqwy8/host.log), [CPU regression](../results/w16d4-KTqwy8/cpu-tangent.log)
- The CUDA invocation exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice` and zero visible devices. It stopped before allocation or kernel launch. W16D4 remains unchecked pending device active-set, force, tangent and solve parity. [Local CUDA log](../results/w16d4-KTqwy8/cuda-local.log), [Binary and source checksums](../results/w16d4-KTqwy8/host-check.sha256)

  ```bash
  out=results/w16d4-KTqwy8
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_contact_normal_cuda" cuda > "$out/cuda-host-validation.log" 2>&1
  ```

- Next dependency is the checksummed SM 86 run on the CUDA host. Acceptance requires exit 0 and `PASS CUDA curved normal contact parity`. W17D1 follows acceptance.

### 2026-11-21 — W16D4 (CUDA acceptance)

- Verified all eight recorded SHA-256 checksums and ran the exact check on the host RTX 3060 with driver `615.78.08`. The open pose had zero active samples, and the closed poses matched all 25 CPU sample IDs and their selected facets, including the seam-crossing pose. Maximum normalized L2 differences were `1.36e-14` for force and `2.78e-14` for tangent action against `1e-9`. The standalone spring-supported CPU and CUDA solves both converged in four Newton updates, with displacement difference `1.39e-17 mm` against `1e-10 mm`. [Host CUDA log](../results/w16d4-KTqwy8/cuda-host-validation.log)
- W16D4 is accepted. W17D1, configurable automatic pairing and pair exclusions, is next.

### 2026-11-21 — W17D1 (accepted)

- Added opt-in `contact.automatic_pairing` for the existing Tet4/Tet10 `surface_pairs` input, with `penalty_N_per_mm3` and `search_distance_mm` as defaults for generated pairs. Named surfaces on different connected bodies are eligible. The reader identifies bodies through shared volume nodes and requires each automatic surface to belong to one body. Generated pairs use lexical surface-ID order for slave/master roles and stable IDs. The existing broad phase tests proximity using current coordinates. This change supplies the reader and contact search. CLI solve integration remains queued. [Reader](../solver/job_reader.hpp)
- `contact.pair_exclusions` is an array of two-element surface-ID arrays. Each exclusion applies in either order. Explicit `pairs` are optional when automatic pairing is enabled. An explicit pair retains its roles, ID and controls and suppresses its automatic counterpart. An explicit pair that is also excluded produces a read diagnostic.
- The three-body fixture found exactly `lower-top/middle-base` and `middle-slope/upper-base`. Moving the upper body `3 mm` away removed its interface, and restoring its coordinates recovered it. Removing the exclusions produced five eligible cross-body pairs, including the nearby lower/upper pair. The check also verified same-body suppression, stable automatic IDs under surface reordering, explicit overrides and invalid input diagnostics. The legacy rigid-plane and named-pair reader check and CPU broad-phase regression passed. [Acceptance check](../tests/check_contact_automatic_pairing.cpp), [Acceptance log](../results/w17d1-00LKEz/check.log), [Reader regression](../results/w17d1-00LKEz/reader.log), [Broad-phase regression](../results/w17d1-00LKEz/broad.log)

  ```bash
  out=results/w17d1-00LKEz
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include tests/check_contact_automatic_pairing.cpp -o "$out/check_contact_automatic_pairing"
  "$out/check_contact_automatic_pairing" tests/fixtures/multi_pair_contact_v2.json
  ```

- Next queued task is W17D2, self-contact adjacency exclusion and normal orientation.

### 2026-11-21 — W17D2 (accepted)

- A named surface can opt into CPU self-contact with one explicit pair containing `"self_contact": true` and the same surface ID in both roles. The search keeps the lower facet row as slave, visits each cross-facet pair once, and excludes facets sharing any node, including a quadratic midside. Tri3 and Tri6 narrow phases use the current winding-based outward normals and require opposed normals for self-contact. This uses the existing one-sided penalty residual. CUDA and CLI solve integration remain outside this checkpoint. [Reader](../solver/job_reader.hpp), [CPU search](../solver/contact_broad_phase.hpp), [Tri3 filter](../solver/contact_linear_projection.hpp), [Tri6 filter](../solver/contact_curved_penalty.hpp)
- The folded-strip check nominated its two overlapping panels as the contact set. It found exactly four unique cross-panel candidates for both Tri3 and Tri6. The closed fold produced equal and opposite vertical forces of `±100 N` and `±99.8924 N`, respectively, with net force within `1e-10 N`. Opening and a same-facing winding control produced zero nodal force. The shared-midside-only probe was excluded. The explicit reader, automatic pairing, CPU broad phase and normal tangent regressions passed. [Acceptance check](../tests/check_contact_self.cpp), [Folded-strip log](../results/w17d2-IlOt5r/check.log), [Reader log](../results/w17d2-IlOt5r/reader.log), [Automatic pairing log](../results/w17d2-IlOt5r/automatic.log), [Broad-phase log](../results/w17d2-IlOt5r/broad.log), [Tangent log](../results/w17d2-IlOt5r/tangent.log)

  ```bash
  out=results/w17d2-IlOt5r
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_self.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_contact_self"
  "$out/check_contact_self" tests/fixtures/multi_pair_contact_v2.json
  ```

- Next queued task is W17D3, initial gap and interference handling.

### 2026-11-21 — W17D3 (accepted)

- Added the optional finite `initial_gap_offset_mm` field for explicit surface pairs and automatic pairing defaults. Zero preserves geometric-gap behavior. The CPU residual and active set use geometric gap plus the offset. Positive offsets add clearance, and negative offsets represent interference at nominal coordinates. Negative offsets enlarge the search by their magnitude. The configured search distance must cover geometric interference. The tangent uses geometric gap for the projection derivative and effective gap for the penalty terms. This checkpoint covers the standalone CPU surface-pair path. [Reader](../solver/job_reader.hpp), [Search](../solver/contact_broad_phase.hpp), [Tangent](../solver/contact_normal_linearization.hpp)
- The square shaft/socket fixture recovered all `24` expected active samples. Geometric clearance of `0.03125 mm` and an offset of `−0.046875 mm` gave `0.015625 mm` penetration, `32 MPa` pressure and balanced `62 N` reactions per wall. Geometric interference without an offset reproduced the nodal forces within `1e-10 N`. Neutral and positive effective gaps unloaded the fit. The curved offset tangent matched centered differences with relative L2 error `1.79e-9` against `1e-7`. The automatic pairing, folded self-contact and zero-offset normal tangent regressions passed. [Acceptance check](../tests/check_contact_initial_gap.cpp), [Press-fit log](../results/w17d3-9flFby/check.log), [Pairing log](../results/w17d3-9flFby/automatic.log), [Self-contact log](../results/w17d3-9flFby/self.log), [Tangent log](../results/w17d3-9flFby/tangent.log)

  ```bash
  out=results/w17d3-9flFby
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_initial_gap.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_contact_initial_gap"
  "$out/check_contact_initial_gap" tests/fixtures/multi_pair_contact_v2.json
  ```

- Next queued task is W17D4, multi-pair and self-contact integration with cutback and restart.

### 2026-11-21 — W17D4 (accepted)

- Integrated frictionless surface pairs and self-contact into the CPU Tet4 nonlinear CLI. Current displacement defines the reusable residual, tangent and interface cache. Newton trials, cutback rollback and restart invalidate that cache. The CLI reports per-interface effective gap, active samples, pressure and reactions at accepted configurations. Restart rebuilds the active set from committed displacement and validates contact settings through the existing model hash. This path uses GMRES and the existing smooth tangent for interior master projections. The scope is CPU Tet4. [Tet4 contact adapter](../solver/tet4_surface_contact.hpp), [Nonlinear CLI](../solver/main.cpp)
- A 66-increment fixture with two body pairs and a connected folded self-contact solid passed. The first trial at factor `1` hit the Newton iteration limit and retried at factor `0.4`. With cutback disabled, the checkpoint retained only accepted increment 1. At the closed endpoint the three interfaces each carried three active quadrature points, with equal and opposite reactions and a measurable change in a free slave DOF. Interruptions after rejection and after the closed commit stopped at accepted increments 1 and 2. Both resumed runs matched the uninterrupted results exactly apart from wall time, with byte-identical final checkpoints. The original snapshots stayed intact, and a changed contact offset failed restart validation. Legacy restart, cutback and load-step checks and the press-fit regression passed. [Acceptance check](../tests/check_surface_contact_restart.py), [Acceptance log](../results/w17d4-M44Yxo/check.log), [Reference solve log](../results/w17d4-M44Yxo/contact/reference.log), [Legacy restart](../results/w17d4-M44Yxo/restart.log), [Legacy cutback](../results/w17d4-M44Yxo/cutback.log), [Load steps](../results/w17d4-M44Yxo/load-steps.log), [Press fit](../results/w17d4-M44Yxo/initial-gap.log)

  ```bash
  out=results/w17d4-M44Yxo
  cmake -S . -B "$out/build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DMFEM_DIR="$PWD/deps/mfem-build-cpu"
  cmake --build "$out/build" -j 2
  PYTHONDONTWRITEBYTECODE=1 python3 tests/check_surface_contact_restart.py "$out/build/mfem-solid" "$out/contact"
  ```

- Next queued task is W18D1, tangential history and the local Coulomb stick–slip update.

### 2026-11-21 — W18D1 (accepted)

- Added a local CPU Coulomb return map in a fixed two-component tangent frame. It adds incremental relative slip to the committed elastic slip, retains the elastic predictor at or below `μp`, and radially returns sliding traction to that limit. It returns the trial history, slave traction and plastic slip increment. The caller commits the returned history after accepting the trial. Opening releases elastic slip and retains the accumulated sliding distance. Frame transport and coupled solve integration are later tasks. [Local friction update](../solver/contact_friction.hpp)
- The check passed at a stick threshold of `0.0078125 mm` with `μ = 0.5`, `p = 8 MPa` and tangential stiffness `512 MPa/mm`. Sliding capped traction at `−4 MPa` going forward and `+4 MPa` after elastic unloading and reversal. The accumulated slip was `0.0078125 mm`. The two-component return, pressure reduction, zero friction and opening/reclosure checks also passed at an absolute tolerance of `1e-13` in their respective units. [Acceptance check](../tests/check_contact_coulomb.cpp), [Check log](../results/w18d1-RBf2nb/check.log)

  ```bash
  out=results/w18d1-RBf2nb
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_contact_coulomb.cpp -o "$out/check_contact_coulomb"
  "$out/check_contact_coulomb"
  ```

- Next queued task is W18D2, transporting tangential history across surface motion and facet changes.

### 2026-11-21 — W18D2 (accepted)

- Added local CPU transport for the Coulomb history. The caller supplies the old material frame evaluated in the current geometry, so unchanged local components follow material spin. For a facet change, the update takes the shortest rotation between outward normals and expresses the elastic slip in the destination tangent frame. It preserves elastic slip magnitude and accumulated sliding distance. Opposed normals report an ambiguous rotation. The API transports an existing sample's history. Coupled solver integration remains queued. [Transport API](../solver/contact_friction_transport.hpp)
- The objective-traction check passed for in-plane spin, general rigid rotation, and a rotated crossing between facets with normals `90°` apart. The largest traction error was `6.66e-16 MPa` against `1e-13 MPa`. Rotation preserved the stick and slide branches, rotated the plastic slip increment, and preserved accumulated slip. The opposed-normal diagnostic and W18D1 Coulomb regression also passed. [Acceptance check](../tests/check_contact_friction_transport.cpp), [Transport log](../results/w18d2-uc47Gk/check.log), [Coulomb log](../results/w18d2-uc47Gk/coulomb.log)

  ```bash
  out=results/w18d2-uc47Gk
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_contact_friction_transport.cpp -o "$out/check_contact_friction_transport"
  "$out/check_contact_friction_transport"
  ```

- Next queued task is W18D3, the consistent friction tangent and coupled normal/tangential solve.

### 2026-11-21 — W18D3 (accepted)

- Added a branch-consistent CPU Jacobian for the local normal penalty and Coulomb return map, with frame and area fixed. Sliding differentiates both the pressure-dependent traction limit and the slip direction. The patch solve uses MFEM Newton and GMRES on one normal and two tangential equilibrium equations with elastic supports. It returns trial history on convergence and leaves committed history intact. This checkpoint qualifies the standalone contact patch. Spatial residual assembly in the nonlinear CLI remains outside this path. [Local tangent](../solver/contact_friction_linearization.hpp), [Coupled patch solve](../solver/contact_friction_patch.hpp)
- Centered differences passed on the open, stick and slide branches with a maximum normalized L2 error of `1.21e-9` against `1e-7`. The sliding Jacobian had normal-to-tangential entries `−600 N/mm` and `−800 N/mm` and zero entries in the reverse direction. The three coupled equilibria matched analytical displacements and reactions to `1e-10` in their respective units. Dissipated work was zero in stick, `0.102344 N mm` in forward sliding and `0.0921484 N mm` in reverse sliding. Both earlier friction checks passed. [Acceptance check](../tests/check_contact_friction_tangent.cpp), [Coupled solve log](../results/w18d3-B4u5PY/check.log), [Coulomb log](../results/w18d3-B4u5PY/coulomb.log), [Transport log](../results/w18d3-B4u5PY/transport.log)

  ```bash
  out=results/w18d3-B4u5PY
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_friction_tangent.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_contact_friction_tangent"
  "$out/check_contact_friction_tangent"
  ```

- Next queued task is W18D4, CUDA friction evaluation and history updates.

### 2026-11-21 — W18D4 (CUDA run blocked)

- Added a CUDA batch that shares the CPU Coulomb return map. For each point it evaluates the normal penalty, local slave force and plastic slip, and writes trial history into a separate device buffer. The caller promotes the buffer after acceptance and a successful batch status. Discarding a rejected or invalid trial preserves committed history. The operator accepts gaps and slip increments in the supplied local frame. [CUDA batch](../solver/contact_friction_cuda.cuh), [Shared return map](../solver/contact_friction.hpp)
- The SM 86 build passed. Host execution of the device math matched every CPU branch and returned zero maximum force, plastic slip and history errors on 257 points. The check covered sticking, sliding and reversal, a rejected opening, an invalid batch, committed opening and drift, and reclosure with renewed sliding. Opening cleared elastic slip and retained accumulated sliding distance. The CPU Coulomb, transport and tangent checks also passed. [Acceptance check and embedded fixture](../tests/check_contact_friction_cuda.cu), [Host log](../results/w18d4-BhtdDD/host.log), [Coulomb log](../results/w18d4-BhtdDD/coulomb.log), [Transport log](../results/w18d4-BhtdDD/transport.log), [Tangent log](../results/w18d4-BhtdDD/tangent.log)
- The CUDA invocation exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice` and zero visible devices. It stopped before allocation or launch. W18D4 remains unchecked pending device force, slip and history parity. [Local CUDA log](../results/w18d4-BhtdDD/cuda-local.log), [Checksums](../results/w18d4-BhtdDD/host-check.sha256)

  ```bash
  out=results/w18d4-BhtdDD
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_contact_friction_cuda" cuda > "$out/cuda-host-validation.log" 2>&1
  ```

- The next dependency is that exact CUDA host run. Acceptance requires exit 0 and `PASS CUDA friction history through opening and reclosure` with force error at most `1e-11 N` and slip and history errors at most `1e-12 mm`. W19D1 follows acceptance.

### 2026-11-21 — W18D4 (CUDA acceptance)

- Verified all six recorded SHA-256 checksums and ran the exact 257-point friction check on the host RTX 3060 with driver `615.78.08`. Sticking, forward and reverse sliding, opening, reclosure and renewed sliding passed. The rejected opening and invalid trial preserved committed history. Maximum CUDA differences from the CPU reference were `8.88e-16 N` for force, zero for plastic slip and `3.47e-18 mm` for history, within the stated tolerances. The executable exited 0. [Host CUDA log](../results/w18d4-BhtdDD/cuda-host-validation.log)
- W18D4 is accepted for the standalone CUDA batch. W19D1, rough and tied interface constraints, is next.

### 2026-11-21 — W19D1 (accepted)

- Added CPU Tri3 interface constraint assembly for separate meshes. A fixed master projection interpolates displacement at each slave node. Tied rows enforce bilateral displacement continuity. Active rough rows close the reference gap and enforce zero relative tangential displacement. Open rough contact contributes no rows. This is a standalone small-displacement interface API. The caller supplies the rough active set and releases tensile normal reactions. [Constraint assembly](../solver/contact_interface_constraints.hpp)
- The assembled Tet4 elasticity patch used two separate meshes with eight slave and two master interface triangles. The tied case transferred `10 N` in tension and `10 N` in shear. The closed rough case transferred `10 N` in compression and `10 N` in shear, with every active normal multiplier compressive. Disconnected body forces balanced within `1e-9 N`. The largest displacement and constraint errors were `5.90e-17 mm` and `1.67e-17 mm`, respectively. The open rough patch admitted tangential motion with zero interface force. [Acceptance check](../tests/check_contact_interface_constraints.cpp), [Patch log](../results/w19d1-ujzEHP/check.log)

  ```bash
  out=results/w19d1-ujzEHP
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_interface_constraints.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_contact_interface_constraints"
  "$out/check_contact_interface_constraints"
  ```

- Next queued task is W19D2, augmented Lagrangian normal enforcement.

### 2026-11-21 — W19D2 (accepted)

- Added a standalone CPU augmented normal operator on the fixed Tri3 projection rows. For a signed gap `g`, the inner equilibrium uses the projected force `max(0, λ − k g)` and its fixed-multiplier tangent. After a converged inner solve, the caller can promote the projected forces to the next multiplier iterate. The operator leaves the input multipliers intact and applies equal and opposite nodal forces. This checkpoint covers small-displacement, frictionless normal enforcement with fixed interfaces. [Augmented operator](../solver/contact_augmented_normal.hpp)
- With a fixed `400 N/mm` penalty on a spring-supported nonmatching patch, penetration decreased from `0.0305046 mm` to `4.77e-10 mm` over 11 equilibrium solves. Total force converged from `31.9907 N` to the analytical `36 N`, with a final nodal multiplier L2 error of `7.08e-8 N`. Acceptance tolerances were `1e-9 mm` and `1e-6 N`. Opening released all multipliers, and the fixed-multiplier tangent matched centered differences within `2.72e-9 N/mm`. The W19D1 rough and tied patch regression passed. [Acceptance check](../tests/check_contact_augmented_normal.cpp), [Augmentation log](../results/w19d2-0nO5Gj/check.log), [Constraint regression](../results/w19d2-0nO5Gj/constraints.log)

  ```bash
  out=results/w19d2-0nO5Gj
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_augmented_normal.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_contact_augmented_normal"
  "$out/check_contact_augmented_normal"
  ```

- Next queued task is W19D3, the assembled mortar multiplier reference.

### 2026-11-21 — W19D3 (accepted)

- Added an assembled CPU normal mortar reference with continuous P1 slave pressure multipliers. It clips the projected Tri3 overlap polygons, integrates the trace products with degree-two quadrature, and returns an MFEM sparse gap operator and integrated reference gap. Its transpose transfers the two sides' physical nodal forces. The reference assumes a fixed active interface of opposing planar faces, uniform reference separation and full slave coverage by a conforming master patch. [Mortar assembly](../solver/contact_mortar.hpp)
- The assembled Tet4 elasticity patch used nonnested 2×2 and 3×3 face subdivisions. The normal saddle-point solve recovered the uniform `12 MPa` pressure with maximum error `2.46e-12 MPa` across 16 multiplier rows. The weak gap L2 norm was `2.19e-18 mm³`. Interface resultants were `+12 N` and `−12 N` with matching support reactions. Net interface force and moment were `5.55e-16 N` and `1.97e-15 N mm`, below the `1e-9` tolerances in their respective units. A missing master face produced the expected coverage diagnostic. [Acceptance check](../tests/check_contact_mortar.cpp), [Mortar log](../results/w19d3-gsotEn/check.log)

  ```bash
  out=results/w19d3-gsotEn
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_mortar.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_contact_mortar"
  "$out/check_contact_mortar"
  ```

- Next queued task is W19D4, device mortar qualification and the backend boundary.

### 2026-11-21 — W19D4 (CUDA run blocked)

- Added an MFEM backend action for the two fixed mortar blocks. The CPU builds overlap polygons, assembles the gap CSR matrix and forms its CSR transpose. The action applies both finalized matrices through MFEM's configured backend and adds the integrated reference gap. The CUDA path uses MFEM's native CSR kernels with GPU sparse-library dispatch disabled. Overlap search, clipping, quadrature, assembly, active-set changes and the coupled saddle-point solve remain on the CPU reference side. [Backend action](../solver/contact_mortar_action.hpp), [CPU assembly](../solver/contact_mortar.hpp)
- The CPU build and the SM 86 executable in CPU mode produced identical results against a host CSR traversal for uniform and nonuniform fields. Maximum errors were `8.67e-19 mm³` in weak gap and zero in force. The uniform traction gave balanced `±12 N` on both refinements. The table counts CSR and vector payload capacities. Allocator overhead and simultaneous host copies are outside these payload counts. [Check source and embedded fixtures](../tests/check_contact_mortar_backend.cpp), [CPU log](../results/w19d4-Yf9Tfa/cpu.log), [CUDA-linked CPU log](../results/w19d4-Yf9Tfa/cuda-cpu-mode.log)

  | Master/slave subdivisions | Forward CSR plus gap | CSR transpose | Both CSR matrices plus gap | Input/output vectors |
  | --- | ---: | ---: | ---: | ---: |
  | 2×2 / 3×3 | 2,140 B | 2,548 B | 4,688 B | 2,656 B |
  | 8×8 / 11×11 | 25,924 B | 29,596 B | 55,520 B | 23,904 B |

- The CUDA run exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice` and zero visible devices. The backend boundary and host payloads are documented. CUDA residual parity and device residency remain unverified, so W19D4 remains unchecked. [Local CUDA log](../results/w19d4-Yf9Tfa/cuda-local.log), [Binary and source checksums](../results/w19d4-Yf9Tfa/host-check.sha256)

  ```bash
  out=results/w19d4-Yf9Tfa
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda > "$out/cuda-host-validation.log" 2>&1
  ```

- The next dependency is the checksummed CUDA host run. Acceptance requires exit 0 and `PASS CUDA assembled mortar residual and storage check`, including the resident CSR and output checks. W20D1 follows acceptance.

### 2026-11-21 — W19D4 (CUDA acceptance)

- Verified all four SHA-256 checksums and ran the exact check on the host RTX 3060 with driver `615.78.08`. Both interface refinements passed the device residency checks for the CSR blocks, reference gap and outputs. The maximum differences against the host CSR reference were `8.68e-19 mm³` for the weak gap and `2.23e-16 N` for force, within `1e-12` in their respective units. The uniform traction gave balanced `±12 N` on both refinements. [Host CUDA log](../results/w19d4-Yf9Tfa/cuda-host-validation.log)
- On the larger interface, the forward CSR plus reference gap used 25,924 payload bytes and both CSR blocks plus gap used 55,520 bytes. I/O vectors used another 23,904 bytes. The qualification covers CUDA application of the assembled blocks. Overlap assembly and the coupled saddle-point solve use the CPU reference path.
- W19D4 is accepted. W20D1, FreeCAD setup for general-contact named sets, pairing suggestions and friction, is next.

### 2026-11-21 — W20D1 (accepted)

- Added the MFEM Solid commands **New contact set**, **Pair contact sets** and **Suggest contact pairs**. Native document objects persist CAD face references, set links, pair search padding and normal penalty. The Property Editor exposes the friction law, Coulomb coefficient and tangential stiffness. Suggestions use padded face boxes on separate CAD objects and omit existing pairs. The user chooses which suggestion to create. IDs use stable document object names. [Document model](../addon/mfem_freecad/general_contact.py), [Commands](../addon/mfem_freecad/gui.py)
- Frictionless pairs export as `surface_pairs` on CPU Tet4. The bridge checks every selected CAD face for exterior volume facets. A Coulomb definition saves and reopens with its parameters and reports that the current surface-pair solver is frictionless if exported for a solve. [Exporter](../addon/mfem_freecad/bridge.py)
- The three-body FreeCAD 1.1.4 check found one expected suggestion at `0.06 mm` and none at `0.04 mm`. CAD links, pair settings and Coulomb values survived FCStd reopen. Switching back to frictionless reproduced the original exported interface. The live command check used scripted dialog responses and actual CAD and tree selection, then saved and reopened a suggested pair and a manually specified pair. Cancellation preserved the document. The legacy contact export and persistence regression passed. [Acceptance check](../tests/check_freecad_general_contact.py), [Headless log](../results/w20d1-vTbhiU/check.log), [Live log](../results/w20d1-vTbhiU/gui.log), [Legacy regression](../results/w20d1-vTbhiU/legacy-contact.log)

  ```bash
  out=results/w20d1-vTbhiU
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_freecad_general_contact.py "$out"
  ```

  The live session loaded the same test with `runpy.run_path` and called `gui(out)` through FreeCAD RPC.

- Next queued task is W20D2, displaying accepted contact results in FreeCAD.

### 2026-11-21 — W20D2 (accepted)

- Added **Contact results** in the MFEM Solid workbench. The read-only task panel reads the solver's latest successful result, selects a contact pair and accepted increment, and displays load factor, minimum gap, maximum pressure, maximum slip and both force vectors. Named pair labels are shown when the document contains them. Slip uses the optional `max_slip_mm` result field. Current frictionless solver output leaves slip unavailable. [Contact results panel](../addon/mfem_freecad/contact_results.py)
- Regenerated the W17D4 CPU result with 66 accepted increments and compared native FreeCAD selector values to JSON within `1e-12` in their respective units. At increment 2 the self-contact pair displayed `−0.06 mm` gap, `1.2 MPa` pressure and opposite `0.537159608 N` force components. Opening displayed zero pressure and force. An explicit optional-slip fixture displayed `0.00625 mm` and excluded a rejected record. The native task panel opened and closed through FreeCAD RPC. [Acceptance check](../tests/check_freecad_contact_results.py), [Solver result](../results/w20d2-CM5CKy/solver-result.json), [Selected GUI values](../results/w20d2-CM5CKy/selected-values.json), [Live log](../results/w20d2-CM5CKy/gui.log)

  ```bash
  out=results/w20d2-CM5CKy
  prior=results/w17d4-M44Yxo
  "$prior/build/mfem-solid" "$prior/contact/job.json" "$out/solver-result.json"
  ```

  The live FreeCAD check loaded `tests/check_freecad_contact_results.py` with `runpy.run_path` and called `gui` with the absolute result and output paths.

- Next queued task is W20D3, Hertz and sliding refinement studies.

### 2026-11-21 — W20D3 (accepted)

- The standalone CPU Hertz benchmark solves the frictionless normal pressure of an elastic half-space indented by a rigid paraboloid. It integrates the Boussinesq compliance over square cells and solves for a nonnegative pressure with a normal penalty of `40 E*/h`. The analytical references for `R = 10 mm`, `E* = 1,000 MPa` and indentation `0.1 mm` are a `1 mm` contact radius, `63.661977 MPa` peak pressure, `133.333333 N` integrated load and zero penetration. Pressure error is relative discrete L2 over all cell centers. All equilibrium residuals were at most `1e-10 mm`. The finest grid passed limits of `1%` for pressure L2, `0.2%` each for peak and load, and `1e-4 mm` for penetration. Peak and load errors were slightly higher on the middle grid. [Half-space formulation](https://www.ispms.ru/journal/arkhiv-nomerov/413/2061/), [Hertz check](../tests/check_contact_hertz_refinement.py), [Hertz log](../results/w20d3-eepUS9/hertz.log)

  | Cells per axis | Peak pressure (MPa) | Integrated load (N) | Max penetration (mm) | Relative L2 pressure error |
  | ---: | ---: | ---: | ---: | ---: |
  | 17 | 63.602918 | 133.240435 | 2.80601e-4 | 1.91317% |
  | 33 | 63.597841 | 133.230492 | 1.44540e-4 | 1.91152% |
  | 65 | 63.617946 | 133.280800 | 7.34054e-5 | 0.475045% |

- The fixed-frame CPU sliding patch uses the existing Coulomb return map. It integrates a quadratic tangential motion over a unit-square interface through four forward increments and four reverse increments. The prescribed normal gap gives `8 MPa` and `8 N` on every grid within `1e-12` in their respective units. The penetration decreases with the imposed inverse-penalty gap. For coefficient `0.5` and tangential stiffness `512 MPa/mm`, piecewise analytical integrals give slave shear forces of `−2.491505533 N` at peak motion and `+1.241827800 N` after reversal, and cumulative dissipation of `0.01647261302 N mm`. All increments had nonnegative dissipation. The 96-strip errors passed `5e-4 N` in shear and `5e-6 N mm` in dissipation. The existing coupled friction tangent and dissipative solve check also passed. [Sliding check](../tests/check_contact_sliding_refinement.cpp), [Sliding log](../results/w20d3-eepUS9/sliding.log), [Friction tangent log](../results/w20d3-eepUS9/friction-tangent.log)

  | Strips | Max penetration (mm) | Max shear force error (N) | Dissipation (N mm) | Dissipation error (N mm) |
  | ---: | ---: | ---: | ---: | ---: |
  | 12 | 2.66667e-3 | 7.23181e-3 | 0.01633425112 | 1.38362e-4 |
  | 24 | 1.33333e-3 | 1.90990e-3 | 0.01644099200 | 3.16210e-5 |
  | 48 | 6.66667e-4 | 5.16809e-4 | 0.01646436585 | 8.24717e-6 |
  | 96 | 3.33333e-4 | 5.52542e-5 | 0.01647115306 | 1.45996e-6 |

  ```bash
  out=$(mktemp -d results/w20d3-XXXXXX)
  python tests/check_contact_hertz_refinement.py > "$out/hertz.log" 2>&1
  c++ -std=c++17 -Wall -Wextra -Werror -O2 -Isolver \
    tests/check_contact_sliding_refinement.cpp -o "$out/check_sliding" &&
    "$out/check_sliding" > "$out/sliding.log" 2>&1
  c++ -std=c++17 -Wall -Wextra -Werror -O2 -Isolver \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_contact_friction_tangent.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_friction_tangent" &&
    "$out/check_friction_tangent" > "$out/friction-tangent.log" 2>&1
  ```

- The studies cover the standalone CPU half-space benchmark and the CPU contact-point law. The integrated surface-pair CLI remains frictionless. The next queued task is W20D4, the CPU/CUDA multi-body self-contact and frictional reversal regression.

### 2026-11-21 — W20D4 (blocked)

- Added a regression using the existing Tet4 two-pair and folded-solid fixtures. It runs the prescribed closing motion before and after a common translation and a rotation about the y axis. The fresh CPU CLI reported `Device configuration: cpu` and `device: cpu`. Subtracting support reactions from otherwise identical contact-disabled solves independently verified each interface force and the total assembly balance. The maximum side and assembly imbalances were `3.55e-15 N` and `3.50e-15 N`, respectively, against `1e-9 N`. At load factor `0.99` each interface retained three active points. Rotation errors were `2.36e-15 N` in force, `3.54e-16 mm` in gap and `7.11e-15 MPa` in pressure against limits of `1e-9 N`, `1e-10 mm` and `1e-9 MPa`. At the original factor `1`, the strict gap test counted three versus four self-contact points near the zero-gap switch, with force parity within `1.65e-15 N`. The 66-increment restart and cutback regression also passed on the fresh build. [Regression](../tests/check_multibody_contact_regression.py), [CPU results](../results/w20d4-akBFTz/assembly.log), [Threshold probe](../results/w20d4-akBFTz/assembly-switch.log), [Restart results](../results/w20d4-akBFTz/restart.log)
- CPU friction transport passed rigid rotation and facet change within `6.67e-16 MPa`, against `1e-13 MPa`. The standalone CPU Newton/GMRES friction patch passed forward and reverse sliding with dissipation of `0.102344 N mm` and `0.0921484 N mm`. The SM 86 friction binary in host mode matched force, plastic slip and committed history exactly across reversal, opening and reclosure. The standalone curved normal binary in host mode matched the CPU active set, force, tangent and spring-supported solution. Those host invocations ran on CPU. [Transport](../results/w20d4-akBFTz/transport.log), [Friction solve](../results/w20d4-akBFTz/tangent.log), [Friction host mode](../results/w20d4-akBFTz/friction-host.log), [Normal host mode](../results/w20d4-akBFTz/normal-host.log)
- Both fresh SM 86 binaries returned exit `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice` and zero visible devices. A fresh SM 86 CLI build reported `cuda_compiled: true` and rejected the same assembly with exit `2` and `Tet4 surface_pairs contact requires the CPU backend`. Its contact adapter assembles frictionless normal forces and has no tangential history. The standalone CUDA checks cover a nonmatching Tri6 normal pair and a 257-point local Coulomb batch. An end-to-end regression on one multi-body self-contact and frictional reversal case still requires an integrated frictional assembly and its CUDA dispatch. W20D4 stays unchecked. [CUDA CLI capabilities](../results/w20d4-akBFTz/cuda-capabilities.json), [CUDA assembly probe](../results/w20d4-akBFTz/cuda-cli-assembly.result.json), [Normal CUDA log](../results/w20d4-akBFTz/normal-cuda-local.log), [Friction CUDA log](../results/w20d4-akBFTz/friction-cuda-local.log), [CLI backend guard](../solver/main.cpp#L426), [CPU adapter](../solver/tet4_surface_contact.hpp#L8)

  ```bash
  out=results/w20d4-akBFTz
  PYTHONDONTWRITEBYTECODE=1 python tests/check_multibody_contact_regression.py "$out/build/mfem-solid" "$out/assembly"
  PYTHONDONTWRITEBYTECODE=1 python tests/check_surface_contact_restart.py "$out/build/mfem-solid" "$out/restart"
  "$out/build-cuda/mfem-solid" --capabilities
  "$out/build-cuda/mfem-solid" "$out/assembly/cuda-assembly.job.json" "$out/cuda-cli-assembly.result.json"
  ```

- On the CUDA host, the checksummed binaries can verify the standalone stages. Each needs exit `0` and its `PASS CUDA` line. Assembly acceptance still needs force balance, objective motion and actual stage backends on the same integrated fixture.

  ```bash
  out=results/w20d4-akBFTz
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_normal_cuda" cuda > "$out/normal-cuda-host-validation.log" 2>&1 &&
    "$out/check_friction_cuda" cuda > "$out/friction-cuda-host-validation.log" 2>&1
  ```

### 2026-11-21 — W20D4 (standalone CUDA checks passed)

- Verified all 13 recorded SHA-256 checksums and ran both standalone checks on the host RTX 3060. Curved normal contact matched CPU active sets, with maximum normalized force and tangent errors of `1.36e-14` and `2.78e-14`. The spring-supported case converged in four Newton updates on both backends with a `1.39e-17 mm` displacement difference. The local Coulomb batch passed all history transitions, with a maximum force difference of `8.88e-16 N`, zero plastic slip difference and a maximum history difference of `3.47e-18 mm`. [Normal CUDA log](../results/w20d4-akBFTz/normal-cuda-host-validation.log) · [Friction CUDA log](../results/w20d4-akBFTz/friction-cuda-host-validation.log)
- W20D4 remains open. The next implementation must connect spatial friction and committed slip history to the nonlinear assembly and enable its CUDA solve path. Acceptance then requires the same integrated multi-body self-contact and reversal case on both backends.

### 2026-11-21 — W20D4 (integrated CPU checks passed)

- The CPU nonlinear Tet4 `surface_pairs` path accepts optional `friction: {"coefficient": 0.5, "tangential_stiffness_MPa_per_mm": 512}` on an explicit pair. Existing pairs remain frictionless by default. The spatial law follows the prior master material point for each slave quadrature sample, transports elastic slip into the current frame and scatters equal and opposite normal and tangential forces to both faces. Closure initializes elastic slip. Opening clears elastic slip and preserves accumulated plastic slip, reported as the pair's `max_slip_mm`. Newton retains the existing analytical normal tangent and uses a centered directional difference of the tangential force with history held fixed. [Pair reader](../solver/job_reader.hpp), [Spatial law and checkpoint state](../solver/tet4_contact_friction.hpp), [Tet4 assembly](../solver/tet4_surface_contact.hpp)
- Newton evaluations leave history unchanged. A converged subincrement supplies the history for the next subincrement. Failure or cancellation rolls back the scheduled increment, and the accepted displacement and Coulomb state are stored together in the checkpoint. The test rejected a scheduled endpoint after accepting a cutback subincrement and found identical prior displacement, accepted history and slip state. Interruption during the forward-load hold and restart through reversal matched the uninterrupted result apart from wall time and produced a byte-identical final checkpoint. Missing and malformed Coulomb state failed restart validation. The frictionless assembly, 66-increment cutback/restart, legacy checkpoint identity and pair reader checks passed. [CPU friction regression](../results/w20d4-cpu-G8t7Sm/friction.log), [Rejected increment log](../results/w20d4-cpu-G8t7Sm/friction/rollback-failed.log), [Frictionless assembly](../results/w20d4-cpu-G8t7Sm/frictionless.log), [Frictionless restart](../results/w20d4-cpu-G8t7Sm/restart.log), [Checkpoint identity](../results/w20d4-cpu-G8t7Sm/identity.log), [Pair reader](../results/w20d4-cpu-G8t7Sm/reader.log)
- The integrated CPU fixture includes two separate-body pairs and a folded self-contact surface. The frictional pair's slave shear changed from `−0.1116225 N` to `+0.0226875 N`, with final accumulated slip `0.03602421875 mm`. Maximum errors against the analytical force and slip were `1.68e-16 N` and `1.01e-15 mm`, against `1e-10 N` and `1e-12 mm`. The force error after rotating and translating the fixture was `2.96e-15 N`, and the maximum independent reaction balance error was `1.25e-16 N`, against `1e-9 N` for each. With one free tangential DOF, friction changed the converged displacement by `2.91e-5 mm`. [Regression source](../tests/check_multibody_contact_friction.py), [Integrated fixture](../results/w20d4-cpu-G8t7Sm/friction/friction.job.json), [CPU reference](../results/w20d4-cpu-G8t7Sm/friction/friction.json)

  ```bash
  out=results/w20d4-cpu-G8t7Sm
  cmake -S . -B "$out/build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DMFEM_DIR="$PWD/deps/mfem-build-cpu"
  cmake --build "$out/build" -j 2
  PYTHONDONTWRITEBYTECODE=1 python tests/check_multibody_contact_friction.py "$out/build/mfem-solid" "$out/friction"
  ```

- W20D4 stays unchecked. For CUDA assembly, wire Tet4/Tri3 candidate selection and spatial force/tangent scatter into the nonlinear CUDA solve, retaining the slave sample IDs, master anchors and accepted/subincrement history protocol. The host-qualified Tri6 normal and local Coulomb batches are component evidence. Run the [checksummed CPU reference fixtures](../results/w20d4-cpu-G8t7Sm/cpu-reference.sha256) with `device: "cuda"` on the CUDA host, including the rotated case, the free tangential DOF and the interrupted run through reversal. Compare accepted active counts, forces, gaps, slip and final displacement with CPU, and record actual backends for search, projection, normal and friction residual, tangent and Krylov solve. Use `1e-9 N` for force and balance, `1e-10 mm` for gap and displacement, and `1e-12 mm` for slip. Confirm rejected subincrements preserve history on both backends before checking the box.

### 2026-11-21 — W20D4 (integrated CUDA Coulomb build staged)

- The nonlinear Tet4 CLI now accepts `device: "cuda"` for Tri3 surface pairs in a CUDA build. It packs active samples from the shared spatial geometry into the existing W18D4 CUDA Coulomb batch for the residual and the tangential force samples used in the tangent action. The host retains sample IDs, master anchors and committed history. A batch reads a copy of committed state and returns separate trial data. Newton evaluations, accepted subincrements, cutback and checkpoint restart use the existing CPU state protocol. Frictionless pairs issue no Coulomb batches. [Adapter](../solver/tet4_surface_contact.hpp), [Batch wiring](../solver/tet4_contact_cuda.cuh)
- A completed solve reports `stage_backends` and `contact_cuda_batches` for the integrated path. On CUDA, MFEM bulk residual and tangent kernels and Krylov vector operations use the device, and the Coulomb return map runs in device batches. Candidate search, facet projection, normal contact residual and tangent, anchor transport, spatial force scatter, tangential differencing, history commits, and Newton and Krylov control remain on the host. Stages with no work report `not_run` where applicable. The free tangential DOF check requires successful device batches for both residual and tangent sample evaluations. [Regression](../tests/check_multibody_contact_friction.py)
- Fresh CPU and SM 86 CLI builds succeeded. Running both binaries explicitly in CPU mode produced zero differences in the compared fields across the six integrated cases. The frictionless assembly, restart and checkpoint identity checks also passed. The local CUDA attempt failed before the solve with `CUDA requested but no usable CUDA device/driver was found`. No integrated CUDA kernel execution was observed locally. W20D4 stays unchecked. [CPU log](../results/w20d4-cuda-38JVPH/cpu.log), [CUDA-linked CPU log](../results/w20d4-cuda-38JVPH/cuda-binary-cpu.log), [CUDA capabilities](../results/w20d4-cuda-38JVPH/cuda-capabilities.json), [Local CUDA result](../results/w20d4-cuda-38JVPH/cuda-local/friction.json)
- Run the exact staged check on the CUDA host. It exercises reversal, folded self-contact, rigid rotation, the free tangential DOF, opening and reclosure, failed cutback, same-backend restart and restart from the CPU forward-hold checkpoint. The parity limits are `1e-9 N` for force and reaction balance, `1e-10 mm` for gap and displacement, `1e-9 MPa` for pressure and `1e-12 mm` for slip. Active counts, checkpoint sample IDs and anchor facet IDs must match. Acceptance needs exit `0`, `PASS integrated CUDA Coulomb reversal, balance, objectivity, rollback and restart`, and a free-DOF stage report with nonzero residual and tangent sample batch counts. This check qualifies the integrated path with the listed host stages. [Host manifest](../results/w20d4-cuda-38JVPH/host-check.sha256)

  ```bash
  out=results/w20d4-cuda-38JVPH
  sha256sum -c "$out/host-check.sha256" &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_multibody_contact_friction.py \
      "$out/build-cuda/mfem-solid" "$out/cuda-host" --device cuda --cpu-reference "$out/cpu" \
      > "$out/cuda-host-validation.log" 2>&1
  ```

### 2026-11-21 — W20D4 (integrated CUDA acceptance)

- Verified all 27 SHA-256 checksums and ran the staged integrated check on the host RTX 3060 with driver `615.78.08`. The fixture passed multi-body and folded self-contact, reversal, rigid-motion objectivity, opening and reclosure, cutback rollback, same-backend restart and restart from the CPU checkpoint. The largest force difference against CPU was `1.81e-14 N`, and the largest displacement difference was `3.47e-18 mm`. Gap, pressure and slip matched exactly in the compared results. Maximum independent imbalance was `1.25e-16 N`, and the rigid-motion force error was `2.96e-15 N`. These satisfy the checkpoint limits. [Integrated CUDA validation log](../results/w20d4-cuda-38JVPH/cuda-host-validation.log)
- The free tangential DOF case recorded 13 CUDA Coulomb residual batches and 36 CUDA tangent-sample batches. Bulk force and tangent kernels and Krylov vectors used CUDA. Contact search, projection, normal contact, anchor transport, force scatter, tangent differencing, history commit and iteration control used CPU. This is a hybrid solver result for the qualified Tet4/Tri3 fixture.
- W20D4 is accepted. W21D1, the material-point state layout and rollback check, is next.

### 2026-11-21 — W21D1 (CPU and debug-device checks passed, CUDA run pending)

- Added a material point state buffer with element-major offsets, local quadrature slots and contiguous state components. The layout supports different point counts per element, including zero. MFEM supplies host and device views over separate accepted and trial buffers. An increment starts from accepted values, trial resets can discard Newton candidates, and only a successful callback publishes the trial. The versioned JSON payload saves accepted values and layout only. Restore checks offsets, component count and finite values before writing the accepted buffer. This prepares the state API for constitutive updates. [State layout](../solver/material_point_state.hpp)
- The focused check exercised four elements with point counts `[2, 0, 1, 2]` and seven components per point. Inside the existing displacement increment transaction, a rejected update wrote its trial buffer and left all 35 accepted material values byte-identical in the serialized payload. Accepted displacement, load, increment count and cache also stayed intact. A retry and a JSON restore reproduced the same final payload. Invalid layouts and non-finite values were rejected without changing state. CPU and MFEM debug-device modes produced identical payloads. The debug run used separate debug host and device memory on CPU. The legacy increment check passed. [Focused check](../tests/check_material_point_state.cpp), [CPU log](../results/w21d1-SY8axp/cpu.log), [Debug-device log](../results/w21d1-SY8axp/debug.log), [Legacy increment log](../results/w21d1-SY8axp/increment.log)

  ```bash
  out=results/w21d1-SY8axp
  "$out/check_cpu" cpu
  "$out/check_cpu" debug
  "$out/check_increment_state"
  ```

- The SM 86 check compiled and passed in debug mode. Its CUDA run returned exit `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0`. W21D1 stays unchecked pending a device run. The staged check verifies CUDA residency for the offsets and separate accepted and trial values, executes the same update on CUDA and checks exact serialization and rollback. Acceptance requires exit `0`, the CUDA PASS line and a byte-identical payload against the CPU reference. W21D2 follows acceptance. [Local CUDA log](../results/w21d1-SY8axp/cuda-local.log), [Host manifest](../results/w21d1-SY8axp/host-check.sha256)

  ```bash
  set -o pipefail
  out=results/w21d1-SY8axp
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'PASS cuda material point serialization and rejected increment rollback' "$out/cuda-host-validation.log" &&
    rg '^Accepted payload ' "$out/cuda-host-validation.log" | cmp "$out/reference-payload.txt" -
  ```

### 2026-11-21 — W21D1 (CUDA acceptance)

- Verified all six SHA-256 checksums and ran the staged check on the host RTX 3060 with driver `615.78.08`. The test reported CUDA device and memory execution and passed the device residency assertions for offsets and separate accepted and trial buffers. The rejected increment preserved all 35 accepted material values and the accepted displacement, load and increment count. The accepted CUDA payload matched the CPU reference byte for byte after retry and restore. [Host CUDA log](../results/w21d1-SY8axp/cuda-host-validation.log)
- W21D1 is accepted. W21D2, the small-strain J2 return map with isotropic hardening, is next.

### 2026-11-21 — W21D2 (accepted)

- Added a CPU material-point small-strain J2 radial return with linear isotropic hardening. It reuses the isotropic elastic law and the tensor ordering `[xx, yy, zz, xy, xz, yz]`. The trial yields when `q_trial > σ_y0 + H α`. The equivalent plastic strain increment is the overstress divided by `3G + H`. The update preserves mean stress and returns trial stress and seven state components without mutating the committed input. [Implementation](../solver/small_strain_j2.hpp), [Radial-return formulation](https://mooseframework.inl.gov/moose/source/materials/IsotropicPlasticityStressUpdate.html)
- The uniaxial-stress check used `E = 210,000 MPa`, `ν = 0.3`, `σ_y0 = 250 MPa` and `H = 1,800 MPa`. The scalar reference uses `σ = E(ε − εp)` with `εp = max(0, (Eε − σ_y0)/(E + H))` during loading and the peak plastic strain during elastic unloading. Across 11 points, the maximum stress and plastic strain errors were `1.56e-13 MPa` and `1.73e-18` against tolerances of `1e-9 MPa` and `1e-13`. Peak stress was `262.152975 MPa` at strain `0.008`. Unloading had slope `210,000 MPa`, preserved the plastic state and crossed zero stress at residual strain `0.00675165250236`. The pure-shear checks passed with hardening and perfect plasticity, preserving the applied hydrostatic stress. The W21D1 CPU rollback check also passed. [Acceptance check](../tests/check_small_strain_j2.cpp), [Curve and error log](../results/w21d2-yYDNtS/j2.log), [State regression](../results/w21d2-yYDNtS/material-state.log)

  ```bash
  out=results/w21d2-yYDNtS
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_small_strain_j2.cpp -o "$out/check_j2"
  "$out/check_j2"
  ```

- Next is W21D3, the consistent tangent and structural iteration check.

### 2026-11-21 — W21D3 (accepted)

- Added the CPU J2 stress tangent action at fixed committed state. It differentiates the pressure, return radius and deviatoric direction using the same trial stress and yield predicate as the return map. The exact-yield branch uses the elastic tangent. A six-component centered difference at a plastically preloaded point gave relative tensor-norm errors of `3.36e-7` at perturbation `1e-5` and `3.37e-11` at `1e-7`. Elastic unloading gave `1.51e-12` at `1e-7`. Both fine checks passed `1e-8`, with the two perturbations confirmed on the intended branch. [Tangent implementation](../solver/small_strain_j2.hpp), [Radial-return tangent reference](https://mooseframework.inl.gov/docs/doxygen/modules/classRadialReturnStressUpdateTempl.html)
- The standalone CPU structural fixture uses one right Tet4 with two free vertex translations, four force-controlled increments and one quadrature state. It enters plastic flow, changes the shear load direction, then unloads. Newton used `1, 2, 2, 2` updates. The direction change reduced the residual norm from `843.93 N` to `12.88 N` and then `4.88e-13 N` against a `1e-10 N` target. Against the independent stress-controlled pure-shear solution, maximum displacement and plastic state errors were `1.03e-15 mm` and `5.92e-17`, within `1e-11 mm` and `1e-12`. The W21D2 loading/unloading and W21D1 CPU rollback checks passed. [Structural and derivative check](../tests/check_small_strain_j2_tangent.cpp), [Iteration log](../results/w21d3-6cVTMS/tangent.log), [Return-map regression](../results/w21d3-6cVTMS/j2.log), [State regression](../results/w21d3-6cVTMS/material-state.log)

  ```bash
  out=results/w21d3-6cVTMS
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_small_strain_j2_tangent.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_tangent"
  "$out/check_tangent"
  ```

- Next is W21D4, kinematic hardening and cyclic reversal.

### 2026-11-21 — W21D4 (accepted)

- Added optional linear Prager kinematic hardening to the CPU small-strain J2 material point. The yield surface translates by the backstress `β = (2/3) C dev(εp)`, reconstructed from accepted plastic strain. The existing seven-component state layout is sufficient when the material history starts from the virgin state. The return map uses `3G + H + C` and the consistent tangent differentiates both the yield-radius change and the backstress translation. The default is `C = 0`. [Implementation](../solver/small_strain_j2.hpp), [Cyclic hardening reference](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEMATRefMap/simamat-c-hardening.htm)
- Checked tension, elastic unloading, reverse yield, compressive plastic flow and tensile reloading against a scalar uniaxial stress solution. The combined model used `E = 210,000 MPa`, `ν = 0.3`, `σ_y0 = 250 MPa`, `H = 1,800 MPa` and `C = 14,000 MPa`. A purely isotropic model with the same total hardening matched the initial peak of `350.062002 MPa` at strain `0.008`. The combined model yielded in reverse at `−172.736935 MPa` versus `−350.062002 MPa` for the matched isotropic model, a Bauschinger shift of `177.325066 MPa`. Plastic strain stayed fixed before reverse yield, decreased after it, and changed sign in compression. Across both cycles, maximum stress and state errors were `5.68e-13 MPa` and `1.73e-17`, within `1e-9 MPa` and `1e-13`. The largest reverse tangent relative error was `4.99e-10`, within `1e-8`. The W21D2 return-map and W21D3 tangent and Tet4 iteration logs matched their baselines byte for byte. [Acceptance check](../tests/check_small_strain_j2_cyclic.cpp), [Cyclic results](../results/w21d4-0HeEMa/cyclic.log), [Return-map regression](../results/w21d4-0HeEMa/j2.log), [Tangent regression](../results/w21d4-0HeEMa/tangent.log)

  ```bash
  out=results/w21d4-0HeEMa
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_small_strain_j2_cyclic.cpp -o "$out/check_cyclic"
  "$out/check_cyclic"
  ```

- Next is W22D1, finite-strain J2 kinematics and state update.

### 2026-11-21 — W22D1 (accepted)

- Added a standalone CPU material point with multiplicative J2 plasticity, quadratic Hencky elasticity and linear isotropic hardening. The committed state contains the six components of the reference inverse plastic metric `Cp⁻¹ = Fp⁻¹ Fp⁻ᵀ` and the accumulated equivalent plastic strain. A virgin point starts with an identity metric and zero accumulated strain. The trial elastic metric is `F Cp⁻¹ Fᵀ`. MFEM's 3×3 eigensystem supplies principal elastic logarithmic strains for the existing radial return. The update returns spatial Kirchhoff stress and pulls the exponentiated elastic metric back to the reference frame. The flow is traceless. The update checks the unscaled plastic determinant within `1e-10` before removing roundoff drift. Elastic trials preserve the committed state exactly. [Implementation](../solver/finite_strain_j2.hpp), [Multiplicative return-map formulation](https://doi.org/10.1016/0045-7825%2892%2990123-2)
- Two separately committed three-increment histories used the same nonproportional deformation path with alternating superposed rotations. The largest Kirchhoff stress covariance error was `6.55e-11 MPa` against `1e-8 MPa`. Inverse plastic metric and accumulated strain differences were at most `5.55e-16` and `2.22e-16` against `1e-12` and `1e-13`. The maximum `|det(Cp⁻¹) − 1|` was `7.77e-16` against `1e-12`. An independent coaxial log-stretch reference, with and without an added volumetric stretch, matched stress and metric within `1.69e-11 MPa` and `4.44e-16`. The test also passed virgin rotation, elastic unloading and rejection of inverted deformation and inadmissible plastic metrics. The W21D4 cyclic and W21D1 CPU rollback regressions passed. [Acceptance check](../tests/check_finite_strain_j2.cpp), [Finite-strain log](../results/w22d1-nkx0KY/finite-j2.log), [Cyclic regression](../results/w22d1-nkx0KY/cyclic.log), [State regression](../results/w22d1-nkx0KY/material-state.log)

  ```bash
  out=results/w22d1-nkx0KY
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu \
    -isystem deps/mfem tests/check_finite_strain_j2.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_finite_j2"
  "$out/check_finite_j2"
  ```

- Next is W22D2, the finite-strain CPU tangent and structural reference.

### 2026-11-21 — W22D2 (accepted)

- Added the CPU directional derivative of first Piola stress with the committed plastic state held fixed. It shares the elastic metric and eigensystem with the return map, applies the Fréchet derivative of the logarithm with its repeated-eigenvalue limit, reuses the small-strain J2 tangent in the principal basis and differentiates the pullback `P = τ F⁻ᵀ`. [Implementation](../solver/finite_strain_j2.hpp), [Matrix-function derivative reference](https://epubs.siam.org/doi/10.1137/1.9780898717778)
- At a plastically preloaded, noncoaxial state, centered differences gave relative Frobenius errors of `1.28e-6`, `1.28e-8` and `4.11e-10` for perturbations `1e-3`, `1e-4` and `1e-5`. Repeated plastic stretches and the virgin elastic identity gave `9.66e-10` and `1.74e-10` at perturbation `1e-6`. The fine checks passed `1e-8`. Each difference pair stayed on its intended yield branch. [Acceptance check](../tests/check_finite_strain_j2_tangent.cpp), [Derivative log](../results/w22d2-LnkruH/tangent.log)
- The standalone CPU right Tet4 fixture used a single free axial DOF and four dead-load increments through elastic loading, plastic loading and elastic unloading. An independent scalar coaxial solution supplied the loads and expected displacement and state. Newton used `3, 5, 4, 4` updates and ended below `1e-8 N` on each increment. Maximum displacement and state errors were `3.22e-15 mm` and `4.44e-16`, within `1e-11 mm` and `1e-12`. The W22D1 objectivity and plastic-volume regression log matched byte for byte. [Iteration log](../results/w22d2-LnkruH/tangent.log), [Kinematics regression](../results/w22d2-LnkruH/finite-j2.log)

  ```bash
  out=results/w22d2-LnkruH
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu \
    -isystem deps/mfem tests/check_finite_strain_j2_tangent.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_tangent"
  "$out/check_tangent"
  ```

- Next is W22D3, the CUDA return and tangent actions with unloading and restart parity.

### 2026-11-21 — W22D3 (CPU and debug-device parity passed, CUDA run pending)

- Added a batched finite-strain J2 update and first Piola tangent action for CUDA using MFEM's device-capable 3×3 eigensystem. It takes point-major, column-major deformation gradients and directions, per-point material parameters, and separate seven-component accepted and trial buffers. It returns Kirchhoff stress, the tangent action, and elastic, hardening and cumulative dissipated energy densities per reference volume. The CPU material-point implementation supplies the reference. [Device implementation](../solver/finite_strain_j2_device.hpp), [CPU reference](../solver/finite_strain_j2.hpp)
- The 257-point check covered heterogeneous material parameters, repeated stretches, noncoaxial reloading, and elastic unloading after a disk checkpoint. It also rejected an inverted point in a batch that wrote other trial rows, preserving the accepted state. On CPU and MFEM debug-device, the maximum errors against the CPU reference were `1.39e-10 MPa` in Kirchhoff stress, `4.47e-14` relative L2 in the tangent, `8.88e-16` in state, and `1.83e-13 MPa` in energy density. On unload, point 0's elastic energy fell from `111.61575218 MPa` to `0.1875 MPa` while hardening and dissipation stayed at `3.60455344 MPa` and `14.55567384 MPa`. All accepted state values and energies matched exactly across uninterrupted and restored runs on each tested backend. The CPU and debug-device checkpoint files also matched byte for byte. W22D2's CPU tangent regression log matched its baseline. [Acceptance check](../tests/check_finite_strain_j2_device.cpp), [CPU log](../results/w22d3-jM6YvF/cpu.log), [Debug-device log](../results/w22d3-jM6YvF/debug.log), [CPU tangent regression](../results/w22d3-jM6YvF/cpu-reference-regression.log)
- The SM 86 check compiled and passed in MFEM debug-device mode using CPU execution and separate debug host/device memory. Its CUDA invocation exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0`. W22D3 stays unchecked pending the exact host CUDA run. The host check asserts CUDA residency for parameters, deformations, directions, accepted and trial buffers, and results. It requires exit `0`, the CUDA PASS line, and errors within `1e-7 MPa` for stress, `1e-8` relative L2 for tangent, `1e-11` for state and `1e-9 MPa` for energy density. W22D4 follows acceptance. [CUDA-linked debug run](../results/w22d3-jM6YvF/cuda-linked-debug.log), [Local CUDA log](../results/w22d3-jM6YvF/cuda-local.log), [Host manifest](../results/w22d3-jM6YvF/host-check.sha256)

  ```bash
  out=results/w22d3-jM6YvF
  "$out/check_cpu" cpu "$out/cpu-checkpoint.json"
  "$out/check_cpu" debug "$out/debug-checkpoint.json"
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda "$out/cuda-host-checkpoint.json" > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'PASS cuda finite-strain J2 state, tangent and energy through unloading and restart' "$out/cuda-host-validation.log"
  ```

### 2026-11-21 — W22D3 (CUDA acceptance)

- Verified all eight recorded SHA-256 checksums and ran the 257-point check on the host RTX 3060 with driver `615.78.08`. CUDA residency, rejected-batch rollback and exact same-backend restart all passed. Maximum differences from the CPU reference were `2.36e-10 MPa` in Kirchhoff stress, `4.82e-14` relative L2 in tangent action, `8.88e-16` in state, and `5.12e-13 MPa` in energy density. All passed the checkpoint tolerances. [CUDA validation log](../results/w22d3-jM6YvF/cuda-host-validation.log) · [CUDA material checkpoint](../results/w22d3-jM6YvF/cuda-host-checkpoint.json)
- W22D3 is accepted for the batched material-point operator. W22D4, the integrated multi-material Tet10 frictional assembly check, is next.

### 2026-11-21 — W22D4 (blocked at nonlinear Tet10 integration)

- Added a gate fixture with two curved Tet10 bodies, distinct material regions, one free tangential midside DOF, and a 13-increment close, slide, reverse, open and reclose schedule. Both element maps passed geometry validation at the prescribed endpoint poses. The standalone curved normal-contact probe imposed the nominal rigid motion on the free DOF. At peak closure it found 25 active samples, `8.177917631 N` upward slave force and `0.2819360923 N mm` normal penalty energy. Opening gave zero force and penalty energy. Reclosure gave `4.561923875 N` and `0.08788412254 N mm`. Net pair-force imbalance was at most `2.23e-15 N` against `1e-10 N`. These are prescribed-pose normal-contact diagnostics. [Gate fixture](../tests/fixtures/curved_tet10_frictional_gate_v2.json), [Geometry check](../tests/check_curved_tet10_gate_geometry.cpp), [Force and penalty energy log](../results/w22d4-nXUKo1/geometry.log)
- A fresh CPU CLI rejected the combined fixture with exit `2` and `contact.pairs[0].friction: expected a Coulomb control object on Tet4`. Separate probes on the same mesh also exited `2` with `load_steps requires the nonlinear Tet4 solver (schema_version 1)`, `Tet10 linear elasticity does not support contact`, and `Checkpoints require the nonlinear Tet4 solver (schema_version 1)`. A proposed per-region Neo-Hookean selector received `unknown linear material model: neo_hookean`. The linear control converged on CPU. The freshly built standalone Tet10 Neo-Hookean force and tangent check passed. Prior CUDA acceptance covers the Tet4 Coulomb solve and the finite-strain J2 material-point batch. [Full rejection](../results/w22d4-nXUKo1/full.result.json), [Load steps](../results/w22d4-nXUKo1/load-steps.result.json), [Normal contact](../results/w22d4-nXUKo1/normal-contact.result.json), [Checkpoint](../results/w22d4-nXUKo1/checkpoint.result.json), [Material dispatch](../results/w22d4-nXUKo1/material-dispatch.result.json), [Linear control](../results/w22d4-nXUKo1/linear-control.result.json), [Neo-Hookean check](../results/w22d4-nXUKo1/neo-hookean.log), [Tet4 CUDA contact](../results/w20d4-cuda-38JVPH/cuda-host-validation.log), [CUDA J2 batch](../results/w22d3-jM6YvF/cuda-host-validation.log)

  ```bash
  out=results/w22d4-nXUKo1
  fixture=tests/fixtures/curved_tet10_frictional_gate_v2.json
  "$out/check_geometry" "$fixture"
  "$out/build/mfem-solid" "$fixture" "$out/full.result.json"
  ```

- W22D4 and the first roadmap gate remain open. The first dependency is a nonlinear Tet10 CPU CLI route with per-region hyperelastic or plastic internal forces, accepted load increments and checkpoint state. Then attach curved Tri6 Coulomb residual and tangent assembly with committed history, record accepted reactions, work, stored energy and dissipation, and run the fixture against an independent force and energy reference. Gate acceptance also requires a FreeCAD adaptive run and qualification of the same case on the CUDA host with actual stage backends. The current CLI produced no coupled force or energy history.

### 2026-11-21 — W22D4 (nonlinear Tet10 CPU slice verified)

- Opt in with `"analysis": "nonlinear_neo_hookean"` on a schema v2 Tet10 CPU job. Region entries use `young_modulus` and `poisson_ratio` and accept `"model": "neo_hookean"`, the default material for this route. The solver reuses the W11D1 assembled compressible Neo-Hookean residual and tangent with constrained GMRES corrections and a Newton line search. It accepts nodal loads, prescribed displacement, load curves and adaptive increments. It rejects CUDA, contact, surface loads, body acceleration and other constitutive selectors for this route. The v2 linear and Tet4 dispatch defaults remain intact. [Reader](../solver/job_reader.hpp), [CPU solve](../solver/tet10_nonlinear_solve.hpp), [CLI dispatch](../solver/main.cpp)
- The no-contact fixture has two Tet10 regions with different elastic coefficients and nonzero prescribed translations. Constant Piola traction supplied independent nodal loads. Across 70 accepted increments through reversal, the maximum force/reaction error was `6.82e-12 N` against `1e-7 N` and the maximum final nodal displacement error was `4.86e-17 mm` against `1e-9 mm`. A forced-cutback variant recovered 11 rejected attempts. Each rejection left the nominal accepted count unchanged. With the retry budget exhausted, disk state remained at accepted increment 1 and factor `0.25`. [Test](../tests/check_tet10_nonlinear_cli.py), [Fixture](../results/w22d4-cpu-UCys0A/nonlinear/two-region.job.json), [Acceptance log](../results/w22d4-cpu-UCys0A/nonlinear.log), [Cutback log](../results/w22d4-cpu-UCys0A/nonlinear/recovered.log)
- The route reuses format-2 checkpoint identity, atomic writes and committed displacement/history. Interruption after increment 2 and restart reproduced the uninterrupted result apart from wall time and the final checkpoint byte for byte. Preflight accepted the matching checkpoint and rejected changed material and incorrect prescribed displacement. The source checkpoint stayed byte-identical. The v2 linear CLI refinement and 23 validation cases, Tet4 checkpoint identity and contact restart, and the standalone curved Neo-Hookean check passed. [Resume log](../results/w22d4-cpu-UCys0A/nonlinear/resumed.log), [v2 linear log](../results/w22d4-cpu-UCys0A/linear.log), [Tet4 contact restart](../results/w22d4-cpu-UCys0A/tet4-restart.log), [Curved operator check](../results/w22d4-cpu-UCys0A/neo-hookean.log)

  ```bash
  out=results/w22d4-cpu-UCys0A
  cmake -S . -B "$out/build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DMFEM_DIR="$PWD/deps/mfem-build-cpu"
  cmake --build "$out/build" -j 2
  PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_nonlinear_cli.py "$out/build/mfem-solid" "$out/nonlinear"
  ```

- W22D4 and the roadmap gate remain open. The next slice is curved Tri6 Coulomb residual, tangent and committed slip history in this CPU route. The coupled force and energy comparison, FreeCAD adaptive setup and CUDA qualification follow.

### 2026-11-21 — W22D4 (curved Tri6 Coulomb CPU slice verified)

- The opt-in CPU Tet10 route now accepts one explicit pair of disjoint single Tri6 faces with interior active projections. It scatters normal and Coulomb forces to both faces and uses the existing analytic normal action plus a centered tangential action at fixed history in the GMRES correction. A slave quadrature slot identifies each slip state. The committed master UV and gap reconstruct the prior material point and frame in the current geometry. Opening clears elastic slip and retains accumulated slip. The Tet4 and v2 linear routes retain their prior behavior. [Contact assembly](../solver/tet10_curved_contact.hpp), [CPU solve](../solver/tet10_nonlinear_solve.hpp), [Reader](../solver/job_reader.hpp)
- The original two-material curved gate fixture, with the nonlinear analysis selector added by the test, converged for all 13 increments with its tangential midside DOF free. Maximum free residual and force/reaction imbalance were both `3.94e-9 N` against `1e-7 N`. The tangential x-force changed from `−2.394471 N` on forward sliding to `+0.463036 N` on reversal. The open pose had no active samples or force, and reclosure started with zero shear. Friction changed the final free displacement by `0.00128663 mm` compared with the normal-only solve. [Test](../tests/check_tet10_curved_contact_cli.py), [Acceptance log](../results/w22d4-contact-ZhkRHg/contact.log), [Frictional result](../results/w22d4-contact-ZhkRHg/contact/gate.json), [Normal-only result](../results/w22d4-contact-ZhkRHg/contact/normal.json)
- Restart from the forward-sliding checkpoint with 25 anchors reproduced the uninterrupted result apart from wall time and the final checkpoint byte for byte. Invalid anchor coordinates failed preflight. An exhausted Newton attempt preserved the exact prior displacement, slip and anchors at increment 12 and factor `0.8`. The cutback version recovered seven rejected attempts without advancing the accepted count before the nominal increment converged. The no-contact Tet10 nonlinear, linear Tet10, Tet4 friction and restart, and standalone normal-tangent regressions passed. [Restart](../results/w22d4-contact-ZhkRHg/contact/resumed.log), [Rejection](../results/w22d4-contact-ZhkRHg/contact/failed.log), [Cutback](../results/w22d4-contact-ZhkRHg/contact/recovered.log), [Normal tangent](../results/w22d4-contact-ZhkRHg/normal-tangent.log), [No-contact Tet10](../results/w22d4-contact-ZhkRHg/no-contact.log), [Linear Tet10](../results/w22d4-contact-ZhkRHg/linear.log), [Tet4 friction](../results/w22d4-contact-ZhkRHg/tet4-friction.log)

  ```bash
  out=results/w22d4-contact-ZhkRHg
  cmake -S . -B "$out/build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DMFEM_DIR="$PWD/deps/mfem-build-cpu"
  cmake --build "$out/build" -j 2
  PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_curved_contact_cli.py "$out/build/mfem-solid" "$out/contact"
  ```

- W22D4 and the roadmap gate remain open. Next is the independent coupled force and energy comparison on the accepted path, including reaction work, stored elastic energy and frictional dissipation. FreeCAD adaptive setup and CUDA parity follow.

### 2026-11-21 — W22D4 (independent CPU force and energy slice verified)

- Added opt-in `solver.record_accepted_subincrements` to capture each converged displacement and prescribed-DOF reaction. Entries publish with the nominal increment, so failed attempts and abandoned subincrements stay out of the trace. The format-2 checkpoint carries the trace through restart. The curved-contact regression passed with tracing enabled, including rejection and exact replay. [Trace implementation](../solver/tet10_nonlinear_solve.hpp), [Trace regression](../results/w22d4-energy-cK3Tsb/contact-regression.log)
- The reference builds quadratic interpolants from the natural nodes, integrates the Neo-Hookean Piola forces and stored bulk energy, solves the single curved master projection independently, and replays Coulomb slip in spatial coordinates on the fixed master. It shares only the numerical quadrature points and weights with MFEM. It checked all nodal reactions, both contact resultants, tangential force and accumulated slip at each accepted state. Across the original 13 increments and the adaptive run with 26 accepted subincrements, maximum reaction and contact-force errors were `5.87e-13 N` and `1.10e-12 N` against `1e-7 N`. Maximum reconstructed free residual was `4.77e-9 N`. Peak bulk elastic energy was `0.00126020 N mm`. [Reference audit](../tests/check_tet10_gate_energy.py), [Nominal history](../results/w22d4-energy-cK3Tsb/audit/nominal-audit.json), [Adaptive history](../results/w22d4-energy-cK3Tsb/audit/adaptive-audit.json)
- The fixture has zero applied nodal-load work. Trapezoidal reaction work was `0.11517410 N mm` on the nominal path and `0.10710214 N mm` on the adaptive path. Cumulative Coulomb dissipation, from `Σ μ pₙ Aₙ Δα` over accepted samples, was `0.01412193 N mm` and `0.01504557 N mm`. The audit tracks each run's discrete history. It subtracts `∫ ½ kₙ g₋² dA` from the change in normal penalty energy to obtain normal force work, and accounts for the tangential spring's area change, backward-Euler spring term and spring energy released on opening. It separately reports endpoint work quadrature and the difference between nodal tangential work and anchor-based slip work. The largest raw remainder was `0.01601712 N mm`. After these terms, the maximum per-subincrement remainder was `1.08e-7 N mm` against `5e-7 N mm` and the maximum absolute cumulative remainder was `1.36e-7 N mm` against `2e-6 N mm`. This balance applies to the discrete current-area formulation and the measured accepted paths. [Audit log](../results/w22d4-energy-cK3Tsb/audit.log), [Finite-deformation contact formulation background](https://www.sciencedirect.com/science/article/pii/0020768394901457)
- Temporal integration used 24 four-point Gauss panels per accepted segment. Refinement from eight panels changed the integrated terms by at most `9.22e-7 N mm` against `2e-6 N mm`. Independent Duffy quadrature changed bulk force and energy by at most `3.92e-10 N` and `2.87e-14 N mm` against `1e-8 N` and `1e-10 N mm`. The 100-point triangle replay shifted contact resultant components and incremental dissipation by at most `0.0118 N` and `6.19e-5 N mm` against `0.02 N` and `1e-4 N mm`. These quadrature comparisons are separate from agreement with the solver at its production quadrature points. The no-contact Tet10, v2 validation and Tet4 checkpoint regressions passed. [Quadrature dump source](../tests/dump_tet10_gate_quadrature.cpp), [CPU regressions](../results/w22d4-energy-cK3Tsb/no-contact.log)

  ```bash
  out=results/w22d4-energy-cK3Tsb
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/dump_tet10_gate_quadrature.cpp deps/mfem-build-cpu/libmfem.a -o "$out/dump_quadrature"
  "$out/dump_quadrature" > "$out/quadrature.txt"
  PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_gate_energy.py \
    "$out/build/mfem-solid" "$out/quadrature.txt" "$(mktemp -d "$out/audit-XXXXXX")"
  ```

- W22D4 stays unchecked. The next FreeCAD check is to set up and export this two-region curved contact case with the nonlinear selector, friction pair, adaptive load path and accepted trace, then compare the saved/reopened GUI run with the CPU CLI history. CUDA qualification still needs this same integrated Tet10 route, including curved normal and Coulomb assembly, tangent, accepted anchors and restart. Compare its accepted forces, displacement, slip and the audited energy terms on the CUDA host and record actual stage backends before closing the gate.

### 2026-11-22 — W22D4 (FreeCAD adaptive CPU round trip verified)

- The native MFEM solver's **Nonlinear Tet10** property group opts into CPU neo-Hookean Tet10 and exports the JSON load-step array, adaptive bounds and growth, cutback limit, and accepted subincrement trace setting. Native solid materials assign the two regions. The existing named surface sets and Coulomb pair export one disjoint Tri6 per side. The nonlinear CPU result imports displacement and the quadratic result mesh. The contact results panel reads the accepted subincrements from the run JSON recorded in `LastResult`. Keep the run directory with the solved FCStd to reopen that trace. [Exporter](../addon/mfem_freecad/bridge.py), [Contact results](../addon/mfem_freecad/contact_results.py)
- The live regression reconstructs the archived gate fixture as two exact curved B-spline solids with a native FreeCAD Tet10/Tri6 mesh and explicit mesh-node restraints. It uses the existing Gmsh-order exporter without remeshing. Before and after reopening, the exported job matched exactly. The Solve button launched the CPU CLI through the ordinary Qt process, imported all 20 displacement IDs, and reported 13 accepted increments, 26 accepted subincrements, and final load factor `0.75`. The result matched a direct CLI run of the GUI export exactly with wall time excluded. The full history and trace also matched the original gate job exactly after normalizing contact identifiers. That original-job CLI result matched the prior independently audited adaptive result exactly with wall time excluded. [Regression](../tests/check_tet10_freecad_adaptive_contact.py), [Live log](../results/w22d4-freecad-e3tnT8/acceptance/freecad-rpc.log), [GUI job](../results/w22d4-freecad-e3tnT8/acceptance/run-148c01cd90fc/job.json), [GUI result](../results/w22d4-freecad-e3tnT8/acceptance/run-148c01cd90fc/result.json)
- The solved FCStd reopened with the result mesh and run reference intact. The live contact panel selected subincrement 13 at load factor `0.7375` and displayed gap `−0.0428579310 mm`, pressure `25.7147586043 MPa`, slip `0.0125484699 mm` and both interface force vectors. Display tolerances were `1e-14 mm` for gap and slip, `1e-12 MPa` for pressure, and `1e-14 N` absolute or `1e-14` relative for force components. The existing Tet4 named-set/friction-default and contact-result checks and the curved linear Tet10 stress round trip also passed in live FreeCAD. [Setup FCStd](../results/w22d4-freecad-e3tnT8/acceptance/curved-tet10-adaptive.FCStd), [Solved FCStd](../results/w22d4-freecad-e3tnT8/acceptance/curved-tet10-adaptive-solved.FCStd)

  Run in the live FreeCAD Python console or RPC on the GUI thread, using a new output folder per run. The tested CPU executable SHA-256 is `86830a69d1db9b6461ffb719a09cc73caa6fd48b3758d5fbf9f0100d205dd911`.

  ```python
  from pathlib import Path
  from tempfile import mkdtemp
  import runpy
  root = Path("/home/meysam/Work/freecad-mfem-gpu")
  runpy.run_path(str(root / "tests/check_tet10_freecad_adaptive_contact.py"))["main"](
      root / "results/w22d4-energy-cK3Tsb/build/mfem-solid",
      Path(mkdtemp(prefix="w22d4-freecad-", dir=root / "results")),
  )
  ```

- W22D4 remains unchecked. The next dependency is the integrated CUDA Tet10 nonlinear route on the same exported gate case. Qualify the bulk operator and curved Tri6 Coulomb residual and tangent, preserving accepted master anchors, rollback and restart. On the CUDA host compare the complete accepted displacement, reactions, interface forces, slip and audited energy history against the CPU artifacts above, with actual stage backends recorded.

### 2026-11-22 — W22D4 (integrated CUDA bulk slice staged)

- The nonlinear Tet10 CLI accepts CUDA in a CUDA build and uses the W11D2 matrix-free neo-Hookean bulk residual and tangent with cached packed Tet10 geometry and per-region Lamé coefficients. Host geometry validation checks orientation and reports minimum deformation determinant. The matrix-free tangent masks constrained inputs and preserves the identity rows for prescribed DOFs. The existing assembled CPU route and CPU result format remain intact. [CLI](../solver/main.cpp), [Bulk operator](../solver/tet10_neo_hookean_device.hpp), [Nonlinear solve](../solver/tet10_nonlinear_solve.hpp)
- A CUDA solve reports actual backends and per-invocation application counts. CUDA runs the bulk residual, bulk tangent and Krylov vector operations. Deformation validation, Newton/GMRES control, contact search and projection, curved normal force and tangent, Coulomb evaluation and tangent differencing, spatial scatter and anchor/history transport and commits run on CPU in this slice. The host contact operators synchronize explicitly with MFEM's device vectors. The existing accepted-state, cutback and checkpoint structure is shared. [Curved contact](../solver/tet10_curved_contact.hpp)
- A fresh CPU build reproduced the prior FreeCAD-exported CPU gate result exactly apart from wall time. The nonlinear affine, curved-contact rollback/restart and 23 v2 validation cases passed. The staged CUDA build also passed the curved-contact regression in CPU mode. The separate MFEM debug-device build used separate memory on CPU and ran the same mixed-device control flow. It passed all 13 increments and 26 accepted subincrements, energy audit, seven recovered trial rejections, same-backend restart and CPU-to-debug-device restart. Across the comparisons, maximum errors were `2.78e-17 mm` displacement, `8.04e-15 N` prescribed-DOF reaction, `3.27e-15 N` contact force, `1.81e-16 mm` slip and `1.84e-16 N mm` among the audited energy/work quantities. The gate solve counted 177 bulk residual evaluations, 150 bulk tangent actions, 75 GMRES solves, 177 host contact evaluations, 108 host normal tangent actions, 128 host Coulomb residual evaluations with active samples, and 54 host Coulomb tangent actions. [CPU results](../results/w22d4-cuda-UB7RBo/cpu-reference.log), [Debug-device comparison](../results/w22d4-cuda-UB7RBo/debug-accepted.log)
- The exact staged SM86 CLI has SHA-256 `78f0b44bec04e4b62ab1b5ad12467fb2af1bb515248e8f62c0653c4cc2ccb93d`. The local CUDA job exited `2` at device detection with `CUDA requested but no usable CUDA device/driver was found`. It reached no CUDA kernel. [Local CUDA result](../results/w22d4-cuda-UB7RBo/cuda-local.result.json), [Host manifest](../results/w22d4-cuda-UB7RBo/host-check.sha256), [Parity check](../tests/check_tet10_gate_cuda_bulk.py)
- Run from the repository root on the RTX 3060 host with the local CUDA dependency libraries and Python NumPy available. The bundle uses the exact exported FreeCAD gate job and an additional restart input with a 32-increment forward hold to make interruption reproducible. Acceptance of this slice requires exit `0`, `PASS integrated Tet10 bulk cuda with host curved contact, energy, rollback and restart`, and nonzero CUDA bulk residual, tangent and GMRES usage with the contact stages reported as CPU. Compare displacement, gap, slip and checkpoint anchors within `1e-9` in mm or dimensionless face coordinates, forces and reactions within `1e-7 N`, pressure within `1e-7 MPa`, and energy/work within `1e-8 N mm` per subincrement and `1e-7 N mm` accumulated. Active counts, accepted schedule indices/factors and checkpoint sample IDs must match. The independently corrected balance must stay within `5e-7 N mm` per subincrement and `2e-6 N mm` accumulated.

  ```bash
  out=results/w22d4-cuda-UB7RBo
  sha256sum -c "$out/host-check.sha256" &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_gate_cuda_bulk.py \
      "$out/build-cuda/mfem-solid" "$out/host-bundle" "$out/cuda-host" \
      > "$out/cuda-host-validation.log" 2>&1
  ```

- W22D4 stays unchecked. The next integration slice is W16D4 normal assembly using the gate's zero gap offset and interior Tri6 projections. Keep one authoritative active-sample ordering and verify the W16D4 force and tangent against the current CPU operator before sharing those samples between device normal assembly and friction transport. Then connect the W18D4 Coulomb batch to the residual and the two perturbed friction evaluations used by the tangent. Keep prior master coordinates, committed/pending slip and restart ownership in the shared host transaction. Reuse the same host fixture, energy audit and restart checks, and require CUDA usage counts for the newly integrated contact stages before closing the gate.

### 2026-11-22 — W22D4 (CUDA bulk slice accepted)

- Verified all 24 recorded SHA-256 checksums and ran the exact staged check on the host RTX 3060 with driver `615.78.08`. The adaptive gate, independent energy audit, seven recovered rejections, same-backend restart and CPU-to-CUDA restart passed. Maximum differences from the CPU reference were `2.78e-17 mm` for accepted displacement, `1.80e-14 N` across reaction and force comparisons, `1.81e-16 mm` for slip, and `7.21e-16 N mm` across audited energy and work terms. [Host validation log](../results/w22d4-cuda-UB7RBo/cuda-host-validation.log)
- The gate reported 177 bulk residual evaluations, 150 bulk tangent actions and 75 GMRES solves, with CUDA bulk operators and Krylov vector operations. Curved normal and friction work used CPU for this run. W22D4 stays open for CUDA curved normal contact and Coulomb integration and host parity.

### 2026-11-22 — W22D4 (integrated CUDA curved normal stage staged)

- The prior RTX 3060 bulk-slice log records a pass for the adaptive gate, energy, cutback, and both restart paths. This slice connects W16D4's `apply_normal_contact` residual, nodal scatter, and analytic tangent to the same nonlinear Tet10 CLI. The existing host search remains authoritative. For the explicit single Tri6 pair, the adapter writes each selected master projection and signed gap to its original slave quadrature slot and leaves inactive slots empty. The same selection feeds host Coulomb and anchor history, so normal assembly never runs a competing refresh. The CPU assembled reference, accepted-state ownership, and checkpoint format are unchanged. CUDA normal contact requires zero initial gap offset and active projections strictly inside the regular master facet. [Host bulk evidence](../results/w22d4-cuda-UB7RBo/cuda-host-validation.log), [Normal adapter](../solver/tet10_contact_normal_cuda.cuh), [Shared curved contact](../solver/tet10_curved_contact.hpp)
- The fresh CPU build reproduced the archived FreeCAD gate exactly except for wall time. CPU curved Coulomb, affine nonlinear Tet10, and the CUDA-linked binary in CPU mode passed. A separate MFEM CPU debug-device build ran the W16D4 host-callable sample formula and compared every active slot and nodal residual and tangent component with the CPU oracle at `1e-10 × max(1, |reference|)`. It passed all 13 accepted increments and 26 subincrements, the independent energy audit, seven recovered rejections, same-backend restart, and CPU-to-debug-device restart. Its normal counts were 128 residual assemblies and 108 tangent actions, with zero original CPU normal-tangent calls. Maximum errors were `2.78e-17 mm` displacement, `8.04e-15 N` nodal reaction, `3.56e-15 N` contact force, `1.81e-16 mm` slip, and `1.84e-16 N mm` across audited energy and work terms. These are CPU-emulation measurements. [Emulation log](../results/w22d4-normal-x5H8Y2/debug-validation.log), [Emulation source generator](../results/w22d4-normal-x5H8Y2/prepare-debug.py)
- The staged SM86 CLI SHA-256 is `c2763403a400a791682669d109315ced9052cafa971d22b7f1990868a750dfda`. The local CUDA gate exited `2` at device detection with `CUDA requested but no usable CUDA device/driver was found`. The same executable rejected the nonzero-offset variant before device detection. [Local CUDA log](../results/w22d4-normal-x5H8Y2/cuda-local.log), [Offset guard](../results/w22d4-normal-x5H8Y2/cuda-offset.log), [25-entry host manifest](../results/w22d4-normal-x5H8Y2/host-check.sha256)

  Run from the repository root on the RTX 3060 host with the local CUDA dependencies and Python NumPy. Require exit `0` and `PASS integrated Tet10 bulk and curved normal cuda with host Coulomb, energy, rollback and restart`. The check requires actual CUDA bulk, Krylov vector, and normal residual and tangent stages, positive `normal_operator_residual_assemblies` and `normal_operator_tangent_actions` counters, and zero `host_normal_tangent_actions`. Contact search/projection and Coulomb stages must report CPU. It reuses the bulk checkpoint's accepted state, pressure, force, slip, energy and restart tolerances.

  ```bash
  out=results/w22d4-normal-x5H8Y2
  sha256sum -c "$out/host-check.sha256" &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_gate_cuda_bulk.py \
      "$out/build-cuda/mfem-solid" "$out/host-bundle" "$out/cuda-host" --normal \
      > "$out/cuda-host-validation.log" 2>&1
  ```

- W22D4 stays unchecked. After the host normal check, wire W18D4's Coulomb batch into the full residual and the positive and negative friction-only tangent evaluations. Pack the per-sample transported slip, tangential increment and pressure from the shared host projection in quadrature order. Return separate trial values and reuse host frame conversion, scatter, anchors and accepted-state commits. Require nonzero CUDA Coulomb residual and tangent-sample batch counts and rerun the same gate, independent energy and both restart checks with both contact stages on CUDA before closing W22D4.

### 2026-11-22 — W22D4 (CUDA curved normal stage accepted)

- Verified all 25 recorded SHA-256 checksums and ran the exact staged `--normal` check on the host RTX 3060 with driver `615.78.08`. All 26 accepted subincrements, the independent energy audit, rollback, seven recovered rejections and both restart paths passed. Compared with CPU, peak errors were `2.78e-17 mm` for displacement, `1.80e-14 N` across reaction and force comparisons, `1.81e-16 mm` for slip, and `7.21e-16 N mm` across audited energy and work terms. [Host validation log](../results/w22d4-normal-x5H8Y2/cuda-host-validation.log)
- The integrated run recorded 128 CUDA normal residual assemblies and 108 CUDA normal tangent actions, with zero calls to the original CPU normal tangent. Bulk residual, tangent and Krylov vectors used CUDA. Search, projection, Coulomb and history work used CPU. W22D4 remains open for CUDA Coulomb integration and the final host gate check.

### 2026-11-22 — W22D4 (integrated CUDA Coulomb gate staged)

- Reviewed the RTX 3060 acceptance log for the integrated bulk and normal slice. The nonlinear Tet10 solve now also uses the W18D4 Coulomb batch for the full contact residual and separately for each of the two perturbed tangential evaluations. Each batch follows the host visitor's slave quadrature slots and master projections. Host code transports accepted slip in the current frame, packs gap, area and local motion, and scatters the returned tangential force. Full evaluations return trial history to the existing increment transaction. Both perturbations read the same accepted history and only scatter forces. The batch uses separate input and trial buffers, and the Tet4 adapter reuses the same wrapper. [Prior normal host log](../results/w22d4-normal-x5H8Y2/cuda-host-validation.log), [Tet10 adapter](../solver/tet10_contact_coulomb_cuda.cuh), [Shared W18D4 wrapper](../solver/contact_coulomb_batch_cuda.cuh)
- The fresh assembled CPU build reproduced the archived FreeCAD-exported result exactly apart from wall time. CPU curved-contact, nonlinear affine and 23 v2 validation cases passed, and the staged CUDA build passed the Tet10 and Tet4 curved-contact and multibody CPU-mode regressions. The separate CPU debug-device emulation checked each W18D4 slip, branch and tangential force against the CPU return map. It passed all 13 increments and 26 subincrements, the independent energy audit, seven recovered rejections, same-backend restart, and CPU-to-debug-device restart. A frictionless variant exercised normal contact without issuing Coulomb batches or checkpointing friction. In the gate the emulation recorded 128 Coulomb residual batches, 54 positive and 54 negative tangent-sample batches, 128 normal residual assemblies, and 108 normal tangent actions. Maximum errors were `2.78e-17 mm` displacement, `1.02e-14 N` across force and reaction comparisons, `1.81e-16 mm` slip, and `7.79e-16 N mm` across reconstructed energy and work. These are CPU-emulation measurements. [Emulation log](../results/w22d4-coulomb-tBeN4u/debug-final.log), [Emulation source generator](../results/w22d4-coulomb-tBeN4u/prepare-debug.py)
- The checksummed SM86 CLI SHA-256 is `0aa221e693f5695c5f2c43e7695de680c364a595cf624d6763ca57e3ed424284`. The exact FreeCAD gate, interrupted CPU checkpoint and CPU references are staged. The local CUDA run exited `2` with `CUDA requested but no usable CUDA device/driver was found` before launching a kernel. [Host manifest](../results/w22d4-coulomb-tBeN4u/host-check.sha256), [Local CUDA result](../results/w22d4-coulomb-tBeN4u/cuda-local.result.json)

  Run from the repository root on the RTX 3060 host with the local CUDA libraries and Python NumPy. Require exit `0` and `PASS integrated Tet10 bulk, curved normal and Coulomb cuda with host geometry and history, energy, rollback and restart`. The gate and both resumed runs must report CUDA for bulk, Krylov vectors, normal residual and tangent, and Coulomb residual and tangent samples. The normal residual and tangent, Coulomb residual, and both Coulomb perturbation counts must be positive. CPU normal-tangent and Coulomb operator counters must be zero. Search, projection, geometric transport, tangential scatter and history commit remain on CPU.

  ```bash
  out=results/w22d4-coulomb-tBeN4u
  sha256sum -c "$out/host-check.sha256" &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_tet10_gate_cuda_bulk.py \
      "$out/build-cuda/mfem-solid" "$out/host-bundle" "$out/cuda-host" --coulomb \
      > "$out/cuda-host-validation.log" 2>&1
  ```

- W22D4 stays unchecked pending this host gate pass. The existing thresholds are `1e-7 N` force/reaction, `1e-9 mm` displacement/gap/slip, `1e-7 MPa` pressure, `1e-9` in mm or dimensionless face coordinates for checkpoint anchors, and `1e-8 N mm` per subincrement or `1e-7 N mm` accumulated for energy/work parity. The independent corrected energy balance must stay within `5e-7 N mm` per subincrement and `2e-6 N mm` accumulated. Accepted schedule rows, active counts and checkpoint sample IDs must agree. Resumed runs must retain the copied checkpoint prefix exactly.

### 2026-11-22 — W22D4 (integrated CUDA acceptance)

- Verified all 31 recorded SHA-256 checksums and ran the exact staged `--coulomb` check on the host RTX 3060 with driver `615.78.08`. The two-material FreeCAD-exported case passed all 13 nominal increments and 26 accepted subincrements, the independent energy audit, seven recovered rejections, the frictionless control, and same-backend and CPU-to-CUDA restart. Maximum CPU/CUDA differences were `2.78e-17 mm` displacement, `1.80e-14 N` across force and reaction, `1.70e-16 mm` slip and `7.79e-16 N mm` across audited energy and work. [Integrated CUDA validation log](../results/w22d4-coulomb-tBeN4u/cuda-host-validation.log) · [Accepted energy history](../results/w22d4-coulomb-tBeN4u/cuda-host/energy.json)
- CUDA ran bulk and curved normal residuals and tangents, the Coulomb return map and tangent samples, and Krylov vectors. The gate recorded 128 normal residual assemblies, 108 normal tangent actions, 128 Coulomb residual batches and 54 batches for each tangent perturbation, with zero CPU normal-tangent or Coulomb operator calls. Search, projection, geometric transport, tangential scatter, history commits and iteration control remained on CPU. The FreeCAD round trip used CPU, and the host CUDA CLI used the exported job.
- W22D4 is accepted. This qualifies the integrated benchmark for the first roadmap gate. The remaining material-library work continues with W23D1, Mooney–Rivlin material update and tangent.

### 2026-11-22 — W23D1 (CPU material-point check passed)

- Added a stateless compressible Mooney–Rivlin material point. It uses `C10(I1bar − 3) + C01(I2bar − 3) + K(J − 1)^2/2` and returns reference-volume energy density, first Piola stress and its exact directional tangent with respect to the deformation gradient. Parameters and stress are in MPa. The material requires finite coefficients, positive initial shear and bulk moduli, and finite deformation with positive determinant. [Kernel](../solver/mooney_rivlin.hpp) · [Energy convention](https://docs.software.vt.edu/abaqusv2025/English/SIMACAEMATRefMap/simamat-c-hyperelastic.htm)
- The independent principal-stretch reference solved for traction-free transverse stretches at axial or in-plane stretch `0.8, 1, 1.15, 1.4` with `C10 = 0.72 MPa`, `C01 = 0.31 MPa`, and `K = 45 MPa`. Maximum uniaxial and equibiaxial first Piola discrepancies were `1.91e-14 MPa` and `2.50e-14 MPa` in Frobenius norm against `1e-11 MPa`. Relative tangent errors against central differences were `1.97e-9` and `1.01e-9` against `2e-8`. Energy, energy–stress conjugacy, rigid rotation and invalid-input checks passed. [Acceptance check](../tests/check_mooney_rivlin.cpp) · [Run log](../results/w23d1-Wu4I6p/check.log)

  ```bash
  out=results/w23d1-Wu4I6p
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_mooney_rivlin.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_mooney_rivlin"
  "$out/check_mooney_rivlin"
  ```

- W23D1 is accepted at the CPU material-point level. W23D2 is the generalized Maxwell relaxation update. Device qualification for the three material paths is scheduled for W23D4.

### 2026-11-22 — W23D2 (CPU material-point check passed)

- Added a small-strain isotropic generalized Maxwell material point with elastic bulk response, equilibrium shear, and a per-branch deviatoric overstress in MPa. It integrates each branch exactly when strain varies linearly over an increment. A zero-duration increment represents an instantaneous strain jump. The update returns a trial state from the accepted strain and overstresses. [Kernel](../solver/generalized_maxwell.hpp) · [Generalized Maxwell formulation](https://doc.comsol.com/6.4/doc/com.comsol.help.sme/sme_ug_theory.06.029.html)
- A combined axial and shear step-and-hold used `K = 150 MPa`, `G∞ = 12 MPa`, and two shear branches of `25 MPa` at `0.2 s` and `8 MPa` at `3 s`. The maximum stress-component discrepancy against the analytical relaxation curve was `4.44e-16 MPa` against `1e-12 MPa`. The 1.25 s constant-rate ramp matched its analytical final stress and the eight-subincrement result to the reported precision. Short- and long-step limits, invalid input, and a discarded trial followed by retry also passed. [Acceptance check](../tests/check_generalized_maxwell.cpp) · [Run log](../results/w23d2-pff2SM/check.log)

  ```bash
  out=results/w23d2-pff2SM
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver \
    tests/check_generalized_maxwell.cpp -o "$out/check_generalized_maxwell"
  "$out/check_generalized_maxwell"
  ```

- W23D2 is accepted at the CPU material-point level. W23D3 is the power-law creep update. Device qualification remains scheduled for W23D4.

### 2026-11-22 — W23D3 (CPU material-point check passed)

- Added a small-strain Norton secondary-creep update using isotropic elasticity, a von Mises power law `A (q / q_ref)^n` and isochoric associated flow. The implicit backward-Euler step solves for the fraction of trial deviatoric stress removed and returns a new creep strain tensor from accepted history. Stress and reference stress are in MPa, time is in seconds, and `A` is in `s⁻¹`. [Kernel](../solver/power_law_creep.hpp) · [Norton formulation](https://doc.comsol.com/6.4/doc/com.comsol.help.sme/sme_ug_theory.06.039.html)
- At constant axial stress `6 MPa`, the computed total and creep strain histories matched the analytical elastic jump and subsequent constant creep rate within `8.67e-18` strain against `1e-12`. Stress equilibrium, including the two free transverse directions, was within `1.78e-15 MPa`. Hydrostatic loading produced zero creep, and a discarded trial left the accepted state intact.
- The time-refinement check kept the total shear load at `8 MPa` on a creep element in parallel with a `60 MPa` elastic shear spring. The analytical solution for `n = 2` accounts for load transfer to the spring. Halving the time step from `0.2 s` to `0.025 s` reduced maximum engineering shear-strain error from `6.39e-4` to `8.25e-5`, with intermediate errors `3.26e-4` and `1.64e-4`. All three refinement ratios were within the first-order band `[1.85, 2.15]`, and the finest error met the `1e-4` tolerance. [Acceptance check](../tests/check_power_law_creep.cpp) · [Run log](../results/w23d3-r9BMXN/check.log)

  ```bash
  out=results/w23d3-r9BMXN
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver \
    tests/check_power_law_creep.cpp -o "$out/check_power_law_creep"
  "$out/check_power_law_creep"
  ```

- W23D3 is accepted at the CPU material-point level. W23D4 is device qualification of the three material paths.

### 2026-11-22 — W23D4 (device build staged, host validation pending)

- Added batched material-point actions using MFEM dispatch for compressible Mooney–Rivlin, generalized Maxwell, and Norton creep. Mooney–Rivlin evaluates first Piola stress, energy density and its directional tangent. Maxwell and Norton return Cauchy stress, separate trial history and consistent tangent actions at fixed accepted history. Maxwell batches group points with the same branch count and allow per-point branch coefficients. The existing CPU material-point implementations provide the reference. [Device implementation](../solver/rheology_device.hpp)
- The 129-point check covered heterogeneous coefficients, general and repeated stretches, and a five-increment load/hold/reversal history. It rejected an inverted Mooney–Rivlin point and invalid Maxwell and Norton trials, including batches that still wrote valid trial rows. Accepted buffers stayed unchanged. Mooney–Rivlin used the existing CPU analytic tangent as reference. Maxwell and Norton used central differences of the existing CPU stress updates with accepted state fixed. The CPU and MFEM debug-device runs, including the CUDA-linked debug run, passed. Maximum stress component error was `1.95e-14 MPa`, relative tangent error `9.14e-11`, state component error `6.94e-18`, and Mooney–Rivlin energy density error `3.77e-15 MPa`. [Parity check](../tests/check_rheology_device.cpp) · [CPU log](../results/w23d4-3FdXGa/cpu.log) · [Debug-device log](../results/w23d4-3FdXGa/cuda-linked-debug.log)
- The SM86 check compiled. Local CUDA exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0`, before any kernel launch. W23D4 stays unchecked. The host check verifies device memory residency for parameters, kinematics, accepted and trial state, and results. It requires exit `0`, the CUDA PASS line, stress component error at most `1e-10 MPa`, relative tangent error at most `2e-8`, state component error at most `1e-11`, and Mooney–Rivlin energy density error at most `1e-10 MPa`. [Local CUDA log](../results/w23d4-3FdXGa/cuda-local.log) · [Host manifest](../results/w23d4-3FdXGa/host-check.sha256)

  ```bash
  out=results/w23d4-3FdXGa
  "$out/check_cpu" cpu
  "$out/check_cpu" debug
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'PASS cuda rheology stress, local state and tangent parity' "$out/cuda-host-validation.log"
  ```

- Next dependency is the checksummed run on the CUDA host. W24D1 follows W23D4 acceptance.

### 2026-11-22 — W23D4 (CUDA acceptance)

- Verified all seven recorded SHA-256 checksums and ran the exact 129-point rheology check on the host RTX 3060 with driver `615.78.08`. Mooney–Rivlin, generalized Maxwell and Norton creep passed device residency, CPU parity and rejected-trial state preservation. Across the three materials, maximum errors were `3.20e-14 MPa` for stress, `9.14e-11` relative for tangent action, `4.45e-16` for a state component, and `3.22e-15 MPa` for energy density. All passed their checkpoint tolerances. [Host CUDA log](../results/w23d4-3FdXGa/cuda-host-validation.log)
- W23D4 is accepted for the batched material-point paths. W24D1, tabulated temperature and rate dependence, is next.

### 2026-11-22 — W24D1 (CPU material-table check passed)

- Added a scalar material-property table on rectilinear temperature (K) and strain-rate (s⁻¹) axes. Values use caller-supplied property units and are stored temperature-major, with rate varying fastest. Evaluation clamps each finite, nonnegative coordinate independently to the tabulated range and interpolates linearly along both axes. A repeated knot stores its left and right limits in order. Exact queries select the right limit, and interpolation on either side uses that side's value. Multiway repeats, unordered or empty axes, malformed grids, nonfinite values and invalid coordinates are rejected. [Implementation](../solver/material_table.hpp)
- The acceptance check passed ordinary knots, independent clamping, coupled bilinear interpolation, endpoint jumps, intersecting jumps and singleton grids. Exact knots and clamped endpoints matched their expected values exactly. At representable neighbors of the jumps, the maximum absolute error against the one-sided limit was `1.42e-14` property units against `2e-13`. Malformed and invalid inputs also failed as expected. [Acceptance check](../tests/check_material_table.cpp) · [Run log](../results/w24d1-890t0Y/check.log)

  ```bash
  out=results/w24d1-890t0Y
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver \
    tests/check_material_table.cpp -o "$out/check_material_table"
  "$out/check_material_table"
  ```

- W24D1 is accepted for the CPU table API. W24D2 is characteristic-length regularized damage. FreeCAD parameter import and device qualification remain scheduled for W24D3 and W24D4.

### 2026-11-22 — W24D2 (CPU crack-band energy check passed)

- Added a small-strain uniaxial tensile damage law with linear softening, secant unloading and elastic compression. The characteristic length `h` sets the zero-stress strain to `2 Gf / (h ft)`, so the stress–strain envelope dissipates `Gf / h` per unit volume at complete failure. The update returns stress, tangent, stored and cumulative dissipated energy densities, and separate trial history from the accepted maximum tensile strain. It rejects lengths that eliminate the softening branch. [Kernel](../solver/crack_band_damage.hpp) · [Crack-band reference](https://citeseerx.ist.psu.edu/document?doi=68d1fabccc76bd90e12bc35110571a0200b6a949&repid=rep1&type=pdf)
- Solved a displacement-controlled `4 mm` bar of area `3 mm²` with 4 and 8 serial elements and a single weak element to place the localization band. Both meshes reached `0.75 N mm` dissipated energy and boundary work, matching `area × Gf` for `Gf = 0.25 N/mm`. The peak difference between their dissipated-energy histories was `3.33e-16 N mm` against `1e-12 N mm`. Maximum boundary-work balance error was `1.22e-15 N mm`, and maximum interior force residual was `1.67e-13 N`. The test also passed unload/reload, rejected-trial history, and the consistent tangent away from kinks. The maximum smooth-branch tangent discrepancy was `8.66e-9 MPa` against `1e-7 MPa`. [Acceptance check](../tests/check_crack_band_damage.cpp) · [Run log](../results/w24d2-BVajBa/check.log)

  ```bash
  out=results/w24d2-BVajBa
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver \
    tests/check_crack_band_damage.cpp -o "$out/check_crack_band_damage"
  "$out/check_crack_band_damage"
  ```

- W24D2 is accepted for the CPU uniaxial law and prelocalized bar benchmark. W24D3 is FreeCAD material editing and calibrated parameter import.

### 2026-11-22 — W24D3 (live FreeCAD material round trip passed)

- The MFEM Solid **Calibrated material…** command edits or imports one JSON material record on the selected native solid FEM material. The saved record preserves entered quantity strings and material axes while job export normalizes pressure to MPa and density to kg/m³. It uses existing solver fields for isotropic, orthotropic and neo-Hookean materials. Orthotropic rows keep the solver's 1, 2, 3 Young modulus order, 12, 13, 23 shear and Poisson order, and global material basis with one right-handed direction per row. Export checks model compatibility. Clearing the calibration restores native material fields and existing region assignment. [Importer and validation](../addon/mfem_freecad/material_calibration.py) · [Editor](../addon/mfem_freecad/gui.py)
- Ran the registered command in live FreeCAD 1.1.4 on the native two-region Tet10 fixture. After importing mixed-unit fitted data and editing the third shear modulus, region 1 exported Young moduli `[2100, 1600, 1100] MPa`, shear moduli `[620, 510, 470] MPa`, Poisson ratios `[0.25, 0.2, 0.22]`, density `1530 kg/m³`, and basis rows `[[0.6, 0.8, 0], [-0.8, 0.6, 0], [0, 0, 1]]`. Save and reopen reproduced the entire exported job exactly. The native material card, other region and element assignments persisted. Incompatible units, invalid axes or compliance, and exporting a neo-Hookean calibration with a linear job were rejected. Cancel and clear-to-native behavior passed. [Check](../tests/check_freecad_material_calibration.py) · [Live log](../results/w24d3-QtNJLb/freecad-rpc.log)
- The exported CPU job converged on 417 Tet10 elements and 913 nodes. Reaction and applied force balanced within `3.95e-13 N` per component. The existing Tet4 and nonlinear Tet10 FreeCAD checks passed. [Saved model](../results/w24d3-QtNJLb/verified/calibrated.FCStd) · [Exported job](../results/w24d3-QtNJLb/verified/export.job.json) · [CPU result](../results/w24d3-QtNJLb/verified/cpu.result.json)

  Run in the live FreeCAD Python console or via FreeCAD RPC on the GUI thread.

  ```python
  from pathlib import Path
  from tempfile import mkdtemp
  import runpy
  root = Path("/home/meysam/Work/freecad-mfem-gpu")
  runpy.run_path(str(root / "tests/check_freecad_material_calibration.py"))["main"](
      root / "results/w08d4-Qfapan/tet10-controls/NativeTet10Controls.FCStd",
      root / "results/w22d4-coulomb-tBeN4u/build-cpu/mfem-solid",
      Path(mkdtemp(prefix="w24d3-", dir=root / "results")),
  )
  ```

- W24D3 is accepted for editing and importing the material models already supported by the CLI. W24D4 is the temperature/rate and damage device qualification.

### 2026-11-22 — W24D4 (device check staged, host validation pending)

- Added MFEM batches for temperature/rate lookup and uniaxial crack-band updates. The CPU and device paths share the validated table's lookup and the damage law's point update. The table keeps the clamping and right-limit convention. Damage writes a separate trial maximum tensile strain and returns stress, tangent, damage and energy densities. [Device batches](../solver/temperature_damage_device.hpp) · [Table](../solver/material_table.hpp) · [Damage](../solver/crack_band_damage.hpp)
- The 129-point lookup series covered clamping, exact knots, and representable neighbors of the two jumps. The 129-point damage series covered loading, unloading, compression and complete failure. CPU and MFEM debug-device outputs matched exactly in the reported lookup, stress, tangent, energy and state comparisons. A partially rejected trial batch preserved the accepted state. The original W24D1 and W24D2 CPU acceptance logs reproduced byte for byte. [CPU log](../results/w24d4-zAdDAF/cpu.log) · [CUDA-linked debug-device log](../results/w24d4-zAdDAF/cuda-linked-debug.log)
- The structural check used the device-selected fracture energies `0.225` and `0.36 N/mm` at `275 K, 0.55 s⁻¹` and `400 K, 1 s⁻¹`. It evaluated the material on the active backend at every trial of a host-condensed bar equilibrium solve. Each condition ran on 4 and 8 elements. Both meshes reproduced the respective `0.675` and `1.08 N mm` boundary work and dissipation, with maximum force-reference error `6.83e-12 N` and energy-balance error `8.96e-14 N mm` in the CPU and debug-device runs. [Series and structural check](../tests/check_temperature_damage_device.cpp)
- The staged SM86 executable SHA-256 is `53f2452ee92360c1cd55b11956e5462786c291e91895cb3db5a076015dae6ab3`. The local CUDA run exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0`, before any kernel launch. W24D4 remains unchecked. The host run must verify CUDA buffer residency and report errors within `1e-14 N/mm` for lookup, `1e-11 MPa` for stress, `1e-10 MPa` for tangent, `1e-12 MPa` for energy density, `1e-12` for damage/state, `1e-9 N` for structural forces, and `1e-10 N mm` for structural energies and mesh differences. [Local CUDA log](../results/w24d4-zAdDAF/cuda-local.log) · [Host manifest](../results/w24d4-zAdDAF/host-check.sha256)

  ```bash
  out=results/w24d4-zAdDAF
  "$out/check_cpu" cpu
  "$out/check_cpu" debug
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'PASS cuda temperature/rate and damage material series and structural sensitivity' "$out/cuda-host-validation.log"
  ```

- The next dependency is the checksummed host CUDA run. W25D1 follows W24D4 acceptance.

### 2026-11-22 — W24D4 (CUDA acceptance)

- Verified all eight recorded SHA-256 checksums and ran the staged check on the host RTX 3060 with driver `615.78.08`. It passed CUDA buffer residency, both 129-point series and rejected-trial state preservation. The maximum temperature/rate lookup difference was `5.55e-17 N/mm`. Damage stress, tangent, energy density and state matched the CPU reference exactly at the tested points. [Host CUDA log](../results/w24d4-zAdDAF/cuda-host-validation.log)
- With CUDA material batches in the host-condensed bar solve, the four- and eight-element meshes matched the independent work and dissipation references of `0.675 N mm` and `1.08 N mm` at the two tabulated conditions. Maximum force error and energy imbalance were `6.83e-12 N` and `8.96e-14 N mm`, below `1e-9 N` and `1e-10 N mm`. Mesh agreement passed the `1e-10 N mm` check.
- W24D4 is accepted. W25D1, the truss and beam reference elements, is next.

### 2026-11-22 — W25D1 (CPU line-element reference checks passed)

- Added two-node 3D axial truss and prismatic Euler–Bernoulli beam reference stiffnesses. The beam supports axial extension, both principal bending directions and Saint-Venant torsion. It builds a right-handed section frame from the chord and the perpendicular component of the supplied local y direction. Truss nodes have three global translations. Beam nodes have three global translations and three global rotations. Inputs use mm, MPa, mm² for area and mm⁴ for bending moments and torsion constant. [Implementation](../solver/line_elements.hpp) · [Euler–Bernoulli bending formulation](https://interactivetextbooks.citg.tudelft.nl/computational-modelling/structural_linear/euler_bernouilli.html)
- The oblique 120 mm truss matched the axial displacement and reactions exactly at the reported precision and gave zero transverse stiffness within tolerance. The rotated beam with unequal principal moments matched cantilever tension, bending about both axes and torsion. Peak errors were `1.21e-13 mm` displacement, `1.51e-15 rad` rotation, `4.66e-12 N` force and `1.10e-9 N mm` moment, within `1e-12 mm`, `1e-12 rad`, `1e-9 N` and `1e-8 N mm`. The rigid-motion check passed, and invalid geometry or sections were rejected. [Acceptance check](../tests/check_line_elements.cpp) · [Run log](../results/w25d1-3OK5KL/check.log)

  ```bash
  out=results/w25d1-3OK5KL
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_line_elements.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_line_elements"
  "$out/check_line_elements"
  ```

- W25D1 is accepted for the CPU reference element API. W25D2 adds shear deformation and slender- and thick-beam locking checks.

### 2026-11-22 — W25D2 (CPU shear deformation and locking checks passed)

- Added the exact static prismatic two-node Timoshenko stiffness with independent local y and z effective shear areas in mm². The effective areas include the section shear correction factors. Transverse shear flexibility modifies the two existing bending blocks, using the same section frame, DOF order, axial stiffness and Saint-Venant torsion. The W25D1 Euler–Bernoulli and truss acceptance log reproduced byte for byte. [Reference elements](../solver/line_elements.hpp) · [Shear-flexible beam theory](https://teachbooks.tudelft.nl/computational-modelling/structural_linear/timoshenko.html)
- Assembled 1-, 4- and 8-element cantilevers of `20`, `200` and `2000 mm` in both bending planes. Compared against the independent tip displacement `F L³/(3EI) + F L/(G A_eff)`, signed section rotation `F L²/(2EI)`, and force and moment reactions. The 20 mm beam's shear deflection was `24.61%` and `11.81%` of its bending deflection in the two planes. The 2000 mm beam was within `2.47e-5` relative of the Euler–Bernoulli limit. Across lengths, meshes and planes, maximum relative displacement error was `5.26e-13`, one-element versus refined difference was `5.25e-13`, and normalized equilibrium error was `5.50e-13`, all within `1e-9`. Nonpositive shear area was rejected. [Acceptance check](../tests/check_timoshenko_beam.cpp) · [Run log](../results/w25d2-ZKNEGy/check_timoshenko_beam.log)

  ```bash
  out=results/w25d2-ZKNEGy
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_timoshenko_beam.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_timoshenko_beam"
  "$out/check_timoshenko_beam"
  ```

- W25D2 is accepted for the CPU prismatic beam reference. W25D3 is multipoint constraints, rigid links and connectors.

### 2026-11-22 — W25D3 (CPU coupled-system check passed)

- Added affine multipoint elimination with one equation per dependent DOF. It resolves acyclic chains, builds `u = T q + u0`, and reduces stiffness and load by `Tᵀ K T` and `Tᵀ (f − K u0)`. Reverse dependency propagation recovers each original equation's reaction from the full residual. The line-element API adds infinitesimal rigid offsets and directional translational and rotational spring connectors. [Elimination and rigid links](../solver/multipoint_constraints.hpp) · [Connectors](../solver/line_elements.hpp) · [Constraint equation convention](https://docs.software.vt.edu/abaqusv2026/English/SIMACAECSTRefMap/simacst-c-equation.htm)
- The clamped-beam fixture coupled an offset rigid arm, two spring modes and a chained affine translation equation. Elimination reduced 24 DOFs to 2. Against the independent 2×2 closed form, maximum displacement and rotation errors were `2.78e-17 mm` and `5.21e-18 rad`. Recovered forces and moments agreed within `4.45e-15 N` and `2.85e-14 N mm` against `1e-10 N` and `1e-9 N mm`. The reconstructed nodal constraint reactions balanced the full residual. An oblique rigid link, a fully prescribed system and rejection of invalid or cyclic constraints also passed. W25D1 and W25D2 reproduced their acceptance logs byte for byte. [Acceptance check](../tests/check_multipoint_constraints.cpp) · [Run log](../results/w25d3-ajeu2p/check_multipoint_constraints.log)

  ```bash
  out=results/w25d3-ajeu2p
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_multipoint_constraints.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_multipoint_constraints"
  "$out/check_multipoint_constraints"
  ```

- W25D3 is accepted for the dense CPU reference API. W25D4 is beam and mixed-constraint GPU qualification.

### 2026-11-22 — W25D4 (device operator staged, host validation pending)

- Added an MFEM line operator that gathers beam-order DOFs, applies host-built Euler–Bernoulli, Timoshenko or connector element matrices, and scatters their actions on the active backend. The reduced action uses the existing affine map for `Tᵀ K T`, `Tᵀ(f − Ku0)`, and expansion. Constraint graph construction and equation reaction recovery remain on the host. The device path is a reference operator with a dense constraint map. [Operator](../solver/line_elements_device.hpp)
- CPU, MFEM debug-device and CUDA-linked debug-device runs passed the rotated two-element extension, both curvature, torsion and rigid-motion patches and the 24-to-2-DOF beam/rigid-offset/connector/affine-constraint solve. Maximum patch CPU differences were `2.62e-12 N` and `7.28e-12 N mm`. The mixed solve matched CPU within `4.92e-15 mm`, `3.26e-16 rad`, `1.55e-12 N` and `1.24e-12 N mm`. Constraint compatibility was zero at reported precision. The initial debug run caught an unsynchronized host Cholesky access in the reference check. Explicit host access for that solve and CPU reaction recovery resolved it. The W25D3 CPU test reproduced its accepted log exactly. [CPU log](../results/w25d4-P0tTXC/cpu.log) · [CUDA-linked debug-device log](../results/w25d4-P0tTXC/cuda-linked-debug.log) · [Acceptance check](../tests/check_line_elements_device.cpp)
- The staged SM86 executable SHA-256 is `a8f458fe203033e226794b6cd31ca6c93978057ffb775fb60a9d2caeaef592d4`. Local CUDA exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0`, before kernel launch. W25D4 stays unchecked. The host check requires CUDA residency for action inputs and outputs, patch and reaction tolerances of `1e-9 N` and `1e-8 N mm`, mixed displacement and rotation tolerances of `1e-11 mm` and `1e-11 rad`, and constraint compatibility within `1e-12` in each DOF's units. [Local CUDA log](../results/w25d4-P0tTXC/cuda-local.log) · [Host manifest](../results/w25d4-P0tTXC/host-check.sha256)

  ```bash
  out=results/w25d4-P0tTXC
  "$out/check_cpu" cpu
  "$out/check_cpu" debug
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'PASS cuda beam patches and mixed constraint parity' "$out/cuda-host-validation.log"
  ```

- Next dependency is the checksummed host CUDA run. W26D1 follows W25D4 acceptance.

### 2026-11-22 — W25D4 (CUDA acceptance)

- Verified all six SHA-256 checksums and ran the staged check on the host RTX 3060 with driver `615.78.08`. The Euler–Bernoulli and Timoshenko patches, CUDA residency checks and 24-to-2-DOF mixed solve passed. The largest beam patch differences from CPU were `5.60e-12 N` and `1.46e-11 N mm`. In the mixed solve, displacement and rotation differences were `4.17e-17 mm` and `2.61e-18 rad`. Reaction differences were `7.11e-15 N` and `2.14e-14 N mm`, and constraint compatibility error was zero. All passed the checkpoint tolerances. [Host CUDA log](../results/w25d4-P0tTXC/cuda-host-validation.log)
- W25D4 is accepted for the device action and dense affine reduction reference. Constraint graph construction and equation reaction recovery remain on the host. W26D1, membrane and shell kinematics, is next.

### 2026-11-22 — W26D1 (CPU membrane and bending patches passed)

- Added flat affine Tri6 reference stiffnesses for a plane-stress membrane and a five-DOF Reissner–Mindlin shell. The shell uses local translations and two tangent-axis rotations. Its strain operator gives membrane strain, curvature and transverse shear. Section stiffness integrates a constant thickness measured in mm. A signed offset from the nodal plane shifts the physical midsurface along the local normal, introducing membrane–bending coupling and the parallel-axis contribution to bending. [Implementation](../solver/shell_kinematics.hpp) · [Reference kinematics](https://bleyerj.github.io/comet-fenicsx/intro/plates/plates.html)
- The rotated, skewed single-element checks covered a constant membrane strain, a constant-curvature zero-shear bend, and coupled strains at centered, positive and negative offsets. The translation-only membrane and rigid-motion checks passed. Independent through-thickness stress integration and exact quadratic edge loads agreed with the assembled response within `5.33e-15 N` force, `2.23e-15 N mm` moment and `1.39e-17 N mm` energy. These met the respective `1e-11 N`, `1e-11 N mm`, and `1e-12 N mm` tolerances. Zero thickness and degenerate geometry were rejected. [Acceptance check](../tests/check_shell_kinematics.cpp) · [Run log](../results/w26d1-JPsDVE/check.log)

  ```bash
  out=results/w26d1-JPsDVE
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_shell_kinematics.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_shell_kinematics"
  "$out/check_shell_kinematics"
  ```

- W26D1 is accepted for the flat CPU reference. W26D2 is the separate thin-shell locking-control benchmark.

### 2026-11-22 — W26D2 (CPU thin-ring benchmark passed)

- Added a two-node circular cylindrical shell strip for axially uniform motion with axial strain suppressed. The CPU element uses tangential and outward displacements and director rotation. It projects circumferential membrane strain and transverse shear onto their element means, retains constant curvature, and uses the W26D1 section stiffness. The midpoint chord derivative preserves the three in-plane rigid modes to the tested strain tolerance of `1e-14`. [Element](../solver/cylindrical_strip.hpp) · [Reference on curved-element locking](https://experts.umn.edu/en/publications/shear-and-membrane-locking-in-curved-csup0sup-elements/)
- The benchmark assembled a full ring and loaded it with a two-lobed radial line load. The independent continuous reference computes radial compliance from separate membrane, bending and shear terms. Both radius-to-thickness ratios, `20` and `2000`, converged at second order across `16, 32, 64, 128, 256` elements. At 256 elements, the relative radial-displacement errors were `5.00751e-4` and `5.02501e-4`, below `1e-3`. The maximum normalized equilibrium residual was `7.74242e-6`, below `2e-5`, with moments converted to force units by dividing by the radius. On the 64-element thin ring, compliance relative to the reference was `0.991988` with both projections, `4.99410e-5` with membrane projection alone, `5.83576e-5` with shear projection alone, and `2.69118e-5` with full integration of both raw strains. [Acceptance check](../tests/check_cylindrical_strip.cpp) · [Run log](../results/w26d2-tkIE31/check_cylindrical_strip.log)

  ```bash
  out=results/w26d2-tkIE31
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_cylindrical_strip.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_cylindrical_strip"
  "$out/check_cylindrical_strip"
  ```

- W26D2 is accepted for the circular strip CPU reference. The rebuilt W26D1 flat-shell regression produced byte-identical output. W26D3, laminate stacking and ply stress recovery, is next. [W26D1 rerun](../results/w26d2-tkIE31/check_shell_kinematics.log)

### 2026-11-22 — W26D3 (CPU laminate stiffness and ply stress passed)

- Added an orthotropic plane-stress laminate section to the CPU flat Tri6 shell reference. Plies stack along the positive normal with thickness and section offset in mm. Positive ply angles rotate the shell x axis toward y. Exact thickness moments give extensional, membrane–bending and bending stiffness, and the section uses rotated transverse shear moduli with the shell shear correction. In-plane stress recovery returns material-axis stresses in MPa on either ply's side of an interface. [Implementation](../solver/shell_laminate.hpp) · [NASA laminate theory reference](https://ntrs.nasa.gov/citations/19950009349)
- Compared all section stiffness entries for a `0°/+45°` layup with thicknesses `0.4/0.6 mm` and offset `+0.25 mm` against closed-form stiffnesses and interface integrals. The largest scaled entry error was `4.80e-16`, and the single isotropic ply matched the existing section to `9.10e-14` against a `1e-11` tolerance in both cases. The coupled Tri6 patch matched analytical energy within `1.34e-15 N mm` against `1e-12 N mm`. The recovered `+45°` ply field at three in-plane points and three thickness positions matched within `1.14e-13 MPa` against `1e-10 MPa`. The interface check resolved the stress jump. Both rebuilt W26D1 and W26D2 checks reproduced their prior logs byte-for-byte. [Acceptance check](../tests/check_shell_laminate.cpp) · [Run log](../results/w26d3-nmv3oA/check_shell_laminate.log)

  ```bash
  out=results/w26d3-nmv3oA
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_shell_laminate.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_shell_laminate"
  "$out/check_shell_laminate"
  ```

- W26D3 is accepted for the flat CPU reference. W26D4, shell device actions and FreeCAD section setup, is next.

### 2026-11-22 — W26D4 (FreeCAD CPU round trip passed, native CUDA pending)

- Added a packed MFEM action for flat Tri6 shell and Tet10 solid matrices that gathers, multiplies and scatters on the selected backend. The fixture shares all six interface translations and gives the shell its own two director rotations per node. It clamps the four solid nodes away from the interface and applies a `10 N` transverse load. The existing affine device reduction now accepts a general square operator. The check reconstructs its 30-DOF reduced matrix from backend actions and compares the solution with independent CPU assembly. Element matrix construction, dense factorization, reaction interpretation and ply recovery are host stages. [Device action](../solver/shell_device.hpp) · [Acceptance check](../tests/check_shell_solid_device.cpp)
- The fixture-driven FreeCAD reference creates an editable shell section, saves and reopens it, and supplies its geometry and offset `0°/+45°` ply stack to the check. The section identifies the face by ordered Tri6 node IDs because FreeCAD renumbers FEM elements when reopening the file. The CPU result saved and reopened with displacement, rotations, material-axis ply stress, ply sampling position and node mappings intact. Saved field values agreed with the result JSON within `1e-12` in their respective units. The reference runs through the addon Python API and the fixture executable. [Section and result setup](../addon/mfem_freecad/shell_section.py) · [Round-trip check](../tests/check_shell_solid_freecad.py) · [Saved result](../results/w26d4-29tJrA/freecad-cpu/ShellSolidResult.FCStd)
- CPU and CUDA-linked MFEM debug runs matched the assembled solution, reactions and ply stresses at reported precision. Full action differences were `9.09e-13 N` and `3.41e-13 N mm`. The maximum support force imbalance was `8.48e-14 N`, and the recomputed reduced residual was `2.01e-13` in the corresponding force or moment units. The W25D4 CPU and debug regressions reproduced their accepted logs byte-for-byte. [CPU and FreeCAD log](../results/w26d4-29tJrA/freecad-cpu.log) · [CUDA-linked debug log](../results/w26d4-29tJrA/cuda-linked-debug.log)
- The SM86 executable SHA-256 is `f6dd7129fe6b2742a0e3ca48a14ef30f382e22faef72959ca7af962f4eb9b5b4`. Local native CUDA exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0`, before launch. Host acceptance requires CUDA residency, action errors within `1e-9 N` and `1e-9 N mm`, displacement and rotation within `1e-11 mm` and `1e-11 rad`, reaction and force balance within `1e-9 N`, ply stress within `1e-9 MPa`, and the saved-field round trip within `1e-12` in each field's units. [Local CUDA log](../results/w26d4-29tJrA/cuda-local.log) · [Host manifest](../results/w26d4-29tJrA/host-check.sha256) · [CPU reference JSON](../results/w26d4-29tJrA/freecad-cpu/result.json)

  ```bash
  out=results/w26d4-29tJrA
  sha256sum -c "$out/host-check.sha256" &&
    PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_shell_solid_freecad.py "$out/check_cuda" cuda "$out/freecad-cuda" \
    > "$out/cuda-host-validation.log" 2>&1 &&
    cmp "$out/freecad-cpu/shell-solid.json" "$out/freecad-cuda/shell-solid.json" &&
    rg -F 'PASS FreeCAD cuda shell section and saved shell/solid result fields' "$out/cuda-host-validation.log"
  ```

- W26D4 remains unchecked. The next check is the native CUDA run and FreeCAD save/reopen on the same exported fixture.

### 2026-11-22 — W26D4 (CUDA acceptance)

- Verified all 12 recorded SHA-256 checksums and ran the staged FreeCAD fixture on the host RTX 3060 with driver `615.78.08`. The exported CPU and CUDA inputs matched byte for byte. CUDA residency, assembly action and the FreeCAD save/reopen checks for the laminate section, displacement, rotation and ply stress all passed. The largest action errors were `4.55e-13 N` and `3.42e-13 N mm`. Displacement, rotation and ply stress matched the CPU reference exactly at reported precision, with reaction difference `3.56e-15 N` and force imbalance below `8.58e-14 N`. [Host CUDA log](../results/w26d4-29tJrA/cuda-host-validation.log) · [Saved CUDA result](../results/w26d4-29tJrA/freecad-cuda/ShellSolidResult.FCStd)
- W26D4 is accepted for the flat fixture and device operator. Element matrix construction, reduced-system factorization, reaction interpretation and ply recovery remain on the host. W27D1, joint and bolt preload, is next.

### 2026-11-22 — W27D1 (CPU bolted contact preload passed)

- Added a small-displacement axial bolt to the dense CPU reference API. A force-controlled preload ramps the tension through a free scalar tightening DOF. Locking captures that DOF from the accepted displacement as an affine prescription for service increments. The bolt force can then change according to joint equilibrium. The reference uses the existing load schedule, trial and commit state, and affine elimination. [Bolt operator](../solver/bolt_pretension.hpp) · [Pretension convention](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEPRCRefMap/simaprc-c-pretension.htm)
- The benchmark used two elastic plate equivalents, a `0.02 mm` initial gap and three unilateral normal contact rows bound to the opposed Tri3 faces. Four preload increments reached `100 N` tension and clamp force. The service step held, loaded to `80 N` and `320 N`, then unloaded. The tightening stayed fixed at `0.100833333333 mm`. At `80 N` the bolt carried `130.515463918 N` and the clamp retained `50.5154639175 N`. At `320 N` the interface opened, and unloading recovered `100 N` tension and clamp force. Rejected preload and service trials restored displacement, accepted count, load factor and the contact cache exactly. Maximum errors against the closed form were `2.28e-13 N` in force and `3.13e-17 mm` in displacement. The largest force imbalance was `2.85e-13 N`. The limits were `1e-9 N` and `1e-12 mm`. The normal contact, increment state and multipoint constraint regressions passed. [Benchmark](../tests/check_bolt_pretension.cpp) · [Run log](../results/w27d1-YwcMcV/check_bolt_pretension.log)

  ```bash
  out=results/w27d1-YwcMcV
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_bolt_pretension.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_bolt_pretension"
  "$out/check_bolt_pretension"
  ```

- W27D1 is accepted for the axial bolt and unilateral contact CPU reference. W27D2, geometric stiffness and eigenvalue buckling, is next.

### 2026-11-22 — W27D2 (CPU column and plate eigenbuckling passed)

- Added geometric stiffness for one Euler–Bernoulli bending plane under a constant axial force and for the transverse DOFs of a flat Tri6 shell under constant membrane resultants. Compression is positive and enters the tangent as `K − λG`. The dense CPU reference uses LAPACK to solve `Gφ = μKφ` on the constrained DOFs and returns the lowest positive load factors `λ = 1/μ`. This permits a singular geometric matrix when rotations carry no geometric stiffness. The zero-load and tension-only cases returned no positive factors, and the plate's biaxial and shear geometric work matched an affine analytical check. [Implementation](../solver/linear_buckling.hpp) · [LAPACK driver](https://www.netlib.org/lapack/explore-html/d5/d2e/dsygv_8f_source.html)
- The pinned column used a `3 N` reference compression and matched the first three Euler loads and sine shapes under refinement from 12 to 24 elements. The maximum fine-mesh relative load error was `3.28e-5` against `1e-4`. The plate used a `160 × 100 × 5 mm` isotropic section and `12 N/mm` uniaxial reference compression. With hard simply supported edges, the first modes were `(2,1)`, `(1,1)`, and `(3,1)` against the analytical Navier solution with Mindlin shear flexibility. Refinement from `12×8` to `18×12` cells reduced the maximum relative load error from `2.95%` to `0.673%` against `1%`. The minimum transverse-shape correlation was `0.99999389` against `0.999`. Relative eigenpair residuals were below `1.64e-10` for the column and `8.68e-12` for the plate against `1e-8`. The W26D1 and W27D1 regressions reproduced their prior logs byte-for-byte. [Acceptance check](../tests/check_linear_buckling.cpp) · [Run log](../results/w27d2-dhLo3h/check.log) · [Euler reference](https://ocw.mit.edu/courses/16-20-structural-mechanics-fall-2002/3b23795511db23968351d780075760c0_ho5.pdf)

  ```bash
  out=results/w27d2-dhLo3h
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_linear_buckling.cpp deps/mfem-build-cpu/libmfem.a -llapack -lblas -o "$out/check_linear_buckling"
  "$out/check_linear_buckling"
  ```

- W27D2 is accepted for the dense CPU reference with prescribed prestress. W27D3, imperfection seeding and postbuckling continuation, is next.

### 2026-11-22 — W27D3 (CPU imperfect-column postbuckling passed)

- Added signed modal imperfection seeding at a selected transverse DOF, independent of the eigenvector sign. The extensible Euler–Bernoulli column uses the W27D2 elastic and unit-compression geometric matrices in one bending plane. The seeded geometry is stress-free. The von Kármán axial strain accounts for the change in bow shortening relative to that geometry and supplies the residual and consistent Jacobian to the W13D4 arc-length solver. The continuation parameter is prescribed end shortening relative to the perfect-column Euler shortening, and axial reaction is recovered separately. [Column reference implementation](../solver/column_postbuckling.hpp) · [Imperfect column equilibrium](https://ocw.mit.edu/courses/2-080j-structural-mechanics-fall-2013/5a7038cb6ca0db1dda868e9d669b6836_MIT2_080JF13_Lecture9.pdf)
- The pinned `1000 mm` column used 16 Hermite elements and the computed first eigenmode with signed midspan seeds of `±0.25 mm`. Each branch accepted 114 steps, including 85 beyond the perfect-column Euler shortening, and reached `3.03193` times that shortening at `±10.59164 mm` midspan deflection and `3035.55008 N` compression. The full paths matched the independent continuous sine solution within `0.006254 N` and `8.697e-7 mm` against limits of `0.01 N` and `1e-6 mm`. The maximum normalized transverse shape error was `2.56e-14`, and the relative directional Jacobian error was `1.24e-11`. The maximum equilibrium residual norm and scaled radius error were `3.38e-9` and `6.39e-13` against `1e-8` and `1e-12`. Both forced corrector rejections preserved the accepted displacement, shortening and orientation exactly. The W13D4 arc-length and W27D2 buckling regressions reproduced their prior logs byte-for-byte. [Acceptance check](../tests/check_column_postbuckling.cpp) · [Run log](../results/w27d3-0jTuPK/check.log)

  ```bash
  out=results/w27d3-0jTuPK
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_column_postbuckling.cpp deps/mfem-build-cpu/libmfem.a -llapack -lblas -o "$out/check_column_postbuckling"
  "$out/check_column_postbuckling"
  ```

- W27D3 is accepted for the plane extensible-column CPU reference. W27D4, GPU stability operators and eigenanalysis coverage, is next.

### 2026-11-22 — W27D4 (stability operators staged, native CUDA pending)

- Added native MFEM CSR actions for the constrained elastic matrix `K`, geometric matrix `G` and combined tangent `K − λG`. The reference assembles and packs on the CPU, samples operator columns on the selected backend, copies them to the host and solves with CPU LAPACK. The check recomputes each eigenpair residual with the selected backend's combined tangent. This is dense eigenanalysis coverage for small linear stability fixtures. The W27D3 nonlinear continuation remains on the CPU. [Operator](../solver/stability_device.hpp) · [Acceptance check](../tests/check_stability_device.cpp)
- CPU, CPU-linked debug and CUDA-linked debug passed the first three modes of a 24-DOF pinned Hermite column and a 267-DOF hard simply supported Tri6 plate with biaxial compression and shear. The largest relative action error was `4.99e-16`. Load factors and mode correlations matched at reported precision. The largest normalized eigenpair residual was `1.15e-11`. The column exercised `28/25/4` and the plate `271/268/4` elastic, geometric and combined actions respectively. The W27D2 and W27D3 checks reproduced their prior logs byte-for-byte. [CPU reference log](../results/w27d4-2ehD57/cpu.log) · [CUDA-linked debug log](../results/w27d4-2ehD57/cuda-linked-debug.log)
- The staged SM86 executable SHA-256 is `154d358fdc5b38ecd9f0eb8b00bfa48080d35cec445642b56a2e9da1472bfc7a`. The local CUDA runtime returned `cudaErrorNoDevice, visible devices=0` with exit `2` before any action. Host acceptance requires CUDA-resident vectors, relative action error at most `1e-12`, relative load-factor error at most `1e-9`, sign-independent shape correlation at least `1 − 1e-10`, and a normalized eigenpair residual at most `1e-8`. The host command reports CUDA action and residual stages with CPU LAPACK eigenanalysis. The executable links the existing workspace CUDA runtime and system LAPACK and BLAS. [Manifest](../results/w27d4-2ehD57/host-check.sha256) · [Local CUDA log](../results/w27d4-2ehD57/cuda-local.log)

  ```bash
  out=results/w27d4-2ehD57
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'Stage backends: assembly=cpu, csr_action=cuda, column_sampling=cuda, matrix_copy=host, eigensolve=cpu_lapack, eigenpair_residual_action=cuda' "$out/cuda-host-validation.log" &&
    rg -F 'PASS cuda stability operators and CPU mode parity' "$out/cuda-host-validation.log"
  ```

- W27D4 remains unchecked pending the checksummed native CUDA run.

### 2026-11-22 — W27D4 (CUDA acceptance)

- Verified all seven recorded SHA-256 checksums and ran the staged check on the host RTX 3060 with driver `615.78.08`. CUDA residency and action checks passed for the 24-DOF column and 267-DOF plate. The first three load factors and mode correlations matched the dense CPU reference at the reported precision. The maximum relative operator error was `4.99e-16` against `1e-12`, and the largest normalized eigenpair residual was `8.47e-12` against `1e-8`. [Host CUDA log](../results/w27d4-2ehD57/cuda-host-validation.log)
- The run confirmed CUDA sparse matrix actions, column sampling and eigenpair residual actions. Assembly and the LAPACK eigensolve ran on CPU. W27D4 is accepted for the small linear stability fixtures. W28D1, mass operators and initial modes, is next.

### 2026-11-22 — W28D1 (CPU beam mass and initial modes passed)

- Added consistent Hermite transverse inertia and positive HRZ diagonal lumping for one Euler–Bernoulli bending plane. The element accepts line mass in tonne/mm for N–mm–s models. Both forms preserve mass under rigid translation, and the consistent form reproduces analytical kinetic energy for an affine velocity field. The dense CPU LAPACK reference solves `Kφ = ω²Mφ`, returns mass-normalized shapes and reports roundoff-level modes at zero frequency. Singular mass and materially negative stiffness eigenvalues are rejected. [Beam mass](../solver/beam_mass.hpp) · [Modal solver](../solver/initial_modes.hpp) · [HRZ reference](https://onlinelibrary.wiley.com/doi/10.1002/eqe.4290040305)
- The first three flexible frequencies of a `1000 mm` steel beam matched the analytical pinned and free–free solutions with improving error from 12 to 24 elements. At 24 elements the maximum consistent-mass errors were `0.00165%` pinned and `0.00301%` free–free against `0.01%` each. The maximum lumped errors were `0.199%` pinned and `1.654%` free–free against `0.3%` and `2%`. The free–free case returned two zero-frequency modes with each mass form. The maximum mass-orthogonality error was `1.12e-15` against `1e-12`, and the maximum scaled eigenpair residual was `3.96e-9` against `1e-8`. The W27D4 CPU check reproduced its prior log byte-for-byte. [Acceptance check](../tests/check_beam_initial_modes.cpp) · [Run log](../results/w28d1-GxOwt9/check.log) · [Analytical beam reference](https://solidmechanics.org/Text/Chapter10_4/Chapter10_4.php)

  ```bash
  out=results/w28d1-GxOwt9
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_beam_initial_modes.cpp deps/mfem-build-cpu/libmfem.a -llapack -lblas -o "$out/check_beam_initial_modes"
  "$out/check_beam_initial_modes"
  ```

- W28D1 is accepted for the one-plane beam and dense CPU modal reference. W28D2, prestressed modes from a converged checkpoint, is next.

### 2026-11-22 — W28D2 (CPU prestressed beam modes from checkpoint passed)

- Added a pinned prismatic beam reference that solves axial end-load equilibrium at each preload increment and writes the accepted displacement and history using the existing checkpoint format. Modal recovery checks model identity, accepted load factor, state and axial equilibrium. It reconstructs signed element forces from the saved displacements and assembles the bending tangent with W27D2 geometric stiffness and W28D1 mass and modes. The reference uses small-strain axial preload and undeformed beam geometry. [Implementation](../solver/beam_prestressed_modes.hpp) · [Axial-load frequency reference](https://ntrs.nasa.gov/citations/19760006440)
- On a 24-element, `1000 mm` beam, the first frequency was `30.09758 Hz` unloaded, `23.31349 Hz` at the intermediate checkpoint with `40%` Euler compression, `13.46006 Hz` at `80%` Euler compression and `35.61194 Hz` under tension of `40%` of the Euler load. The first three frequencies and their ratios to the unloaded frequencies matched the analytical solution within the `1e-4` relative tolerance. Maximum frequency error was `1.805e-5`, and the compressed end displacement was `-0.107668411648 mm`, within `1e-12 mm` of the axial reference. The reader rejected changed section properties and a saved displacement that violated equilibrium. The eigensolver rejected the unstable `120%` Euler compression case. Checkpoint reads left the accepted data intact, and the W28D1 regression reproduced its prior log byte-for-byte. [Acceptance check](../tests/check_beam_prestressed_modes.cpp) · [Run log](../results/w28d2-wZYhQA/check.log) · [Intermediate checkpoint](../results/w28d2-wZYhQA/half.json)

  ```bash
  out=results/w28d2-wZYhQA
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_beam_prestressed_modes.cpp deps/mfem-build-cpu/libmfem.a -llapack -lblas -o "$out/check_beam_prestressed_modes"
  "$out/check_beam_prestressed_modes" "$out"
  ```

- W28D2 is accepted for the pinned-beam CPU reference. W28D3, damped harmonic response, is next.

### 2026-11-22 — W28D3 (CPU damped harmonic response passed)

- Added a dense CPU steady-state solver for a complex force at a specified angular frequency. Rayleigh damping uses `C = αM + βK`, with `α` in `1/s` and `β` in seconds. A real block system with pivoted LU solves `(K − ω²M + iωC)u = f` under the positive-exponential phasor convention. The check covers zero frequency, negative damping rejection and the singular exact undamped resonance. [Implementation](../solver/harmonic_response.hpp) · [Rayleigh damping reference](https://docs.software.vt.edu/abaqusv2026/English/SIMACAETHERefMap/simathe-c-modaldamping.htm)
- A `5 N` force on the oscillator with `5%` critical damping gave a `0.250313087161 mm` peak at `ω/ω₀ = 0.997496867163` and a `−π/2` phase at `ω₀ = 10 rad/s`. The coupled two-DOF fixture used non-diagonal mass and stiffness and complex forcing around both `5 rad/s` and `13 rad/s`. Against the independent scalar and modal formulas, maximum relative amplitude error was `8.89e-16`, phase error was `1.56e-15 rad`, and coupled dynamic residual was `8.22e-15 N`. Tolerances were `1e-12`, `1e-12 rad` and `1e-11 N`. The W28D1 and W28D2 checks reproduced their prior logs byte-for-byte. [Acceptance check](../tests/check_harmonic_response.cpp) · [Run log](../results/w28d3-AJtQfv/check.log)

  ```bash
  out=results/w28d3-AJtQfv
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_harmonic_response.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_harmonic_response"
  "$out/check_harmonic_response"
  ```

- W28D3 is accepted for the dense CPU Rayleigh-damped reference. W28D4, response-spectrum combinations and the GPU eigensolve or operator path, is next.

### 2026-11-22 — W28D4 (spectrum combinations passed, native CUDA pending)

- Added a displacement response-spectrum reference for one base-excitation direction and positive-frequency, mass-normalized modes. It reports modal participation and effective mass, interpolates pseudo-acceleration in period and combines signed modal displacements with SRSS or equal-damping CQC. Periods outside the supplied spectrum are rejected. The operator path uses MFEM CSR for the mass action `Mr`. Dense LAPACK eigenanalysis, participation projection, interpolation and combination run on the CPU. [Implementation](../solver/response_spectrum.hpp) · [CQC reference](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEANLRefMap/simaanl-c-responsespectrum.htm)
- CPU and both MFEM debug builds matched the independent two-DOF reference at `10` and `11 rad/s` with `5%` damping. The modes captured `4` and `1` tonnes out of `5` tonnes. The second-DOF envelopes were `2.42407630648 mm` with SRSS and `1.94566545004 mm` with CQC. The check covered `80%` captured mass with one retained mode, equal-frequency CQC, invariance to eigenvector sign, and six CSR mass actions. The largest absolute participation and envelope errors were `4.45e-16` and `1.78e-15 mm` against `1e-12` in the respective units. The W28D1 and W28D3 checks reproduced their prior logs byte-for-byte. [Acceptance check](../tests/check_response_spectrum.cpp) · [CPU reference log](../results/w28d4-otfqiK/cpu.log) · [CUDA-linked debug log](../results/w28d4-otfqiK/cuda-linked-debug.log)
- The SM86 executable SHA-256 is `4aea9a4b4cd8a1fae32c144955c1b15face1921eddb40fb073b5df658842a21e`. Local CUDA exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0`, before the mass action. Host acceptance requires six CUDA-resident mass actions and participation, envelope and dense CPU parity within `1e-12` in their respective units. [Manifest](../results/w28d4-otfqiK/host-check.sha256) · [Local CUDA log](../results/w28d4-otfqiK/cuda-local.log)

  ```bash
  out=results/w28d4-otfqiK
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'Stage backends: assembly=cpu, eigensolve=cpu_lapack, mass_action=cuda, projection=cpu, interpolation=cpu, combination=cpu, mass_actions=6' "$out/cuda-host-validation.log" &&
    rg -F 'PASS cuda response-spectrum combinations and modal participation' "$out/cuda-host-validation.log"
  ```

- W28D4 remains unchecked pending the checksummed native CUDA run.

### 2026-11-22 — W28D4 (CUDA acceptance)

- Verified all five recorded SHA-256 checksums and ran the staged check on the host RTX 3060 with driver `615.78.08`. All six CUDA mass actions passed device residency, with zero reported difference from the dense CPU path. The two modes captured `4` and `1` tonnes of directional mass. Maximum participation and envelope errors against the independent reference were `4.45e-16` and `1.78e-15 mm`, within the `1e-12` tolerances in their respective units. SRSS and CQC both passed. [Host CUDA log](../results/w28d4-otfqiK/cuda-host-validation.log)
- W28D4 is accepted for the CUDA mass operator. LAPACK eigensolve, participation projection, spectrum interpolation and combination ran on CPU. W29D1, Newmark and generalized-alpha time integration, is next.

### 2026-11-22 — W29D1 (CPU free vibration and numerical damping passed)

- Added a dense CPU step on constrained linear free-vibration DOFs. It advances displacement, velocity and acceleration using Newmark average acceleration or the Chung–Hulbert generalized-alpha parameters from a specified high-frequency spectral radius in `[0,1]`. Both use the same acceleration solve with scheme-specific equilibrium weights. The caller provides the accepted state and the starting acceleration. A failed solve leaves the supplied state intact. [Implementation](../solver/implicit_time_step.hpp) · [Generalized-alpha reference](https://doi.org/10.1115/1.2900803)
- A coupled oscillator with natural frequencies of `3` and `7 rad/s` matched the analytical free-vibration histories over `2 s`. Halving the step from `0.01 s` to `0.005 s` reduced displacement and velocity errors by about four for both schemes. At the fine step, the maximum displacement errors were `5.81e-4 mm` for Newmark and `8.74e-4 mm` for generalized-alpha at `ρ∞ = 0.5`. The maximum relative energy drifts were `3.78e-15` and `3.55e-5`, respectively. At `ωΔt = 10⁶`, the measured generalized-alpha spectral radii were `0.000100006`, `0.500078`, `0.900068` and `1` against targets `0`, `0.5`, `0.9` and `1` with `2e-3` tolerance. At `ωΔt = 0.02` they stayed within `8.0e-8` of one. The failed-step state check passed, and the W28D1 modal and W28D3 harmonic checks reproduced their prior logs byte-for-byte. [Acceptance check](../tests/check_implicit_time_step.cpp) · [Run log](../results/w29d1-hC3ahp/check.log)

  ```bash
  out=results/w29d1-hC3ahp
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_implicit_time_step.cpp deps/mfem-build-cpu/libmfem.a -llapack -lblas -o "$out/check_implicit_time_step"
  "$out/check_implicit_time_step"
  ```

- W29D1 is accepted for the dense CPU free-vibration reference. W29D2, initial conditions, Rayleigh damping and time-dependent loads, is next.

### 2026-11-22 — W29D2 (CPU forced transient energy and phase passed)

- Added equilibrium initialization from displacement, velocity and the initial force using `Ma₀ = f₀ − Cv₀ − Ku₀`. The Newmark and generalized-alpha steps accept beginning and ending force samples and share the harmonic Rayleigh coefficients for `C = αM + βK`. Newmark uses the end force and generalized-alpha weights the force and damping velocity consistently with displacement. The original free-vibration entry point remains available. [Time integration](../solver/implicit_time_step.hpp) · [Rayleigh coefficients](../solver/rayleigh_damping.hpp)
- The test started at `0.1 mm` and `0.4 mm/s` under an eight-cycle cosine load at `9.5 rad/s`. Its analytical reference included the decaying transient and steady response, with phase `−0.86325465294 rad`. Refinement from 160 to 320 steps per cycle reduced the displacement error by about four for both schemes. At 320 steps per cycle, maximum displacement error was `6.64e-5 mm` for Newmark and `9.96e-5 mm` for generalized-alpha at `ρ∞ = 0.5`. The largest scaled energy error was `7.20e-4`, largest phase error `5.19e-4 rad`, and largest relative fitted-amplitude error `2.85e-4`, each within its `1e-3` limit. The discrete external-work and damping balance errors were `4.62e-14 N mm` and `3.89e-5 N mm`, respectively. The generalized-alpha balance error decreased under refinement. Rebuilt W28D3 and W29D1 checks reproduced their accepted logs byte-for-byte. [Acceptance check](../tests/check_forced_transient.cpp) · [Run log](../results/w29d2-I513uW/check_forced_transient.log)

  ```bash
  out=results/w29d2-I513uW
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_forced_transient.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_forced_transient"
  "$out/check_forced_transient"
  ```

- W29D2 is accepted for the dense linear CPU transient reference. W29D3, contact and committed material rollback in implicit transient steps, is next.

### 2026-11-22 — W29D3 (CPU rebound energy and rollback passed)

- Added an undamped nonlinear Newmark CPU reference that solves endpoint equilibrium with the supplied material and contact force and tangent. Every Newton and line-search evaluation starts from committed material history. Only a converged endpoint promotes trial material and kinematics. Residual-decreasing backtracking resolved the full Newton stall near the yield transition. The fixture uses the existing unilateral penalty law with zero multipliers and the small-strain J2 return map with isotropic hardening. [Implementation](../solver/nonlinear_newmark.hpp) · [Acceptance check](../tests/check_transient_rebound.cpp)
- The fixture couples one moving mass to a massless contact tip through a J2 shear element. It starts with `22.5 N mm` of kinetic energy, closes, yields, unloads and reopens. The independent turning-point reference balances elastic shear, contact penalty, hardening and plastic dissipation. Halving the step from `0.0004 s` to `0.0002 s` reduced the maximum energy-budget error from `2.286e-3` to `5.715e-4 N mm` against `0.005 N mm`. The fine case recovered `22.6263241 mm/s` versus `22.6260977 mm/s` and equivalent plastic strain `0.00947650284` versus `0.00947696058`. Errors passed `0.005 mm/s` and `5e-6`. Upon separation, the fine case retained `12.79876356 N mm` of kinetic energy and `0.22451027 N mm` of hardening energy, with `9.47650284 N mm` of plastic dissipation. Both forced Newton rejections wrote a plastic trial, preserved accepted displacement, velocity, acceleration and serialized material state exactly, and retried identically to a clean step. The W29D2 and W21D3 checks reproduced their prior logs byte-for-byte. [Run log](../results/w29d3-oaz1DF/check.log)

  ```bash
  out=results/w29d3-oaz1DF
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_transient_rebound.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_transient_rebound"
  "$out/check_transient_rebound"
  ```

- W29D3 is accepted for the undamped nonlinear Newmark CPU reference. W29D4, CPU/CUDA transient convergence and restart, is next.

### 2026-11-22 — W29D4 (CPU restart and FreeCAD round trip passed, native CUDA pending)

- Added fixed-step checkpointing of accepted step, timestamp, displacement, velocity and acceleration, with atomic writes and checks for model identity, time increment and state shape. The linear Newmark fixture assembles and updates on the host and can send the effective acceleration solve to cuBLAS pivoted LU. Initialization, checkpointing and FreeCAD import run on the CPU. The W29D3 nonlinear contact and material reference remains on the CPU. [Checkpoint code](../solver/transient_checkpoint.hpp) · [CUDA solve](../solver/transient_cuda_solve.hpp) · [Acceptance fixture](../tests/check_transient_restart_device.cpp)
- The damped, forced two-DOF CPU fixture matched the analytical displacement with maximum errors of `0.00147978 mm` at `0.01 s` steps and `0.000370049 mm` at `0.005 s` steps. Restart from accepted step `173` at `0.865 s` reproduced all `401` uninterrupted frames exactly and rejected a changed time increment. CPU and CUDA-linked CPU histories matched byte-for-byte. The headless FreeCAD fixture saved and reopened native FEM results at `0`, `0.865` and `2 s`, preserving nodal displacement, velocity and acceleration within `1e-12` in each field's units. Rebuilt W29D2 and W29D3 checks reproduced their prior logs byte-for-byte. [CPU log](../results/w29d4-G4KeID/cpu.log) · [CPU history](../results/w29d4-G4KeID/cpu/transient-history.json) · [FreeCAD check](../tests/check_transient_freecad.py) · [Saved results](../results/w29d4-G4KeID/cpu/Transient.FCStd)
- Local CUDA exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0`, before cuBLAS. The staged SM86 binary SHA-256 is `2d75b38680c2b3898f25c5e255e204c9b038614c73825dd69f3c3236c4849cb1`. Host acceptance requires 1000 CUDA-resident acceleration solves, second-order refinement, exact restart within CUDA, matching CPU/CUDA timestamps, and full-history differences at most `1e-10 mm`, `1e-10 mm/s` and `1e-9 mm/s²`. The headless FreeCAD round trip must preserve the CUDA results as well. [Manifest](../results/w29d4-G4KeID/host-check.sha256) · [Local CUDA log](../results/w29d4-G4KeID/cuda-local.log)

  ```bash
  out=results/w29d4-G4KeID
  sha256sum -c "$out/host-check.sha256" &&
    mkdir -p "$out/host" &&
    "$out/check_cuda" cuda "$out/host" > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'linear_solve=cuda_cublas, update=cpu, checkpoint=cpu, cuda_solves=1000' "$out/cuda-host-validation.log" &&
    rg -F 'PASS cuda implicit transient convergence and restart' "$out/cuda-host-validation.log" &&
    PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_transient_freecad.py "$out/host/transient-history.json" "$out/host/Transient.FCStd" \
    "$out/cpu/transient-history.json" >> "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'PASS FreeCAD cuda timestamped transient result round trip' "$out/cuda-host-validation.log"
  ```

- W29D4 remains unchecked pending native CUDA history parity and FreeCAD save/reopen on the host.

### 2026-11-22 — W29D4 (CUDA acceptance)

- Verified all ten SHA-256 checksums and ran the staged linear transient fixture on the host RTX 3060 with driver `615.78.08`. It completed 1,000 cuBLAS acceleration solves and reproduced all 401 time-history frames exactly after restarting at `0.865 s`. Halving the time step reduced displacement error by a factor of `3.999`, consistent with second-order convergence.
- CPU and CUDA timestamps matched exactly. Maximum CPU/CUDA differences were `1.00e-15 mm`, `5.33e-15 mm/s` and `4.09e-14 mm/s²` for displacement, velocity and acceleration. All three fields and their timestamps passed the FreeCAD save/reopen checks. Assembly, time updates and checkpointing ran on CPU. W29D4 is accepted for this linear transient fixture. [CUDA validation log](../results/w29d4-G4KeID/cuda-host-validation.log) · [Saved FreeCAD result](../results/w29d4-G4KeID/host/Transient.FCStd)
- W30D1, explicit central difference and a lumped-mass device update, is next.

### 2026-11-22 — W30D1 (CPU bar wave passed, native CUDA pending)

- Added fixed-step central differences with positive diagonal mass. Initialization obtains the preceding half-step velocity from the initial force and velocity. Each step updates half-step velocity and integer-time displacement in a single MFEM kernel. The caller supplies the time step and assembled force. In the wave reference, CPU assembly builds a free axial bar with lumped nodal mass. The selected backend computes the CSR restoring force, updates the state and records the two gauges. [Stepper](../solver/central_difference.hpp) · [Acceptance check](../tests/check_explicit_wave.cpp)
- A right-traveling Gaussian pulse crossed gauges `1200 mm` apart before end reflections returned. The `1600`-element result was `231.298797 µs` against `231.269787 µs` from the analytical bar wave speed, a relative error of `1.255e-4` against `1e-3`. The maximum fine waveform error was `1.805e-5 mm` against `5e-5 mm` and dropped by a factor of `4.024` from `800` elements. The constant-force update also passed. Both debug builds reproduced the fine CPU trace, final displacement and final half-step velocity exactly. The W29D4 CPU history reproduced its prior file byte-for-byte. [CPU log](../results/w30d1-OZcU2a/cpu.log) · [CUDA-linked debug log](../results/w30d1-OZcU2a/cuda-linked-debug.log) · [Bar wave reference](https://ntrs.nasa.gov/api/citations/19720008223/downloads/19720008223.pdf)
- Local native CUDA exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0`, before any kernel. The staged SM86 executable SHA-256 is `47ee23c1540fd22f6fd7bab5757bde180a0304490a9c898efe9bb10cb3906a55`. Host acceptance requires CUDA residency, the same analytical checks over `2029` steps, trace and final displacement parity within `1e-12 mm`, and final half-step velocity parity within `1e-7 mm/s`. [Manifest](../results/w30d1-OZcU2a/host-check.sha256) · [CPU reference](../results/w30d1-OZcU2a/cpu.json) · [Local CUDA log](../results/w30d1-OZcU2a/cuda-local.log)

  ```bash
  out=results/w30d1-OZcU2a
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda "$out/cuda-host.json" "$out/cpu.json" > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'Stage backends: assembly=cpu, force=cuda, update=cuda, recording=cuda, comparison=cpu, wave_steps=2029' "$out/cuda-host-validation.log" &&
    rg -F 'PASS cuda lumped central difference and wave travel time' "$out/cuda-host-validation.log"
  ```

- W30D1 remains unchecked pending the checksummed native CUDA run.

### 2026-11-22 — W30D1 (CUDA acceptance)

- Verified all four SHA-256 checksums and ran the staged bar-wave check on the RTX 3060 with driver `615.78.08`. All 2,029 force, update and recording steps used CUDA and passed the residency checks. On the 1,600-element mesh, travel time was `231.298797 µs` versus the analytical `231.269787 µs`, a relative error of `1.255e-4`. The fine waveform error was `1.805e-5 mm`, about four times smaller than on the 800-element mesh. Maximum CPU/CUDA differences were `1.31e-16 mm` for the recorded trace, `1.37e-16 mm` for final displacement and `1.22e-10 mm/s` for final half-step velocity, within the stated limits. [Host CUDA log](../results/w30d1-OZcU2a/cuda-host-validation.log) · [Wave history](../results/w30d1-OZcU2a/cuda-host.json)
- W30D1 is accepted. W30D2, stable time-step estimation and controlled mass scaling, is next.

### 2026-11-22 — W30D2 (CPU stability limit and mass scaling passed)

- Added CPU step planning for an undamped constrained linear system with symmetric positive semidefinite stiffness and positive diagonal mass. Absolute row sums of `M⁻¹K` bound the largest squared frequency. The planner returns the conservative `2/ω` limit, its safety-adjusted step and the controlling DOF. Selective mass scaling raises only diagonal entries needed to reach the target safety-adjusted step. It enforces both a local scaling factor and a total added diagonal mass budget and reports the number of changed entries and the amount added. The original mass remains available for comparison. [Implementation](../solver/explicit_step_limit.hpp) · [Explicit time-step reference](https://docs.software.vt.edu/abaqusv2026/English/SIMACAETHERefMap/simathe-c-expdynamic.htm)
- The equal-mass spring case made the row bound exact. For unequal masses, the conservative bound was `0.316227766 s` against the analytical limit of `0.4 s`. With a `0.9` safety factor, the requested `0.45 s` step added `1.5 tonnes` to one DOF, `30%` of the original total, with a largest factor of `2.5`. This gave a `0.5 s` conservative bound against the scaled analytical limit of `0.554700196 s`. In 120 central-difference steps the maximum displacement stayed at `1 mm` at `99%` of each analytical limit and grew beyond `1e6 mm` at `101%`. The target step was unstable with the original masses and bounded after scaling. Both insufficient budgets were rejected, an already-safe target left mass unchanged and the W30D1 CPU wave history reproduced its accepted reference byte-for-byte. [Acceptance check](../tests/check_explicit_step_limit.cpp) · [Run log](../results/w30d2-eaxjgv/check.log)

  ```bash
  out=results/w30d2-eaxjgv
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_explicit_step_limit.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_explicit_step_limit"
  "$out/check_explicit_step_limit"
  ```

- W30D2 is accepted for the undamped linear CPU planner. W30D3, dynamic contact and energy reporting, is next.

### 2026-11-22 — W30D3 (CPU deformable impact momentum and energy passed)

- Connected W30D1 lumped central differences to linear elastic restoring forces and fixed small-displacement frictionless contact rows. The contact evaluation uses zero normal multipliers for a unilateral penalty. The reference reports kinetic energy and momentum at the displacement time by synchronizing the half-step velocity with the current force. It also reports elastic strain energy, penalty energy and maximum penetration. [Implementation](../solver/explicit_contact_dynamics.hpp)
- Two free elastic bars with 20 axial elements each closed a `0.1 mm` gap, deformed and separated. From `1.44 N mm` initial kinetic energy, the fine run reached `0.699747 N mm` internal energy and `0.0376455 N mm` contact energy at their respective peaks. Halving the step from `4.02492` to `2.01246 µs` reduced peak total energy error from `2.2003e-4` to `4.2913e-5 N mm` against a `0.2%` relative limit. Peak absolute momentum error was below `1.36e-16 N s` across both runs against `1e-12 N s`. The receiving bar retained `0.0237609 N s` of the initial `0.024 N s`, matching integrated contact impulse within `1e-12 N s`. Transferred momentum changed by `0.0885%` of initial momentum under refinement, within `0.1%`. The fine run saved 1392 frames. The W30D2 and W29D3 checks reproduced their prior logs byte-for-byte. [Acceptance check](../tests/check_explicit_impact.cpp) · [Run log](../results/w30d3-AsQozp/check.log) · [Impact history](../results/w30d3-AsQozp/impact-history.json)

  ```bash
  out=results/w30d3-AsQozp
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_explicit_impact.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_explicit_impact"
  "$out/check_explicit_impact" "$out/impact-history.json"
  ```

- W30D3 is accepted for fixed-row frictionless contact on the undamped linear CPU reference. W30D4, explicit impact and prestress transfer parity with FreeCAD energy history, is next.

### 2026-11-22 — W30D4 (CPU prestress and FreeCAD energy passed, native CUDA pending)

- Added transfer from a validated converged elastic checkpoint. It checks full static force equilibrium under the held loads, retains the accepted displacement and reinitializes the half-step velocity under the released loads. The fixed-row impact path uses MFEM for the sparse elastic action and central-difference update. Checkpoint loading, contact evaluation and energy reporting run on CPU. Debug-device testing caught a host pointer retained across the sparse device action. Reacquiring its host view resolved the failure. The CUDA build also needed an explicit type for the fixed contact axes. The rebuilt W30D3 unloaded impact reproduced its log and history byte-for-byte. [Prestress transfer](../solver/explicit_prestress.hpp) · [Fixture](../tests/check_explicit_prestress.cpp)
- The static solve applied `5 N` of balanced tension to the incident bar. Releasing the loads and launching the bar retained the expected `0.025 N mm` of initial strain energy. Across `4.02492`, `2.01246` and `1.00623 µs` steps, the maximum aligned contact-tip difference fell from `2.025e-4 mm` to `4.784e-5 mm`. The finest peak energy error was `1.060e-5 N mm` and peak momentum error `4.86e-17 N s`. Both debug builds matched the CPU trajectory and energies exactly. The headless FreeCAD check saved and reopened all 2781 timestamps and kinetic, internal and contact energies with zero field error. [CPU log](../results/w30d4-4lBDDJ/cpu.log) · [CUDA-linked debug log](../results/w30d4-4lBDDJ/cuda-linked-debug.log) · [FreeCAD importer](../addon/mfem_freecad/explicit_energy_results.py) · [Saved FreeCAD history](../results/w30d4-4lBDDJ/EnergyCPU.FCStd)
- Local CUDA exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0` before launch. The staged SM86 executable SHA-256 is `23f4e4211d4f32e5c91782bcdfffe8159044a47735fa784d2cfe2f1078bfbfd1`. The host check uses the same static checkpoint, requires CUDA-resident update outputs, runs `4865` explicit steps across the three refinements and checks fine-history trajectory and energy parity within `1e-10 mm` and `1e-9 N mm`. The FreeCAD check requires the saved timestamps and energy fields within `1e-12` in their respective units. [Host manifest](../results/w30d4-4lBDDJ/host-check.sha256) · [Static checkpoint](../results/w30d4-4lBDDJ/preload.json) · [Local CUDA log](../results/w30d4-4lBDDJ/cuda-local.log)

  ```bash
  out=results/w30d4-4lBDDJ
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda "$out/preload.json" "$out/cuda-host.json" "$out/cpu.json" > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'Stage backends: prestress_load=cpu, elastic_action=cuda, contact=cpu, update=cuda, energy=cpu, steps=4865' "$out/cuda-host-validation.log" &&
    rg -F 'PASS cuda explicit prestress transfer and impact refinement' "$out/cuda-host-validation.log" &&
    PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_explicit_energy_freecad.py "$out/cuda-host.json" "$out/EnergyCUDA.FCStd" \
    >> "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'PASS FreeCAD cuda explicit energy history' "$out/cuda-host-validation.log"
  ```

- W30D4 remains unchecked pending the native CUDA history comparison and FreeCAD energy save/reopen on the host.

### 2026-11-22 — W30D4 (CUDA acceptance)

- Verified all 12 recorded SHA-256 checksums and ran the staged check on the host RTX 3060 with driver `615.78.08`. The static checkpoint transferred `0.025 N mm` of initial strain energy. Across the three refinements, the test completed 4,865 explicit steps and the aligned trajectory differences fell from `2.025e-4 mm` to `4.784e-5 mm`. Fine-history CPU/CUDA differences were `1.34e-15 mm` for trajectory and `2.91e-13 N mm` for energy, below `1e-10 mm` and `1e-9 N mm`. [Host CUDA log](../results/w30d4-4lBDDJ/cuda-host-validation.log)
- The elastic action and state update used CUDA. Prestress loading, contact and energy reporting used CPU. FreeCAD saved and reopened all 2,781 timestamps and energy frames with zero field error. [Saved CUDA energy history](../results/w30d4-4lBDDJ/EnergyCUDA.FCStd)
- W30D4 is accepted for the prestressed bar fixture. W31D1, conduction and heat capacity operators, is next.

### 2026-11-22 — W31D1 (CPU curved Tet10 thermal convergence passed)

- Added scalar isotropic Tet10 volume conduction in W/K, consistent heat capacity in J/K and a consistent nodal heat source in W. The reference reuses the validated curved geometry and physical gradients. Degree-seven quadrature integrates the consistent capacity polynomial on a quadratic map. Uniform temperature produced zero conduction within `1e-12 W`, and total heat capacity matched the unit-volume reference within `1e-11 J/K`. [Operators](../solver/thermal_tet10.hpp) · [MFEM heat conduction reference](https://docs.mfem.org/4.9/ex16_8cpp_source.html)
- The manufactured check reused the W03D3 curved mesh geometry and prescribed boundary nodes. For the steady field `T = z³`, the last two spatial orders were `2.997` and `2.999`, and the L2 error on 3072 cells was `4.176e-5 K mm^1.5` against `1e-4`. For `T = e^(-t)x(1−x)`, which is represented exactly in space on this map, 8, 16 and 32 backward Euler steps over `1 s` gave temporal orders `1.028` and `1.016`. The final L2 error was `1.227e-4 K mm^1.5` against `2e-4`. The fixture allocates ten connectivity entries explicitly and starts the CG solve from zero, correcting its initial validation failures. The address and undefined-behavior sanitizer run reproduced the accepted output with leak detection disabled because LeakSanitizer could not inspect the process in this environment. The rebuilt Tet10 geometry check also passed. [Acceptance check](../tests/check_thermal_tet10.cpp) · [Run log](../results/w31d1-VnLZTW/check.log) · [Sanitizer log](../results/w31d1-VnLZTW/sanitizer.log)

  ```bash
  out=results/w31d1-VnLZTW
  mesh=results/w03d3-CfHi3h/manufactured
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_thermal_tet10.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_thermal_tet10"
  "$out/check_thermal_tet10" "$mesh/n2.job.json" "$mesh/n4.job.json" "$mesh/n8.job.json"
  ```

- W31D1 is accepted for the curved Tet10 CPU volume reference. W31D2, flux, convection and radiation face terms, is next.

### 2026-11-22 — W31D2 (CPU thermal face balance and radiation tangent passed)

- Added consistent Tri6 boundary residuals for prescribed inward flux, convection and gray-body radiation. The residual measures outward heat flow in W. Convection uses a fixed ambient temperature and radiation uses a fixed surroundings temperature in kelvin. The consistent temperature tangent in W/K holds the supplied geometry fixed and reuses the existing curved surface quadrature. [Face operators](../solver/thermal_tri6.hpp) · [Stefan–Boltzmann constant](https://physics.nist.gov/cgi-bin/cuu/Value?sigma)
- One planar Tet10 with separate inlet and cooling faces converged in four Newton updates. An independent surface integration recovered `0.0075 W` each for inward and outward heat, with a `6.26e-16 W` imbalance against `1e-12 W`. The curved face used the analytical map `(u,v,−uv/2)`. Its prescribed flux and radiation matched independent area integration within `1e-13 W`. The radiation tangent was symmetric with positive directional work and matched centered differences to `4.40e-11` relative error against `1e-9`. Equal temperatures canceled the radiation, a colder face absorbed heat, and negative radiation temperatures were rejected. The rebuilt Tri6 surface check passed and the W31D1 volume check reproduced its prior log byte-for-byte. [Acceptance check](../tests/check_thermal_faces.cpp) · [Run log](../results/w31d2-2MDrFK/check_thermal_faces.log)

  ```bash
  out=results/w31d2-2MDrFK
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_thermal_faces.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_thermal_faces"
  "$out/check_thermal_faces"
  ```

- W31D2 is accepted for the fixed-geometry Tri6 CPU reference. W31D3, GPU thermal operators, is next.

### 2026-11-22 — W31D3 (thermal device actions staged, native CUDA pending)

- Added packed quadrature actions for curved Tet10 diffusion and capacity and Tri6 flux, convection and radiation. The selected MFEM backend gathers nodal fields, evaluates the quadrature contractions, and scatters to shared nodes. The host validates and packs volume or supplied current face geometry. Face temperature tangents hold that geometry fixed, and the host checks error flags returned by the face kernel. Volumetric source callbacks remain on the CPU. The boundary law is shared by the CPU and device paths. [Device actions](../solver/thermal_device.hpp) · [Acceptance check](../tests/check_thermal_device.cpp)
- CPU and both MFEM debug builds passed on two Tet10 cells sharing a curved face, with separate thermal properties, and on two faces repacked after motion. Maximum differences from assembled CPU were `2.29e-13 W` for diffusion, `2.85e-14 J` for capacity, zero for the face residual and `1.36e-20 W` for the face temperature tangent action. Uniform temperature gave zero diffusion. Moving the faces changed the residual by `1.467e-3 W`, and negative radiation temperatures were rejected. The W31D1 and rebuilt W31D2 regressions matched their accepted logs byte-for-byte. [CPU reference log](../results/w31d3-MkH8DG/cpu.log) · [CUDA-linked debug log](../results/w31d3-MkH8DG/cuda-linked-debug.log)
- The staged SM86 executable SHA-256 is `19145c1cc550cc1832c8b8d933405151c13fde0ef0b1f2cfd5a3d684552ff094`. Local native CUDA exited `2` at `cudaGetDeviceCount` with `cudaErrorNoDevice, visible devices=0` before launch. Host acceptance requires CUDA residency and differences within `1e-12 W` for diffusion, `1e-11 J` for capacity, and `1e-13 W` for the face residual and temperature tangent action. [Host manifest](../results/w31d3-MkH8DG/host-check.sha256) · [Local CUDA log](../results/w31d3-MkH8DG/cuda-local.log)

  ```bash
  out=results/w31d3-MkH8DG
  sha256sum -c "$out/host-check.sha256" &&
    "$out/check_cuda" cuda tests/fixtures/curved_tet10_v2.json > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'Stage backends: geometry_and_packing=cpu, diffusion=cuda, capacity=cuda, boundary_residual=cuda, boundary_temperature_tangent=cuda, validation=cpu' "$out/cuda-host-validation.log" &&
    rg -F 'PASS cuda curved thermal volume and deformed-face parity' "$out/cuda-host-validation.log"
  ```

- W31D3 remains unchecked pending the checksummed native CUDA run.

### 2026-11-22 — W31D3 (CUDA acceptance)

- Verified all seven SHA-256 checksums and ran the staged check on the RTX 3060 with driver `615.78.08`. Curved Tet10 diffusion and capacity agreed with assembled CPU within `2.29e-13 W` and `4.27e-14 J`, below `1e-12 W` and `1e-11 J`. Uniform temperature produced zero diffusion. Deformed Tri6 boundary residual and temperature tangent differences were `1.74e-18 W` and `6.78e-21 W`, below `1e-13 W`. [Host CUDA log](../results/w31d3-MkH8DG/cuda-host-validation.log)
- CUDA residency and stage checks passed for diffusion, capacity, boundary residual and boundary temperature tangent. Geometry packing and validation used CPU. W31D3 is accepted. W31D4, FreeCAD thermal steps and results, is next.

### 2026-11-22 — W31D4 (saved FreeCAD thermal workflow passed)

- Added a persistent MFEM thermal step with a Tet10 mesh link, prescribed node temperatures, exterior Tri6 convection, and one set of constant isotropic thermal properties. A zero time step gives a steady solve. A positive time step uses consistent heat capacity and equal backward Euler increments. The **Thermal step** command in the MFEM Solid workbench creates the step from a selected FEM volume mesh and runs it from the selected step. Point **Thermal Executable** to the CPU build of `mfem-thermal`. Each run adds native temperature frames in kelvin with timestamps, node mapping and the actual CPU backend. The solve uses fixed geometry and requires contiguous mesh node IDs because FreeCAD compacts sparse IDs on reopening. [FreeCAD step](../addon/mfem_freecad/thermal_step.py) · [CPU CLI](../solver/thermal_main.cpp)
- The FreeCAD 1.1.4 check built a 1 mm slab with six Tet10s, 27 nodes and two convection triangles. It saved and reopened the inputs, ran the CPU executable, saved and reopened the native result, and reran it with zero temperature difference. The maximum error against the linear slab solution was `5.51e-12 K` against `1e-8 K`. The difference between independently integrated convection and the analytical conductive heat rate was `8.81e-16 W` against `1e-11 W`. Partial convection selections and duplicate convection faces were rejected. All 20 transient temperature fields and timestamps survived save/reopen exactly, and their maximum differences from steady state at 1 s and 20 s were `11.1 K` and `9.66e-13 K`. A separate live FreeCAD check used the registered GUI command to rerun the saved result and pass all 27 temperatures to the native color mapping. [Acceptance check](../tests/check_thermal_freecad.py) · [Headless log](../results/w31d4-f27ENR/check.log) · [Live GUI log](../results/w31d4-f27ENR/gui.log) · [Saved convection example](../results/w31d4-f27ENR/ConvectionResult.FCStd)
- The W31D1 curved volume, W31D2 face balance and W31D3 CPU device-path regressions also passed. Usage at entry was 68% used in the five-hour window and 49% used in the weekly window.

  ```bash
  out=results/w31d4-f27ENR
  cmake -S . -B "$out/build" -DMFEM_DIR="$PWD/deps/mfem-build-cpu" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-Wall -Wextra -Werror"
  cmake --build "$out/build" --target mfem-thermal
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_thermal_freecad.py "$out/build/mfem-thermal" "$out"
  ```

- W31D4 is accepted. W32D1, thermal expansion and sequential field transfer, is next.

### 2026-11-22 — W32D1 (sequential Tet10 thermal expansion and constrained bar passed)

- Added one-way transfer from `mfem-thermal` to assembled CPU linear isotropic Tet10 elasticity. The v2 mechanical job accepts `"thermal_expansion": {"temperature_result": "thermal.result.json", "reference_temperature_K": 293.15, "coefficient_per_K": 1.2e-5}`. Relative paths are resolved beside the mechanical job. Optional `frame` selects a one-based accepted thermal frame and defaults to the last. Regenerate older thermal results with the rebuilt `mfem-thermal` to include the result schema and coordinates. The transfer validates matching IDs and coordinates independently of row order. The mechanical result records the selected frame, time and temperatures in mechanical row order. The solve integrates the interpolated eigenstrain as a consistent load and subtracts it in stress recovery. Support reactions include thermal effects and `applied_force_N` reports external mechanical loads. [Transfer and assembly](../solver/tet10_thermal_expansion.hpp) · [Mechanical solve](../solver/tet10_cpu_solve.hpp) · [Stress recovery](../solver/tet10_results.hpp) · [Thermal output](../solver/thermal_main.cpp)
- Reused the six-element FreeCAD slab and applied 100 K of heating. The axially restrained bar with lateral symmetry produced end reactions of `+1.2 N` and `−1.2 N`. The maximum end-force error was `5.47e-12 N` against `1e-8 N`. Maximum errors were `6.54e-12 K` in temperature against `1e-8 K`, `4.64e-15 mm` in displacement against `1e-10 mm`, and `1.56e-11 MPa` in stress against `1e-8 MPa`. A nonuniform first transient frame transferred exactly with reversed mechanical rows. Its fully restrained nodal and element-mean stresses matched the hydrostatic and analytical Tet10-average references within `8.88e-16 MPa` and `1.11e-15 MPa`, respectively, against `1e-8 MPa`. Mismatched coordinates, unknown IDs, invalid frame indices and CUDA requests failed explicitly. [Acceptance check](../tests/check_thermal_expansion.py) · [Check log](../results/w32d1-uxq2ZE/check.log)
- The rebuilt W31D4 FreeCAD check, unheated Tet10 stress and 23 CLI validation cases, and existing v1 CPU validation and deformable-contact suites passed on the isolated build. Usage at entry was 75% used in the five-hour window and 50% used in the weekly window. Near closeout it was 78% and 51%. [FreeCAD](../results/w32d1-uxq2ZE/w31d4.log) · [Tet10 stress](../results/w32d1-uxq2ZE/tet10-results.log) · [Tet10 validation](../results/w32d1-uxq2ZE/tet10-validation.log) · [v1 validation](../results/w32d1-uxq2ZE/v1-validation.log) · [v1 contact](../results/w32d1-uxq2ZE/v1-contact.log)

  ```bash
  out=results/w32d1-uxq2ZE
  cmake -S . -B "$out/build" -DMFEM_DIR="$PWD/deps/mfem-build-cpu" -DCMAKE_BUILD_TYPE=Release
  cmake --build "$out/build" --target mfem-solid mfem-thermal -j2
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_thermal_freecad.py "$out/build/mfem-thermal" "$out"
  PYTHONDONTWRITEBYTECODE=1 python tests/check_thermal_expansion.py "$out/build/mfem-thermal" "$out/build/mfem-solid" "$out"
  ```

- W32D1 is accepted. W32D2, gap/pressure-dependent thermal contact conductance, is next.

### 2026-11-22 — W32D2 (CPU thermal contact closing and opening passed)

- The CPU thermal CLI accepts optional `thermal_contact` interfaces with outward `first_tri6` and `second_tri6` node rows. Each integration sample supplies `first_uv`, `second_uv`, `area_weight_mm2`, and either one constant state or one `{gap_mm, pressure_MPa}` state per thermal increment. The linear law uses `touching_W_per_mm2_K × max(0, 1 − max(gap_mm, 0) / cutoff_mm) + slope_W_per_mm2_K_MPa × pressure_MPa`. Positive gaps require zero pressure. The symmetric interface matrix exchanges heat conservatively and each accepted frame reports the outward heat on both sides and the area-integrated conductance. Pairing, sample coordinates, area weights and mechanical state are supplied explicitly. The thermal solve holds the sample mapping fixed. [Contact law and sample assembly](../solver/thermal_contact.hpp) · [CPU CLI](../solver/thermal_main.cpp)
- Two Tet10 slabs with a 1 mm² interface ran four 1 s backward Euler increments with a positive gap, touching, compression, and reopening beyond the cutoff. Power leaving the hot side was `0.0137369342`, `0.0280405268`, `0.0300560217`, and exactly `0 W`. Peak interface heat imbalance was `3.47e-18 W` against `1e-13 W`. Independent cold-body storage, convection and interface flux balanced within `4.94e-15 W` against `1e-11 W`. Separate steady solutions matched the analytical series-resistance heat flow within `6.91e-15 W` against `1e-11 W`. Integrated conductance matched within `1.73e-18 W/K` against `1e-14 W/K`. The solver rejected an open unanchored steady body, positive pressure with an open gap, and a sample history of the wrong length. [Acceptance check](../tests/check_thermal_contact.py) · [Check log](../results/w32d2-Cwv7HE/check.log) · [Transient job](../results/w32d2-Cwv7HE/closing-opening.job.json)
- W31D4 FreeCAD convection round trip and W32D1 sequential expansion also passed with the rebuilt thermal CLI. Usage was 79% used in the five-hour window and 51% in the weekly window at entry, and 81% and 51% near closeout. [FreeCAD regression](../results/w32d2-Cwv7HE/w31d4.log) · [Expansion regression](../results/w32d2-Cwv7HE/w32d1.log)

  ```bash
  out=results/w32d2-Cwv7HE
  cmake -S . -B "$out/build" -DMFEM_DIR="$PWD/deps/mfem-build-cpu" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-Wall -Wextra -Werror"
  cmake --build "$out/build" --target mfem-thermal
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_thermal_freecad.py "$out/build/mfem-thermal" "$out"
  PYTHONDONTWRITEBYTECODE=1 python tests/check_thermal_contact.py "$out/build/mfem-thermal" "$out"
  ```

- W32D2 is accepted. W32D3, partitioning frictional dissipation into interface heat, is next.

### 2026-11-22 — W32D3 (partitioned frictional heat conserved)

- The CPU thermal CLI accepts optional `frictional_dissipation_N_mm_per_mm2` on each supplied accepted contact sample state. This is incremental dissipated work per area. One constant state supplies the same incremental work each step. For positive work, the state requires compressive contact and a positive thermal time step. The solver converts all of the work into mean heat power using the sample area, `1e-3 J/(N mm)` and the step duration. `first_heat_fraction` on the interface defaults to 0.5 and the second surface receives the complement. The two Tri6 shape functions distribute the incoming sources. Result frames report both frictional powers in W alongside the signed conductive exchange. The CPU thermal route consumes an explicit accepted work history. [Interface source](../solver/thermal_contact.hpp) · [Thermal CLI](../solver/thermal_main.cpp)
- Two insulated Tet10 slabs used an analytical Coulomb sliding history over a 1 mm² interface with `2 MPa` sliding traction, `0.3 mm` forward plastic slip and `0.4 mm` reverse plastic slip. The `0.25 s` sticking and open increments generated zero heat. The `1.4 mJ` of sliding work produced `0.42 mJ` and `0.98 mJ` of stored heat without interfacial conduction, as expected for the 30/70 split. With interfacial conduction, stored heat redistributed while both bodies' independent heat budgets balanced. For the two runs the peak partition error was `1.08e-19 J`, peak per-body step error was `6.83e-16 J`, and peak total energy error was `4.10e-15 J`, all against `1e-12 J`. Negative work, positive work during opening or a steady solve, and an invalid heat fraction failed clearly. [Sliding benchmark](../tests/check_frictional_heat.py) · [Run log](../results/w32d3-iVGZEF/check.log)
- W31D4 FreeCAD convection, W32D1 sequential thermal expansion, and W32D2 opening/closing regressions passed. Usage at entry was 82% used in the five-hour window and 52% used in the weekly window. Near closeout the five-hour window had reset to 1% used and the weekly window remained at 52%. [FreeCAD regression](../results/w32d3-iVGZEF/w31d4.log) · [Expansion regression](../results/w32d3-iVGZEF/w32d1.log) · [Conductance regression](../results/w32d3-iVGZEF/w32d2.log)

  ```bash
  out=results/w32d3-iVGZEF
  cmake -S . -B "$out/build" -DMFEM_DIR="$PWD/deps/mfem-build-cpu" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-Wall -Wextra -Werror"
  cmake --build "$out/build" --target mfem-thermal
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_thermal_freecad.py "$out/build/mfem-thermal" "$out"
  PYTHONDONTWRITEBYTECODE=1 python tests/check_frictional_heat.py "$out/build/mfem-thermal" "$out"
  ```

- W32D3 is accepted. W32D4, the coupled thermal/mechanical residual and block tangent, is next.

### 2026-11-22 — W32D4 (coupled CPU reference passed, native CUDA pending)

- Added `mfem-thermoelastic cpu|cuda JOB.json RESULT.json` for small-strain reversible Tet10 thermoelasticity. The bounded case uses quasi-static isotropic mechanics, insulated fixed reference geometry, consistent heat capacity, heat diffusion, homogeneous mechanical constraints, nodal loads, and backward Euler. The reference temperature and thermal coefficients are uniform, and the two-way terms use the same expansion coupling matrix with the reciprocal transpose in the heat equation. The accepted frames report force and heat residuals, reactions, displacement, temperature and the discrete quadratic availability budget. The budget includes mechanical work, heat availability input, diffusion and backward Euler loss. This coupled route covers reversible bulk behavior. W32D2 contact conductance and W32D3 frictional heat remain in the explicit-history thermal route. [Coupled blocks](../solver/thermoelastic.hpp) · [CLI](../solver/thermoelastic_main.cpp)
- Curved Tet10 directional differences gave maximum residual-action errors of `1.42e-12` and `1.01e-12` for displacement and temperature input, with nonzero reciprocal cross actions. Over five accepted steps, the homogeneous compression/heating/reversal benchmark agreed with analytical displacement, temperature and energy to `6.30e-15 mm`, `1.14e-13 K` and `3.58e-19 J`. The curved nonuniform heating case reached `2.84e-4 J` of conductive loss and closed its per-step budget within `3.25e-19 J`. The CUDA-linked executable produced byte-identical histories in CPU mode. W31D4 FreeCAD convection and W32D3 frictional heat regression checks passed. [Tangent check](../results/w32d4-M51wIy/tangent.log) · [CPU checks](../results/w32d4-M51wIy/cpu.log) · [CUDA-linked CPU checks](../results/w32d4-M51wIy/cuda-linked-cpu.log) · [FreeCAD](../results/w32d4-M51wIy/w31d4.log) · [Frictional heat](../results/w32d4-M51wIy/w32d3.log)
- Native CUDA exited `2` before launch at `cudaGetDeviceCount: cudaErrorNoDevice, visible devices=0`. The staged executable links the SM86 MFEM CUDA build and has SHA-256 `94e9d2c89f1cee4eb3ba0cbcbcb30d9f0327cf336ee034e6ffac61e1691d23a2`. The host command checks residency, explicit CUDA residual and tangent stages, positive action counts, CPU assembly and history handling, and mixed CPU/CUDA linear solve and energy stages. It compares both complete five-step histories against the checksummed CPU references with limits of `1e-10 mm`, `1e-8 K`, `1e-8 N` and `1e-11 J` for displacement, temperature, reaction and energy. Each backend must also close its availability budget within `1e-11 J`. [Local CUDA log](../results/w32d4-M51wIy/cuda-local.log) · [Host manifest](../results/w32d4-M51wIy/host-check.sha256) · [Parity check](../tests/check_thermoelastic.py)

  ```bash
  out=results/w32d4-M51wIy
  "$out/check_tangent" tests/fixtures/curved_tet10_v2.json
  PYTHONDONTWRITEBYTECODE=1 python tests/check_thermoelastic.py "$out/build-cpu/mfem-thermoelastic" cpu "$out"
  ```

  ```bash
  set -o pipefail
  out=results/w32d4-M51wIy
  sha256sum -c "$out/host-check.sha256" &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_thermoelastic.py "$out/build-cuda/mfem-thermoelastic" cuda "$out" \
      2>&1 | tee "$out/cuda-host-validation.log"
  ```

- W32D4 remains unchecked pending native host parity. Usage was 2% used in the five-hour window and 52% used in the weekly window at entry, and 9% and 53% near closeout.

### 2026-11-22 — W32D4 (host CUDA fix and acceptance)

- The nine staged SHA-256 checksums matched. The original CUDA binary reached the host GPU and failed with `Invalid coupled tangent diagonal`. The diagonal produced by MFEM's device action was being indexed on the host without synchronization. The validation now reads it through `HostRead()`. Both executables were rebuilt in a separate directory, and both fresh CPU result files were byte-identical to the staged references. [Original failure](../results/w32d4-M51wIy/cuda-host-validation.log) · [CPU validation](../results/w32d4-host-fix-WWtOQX/cpu-validation.log)
- The corrected build passed both five-step fixtures on the RTX 3060 with driver `615.78.08`. Peak CPU/CUDA differences were `8.14e-15 mm` displacement, `1.14e-13 K` temperature, `1.88e-13 N` reaction and `5.35e-19 J` energy. Each fixture reported 175 CUDA tangent actions and 10 CUDA residual evaluations. Assembly and history output ran on CPU. The linear solve and energy evaluation used both CPU and CUDA. [CUDA validation](../results/w32d4-host-fix-WWtOQX/cuda-validation.log)
- W32D4 is accepted for reversible bulk thermoelasticity. W33D1, thermo-electric conduction and Joule heating, is next.

### 2026-11-22 — W33D1 (electrical current and Joule heat reference passed)

- Added an optional `electrical` block to `mfem-thermal` jobs. It takes constant isotropic `conductivity_S_per_mm` and at least two voltage electrodes specified as `{rows, voltage_V}`, with zero-based Tet10 mesh rows. This CPU route solves a steady voltage field on the same fixed mesh, with insulation on the remaining electrical boundary. It evaluates `sigma × |grad V|²` at quadrature and projects the resulting source into the thermal load vector for the entire thermal step. It reports nodal voltage, signed current entering at each electrode, electrical input power, generated heat and deposited heat. The solver checks current and power balance. The coupling runs from electrical conduction to temperature with constant electrical properties. [Joule operator](../solver/joule_heating.hpp) · [Thermal CLI](../solver/thermal_main.cpp)
- On the six-Tet10, 1 mm slab with `0.002 S/mm` conductivity and a `2 V` drop, the solver recovered `4 mA` and `8 mW`. Peak current and power errors were `1.04e-17 A` and `2.08e-17 W`, against `1e-11 A` and `1e-11 W`. The quadratic temperature reference matched within `7.96e-13 K` against `1e-8 K`, and independent thermal sinks accounted for the heat within `1.39e-15 W` against `1e-11 W`. Adding a voltage offset and reversing the bias reversed the current with the same heat. Equal electrode voltages produced zero power. The nonuniform harmonic field `V = x y` matched analytical total Joule power to `4.34e-19 W`. Shared electrode nodes and a floating conductor failed clearly. [Check](../tests/check_joule_heating.py) · [Run log](../results/w33d1-EVMad4/check.log) · [Biased job](../results/w33d1-EVMad4/biased.job.json)
- The FreeCAD convection, sequential expansion, thermal contact and frictional heating regressions passed with the rebuilt thermal CLI. Usage at entry was 10% used in the five-hour window and 53% used in the weekly window. The near-closeout reading was 20% and 55%. [FreeCAD](../results/w33d1-EVMad4/w31d4.log) · [Expansion](../results/w33d1-EVMad4/w32d1.log) · [Contact](../results/w33d1-EVMad4/w32d2.log) · [Frictional heating](../results/w33d1-EVMad4/w32d3.log)

  ```bash
  out=results/w33d1-EVMad4
  cmake -S . -B "$out/build" -DMFEM_DIR="$PWD/deps/mfem-build-cpu" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-Wall -Wextra -Werror"
  cmake --build "$out/build" --target mfem-thermal
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_thermal_freecad.py "$out/build/mfem-thermal" "$out"
  PYTHONDONTWRITEBYTECODE=1 python tests/check_joule_heating.py "$out/build/mfem-thermal" "$out"
  ```

- W33D1 is accepted. W33D2, mixed pore-pressure consolidation, is next.

### 2026-11-22 — W33D2 (Terzaghi consolidation verified and GPU stages reported)

- Added `mfem-consolidation cpu|cuda JOB.json RESULT.json` for small-strain, quasi-static Biot consolidation. It uses Tet10 displacement, continuous P1 pore pressure on the corner nodes, linear isotropic elasticity and backward Euler. The v2 job's `consolidation` block supplies `biot_coefficient`, `storage_per_MPa`, `mobility_mm2_per_MPa_s`, `time_step_s`, `increments`, uniform `initial_pressure_MPa` and zero-pressure `drained_rows` indexed into the mesh. The solver equilibrates the initial pressure under the prescribed constant mechanical loads before opening the drain. It reports both node mappings, displacement, pressure, drained volume and free residuals. [Consolidation CLI](../solver/consolidation_main.cpp)
- On a 1 mm high column with a 0.125 mm square section, one-sided drainage and a held 12 MPa load, refining from 8 to 16 layers and from 0.02 s to 0.01 s reduced normalized maximum pressure error from `2.0834%` to `1.1976%` and settlement error from `0.2297%` to `0.1707%`. The positive-storage case gave `1.1936%` and `0.0889%`. The analytical comparisons included the equilibrated initial state and the series from 0.12 to 0.60 s, with limits of `3.5%` on the coarse grid and `1.8%` on the fine grids. The independent per-frame drained-volume check and the solver balance were both within `4.51e-14 mm³` against `1e-10 mm³`. Midside drains failed clearly. The exploratory 1 mm square, 32-layer mesh hit the MINRES iteration limit. The acceptance scope is the slender column and documented refinements. [Terzaghi reference](https://mooseframework.inl.gov/falcon/modules/porous_flow/tests/poro_elasticity/poro_elasticity_tests.html) · [Check](../tests/check_consolidation.py) · [CPU log](../results/w33d2-cdSoPF/cpu.log)
- The CUDA build reports CUDA sparse block and history actions and mixed CPU/CUDA MINRES. Assembly, constraints, state handling and output run on CPU. Both builds gave byte-identical histories in CPU mode. Native launch exited `2` at `cudaGetDeviceCount: cudaErrorNoDevice, visible devices=0`. Native parity is unverified. The SM86-linked executable and exact host check are staged with tolerances of `1e-8 MPa` for pressure, `1e-10 mm` for displacement and `1e-10 mm³` for drainage. The existing thermoelastic CPU check also passed. Usage at entry was 21% used in the five-hour window and 55% used in the weekly window, and 28% and 56% near closeout. [CUDA capabilities](../results/w33d2-cdSoPF/capabilities-cuda.json) · [Local CUDA log](../results/w33d2-cdSoPF/cuda-local.log) · [Host manifest](../results/w33d2-cdSoPF/host-check.sha256) · [Thermoelastic regression](../results/w33d2-cdSoPF/w32d4.log)

  ```bash
  out=results/w33d2-cdSoPF
  cmake -S . -B "$out/build-cpu" -DMFEM_DIR="$PWD/deps/mfem-build-cpu" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-Wall -Wextra -Werror"
  cmake --build "$out/build-cpu" --target mfem-consolidation
  PYTHONDONTWRITEBYTECODE=1 python tests/check_consolidation.py "$out/build-cpu/mfem-consolidation" cpu "$out"
  "$out/build-cuda/mfem-consolidation" --capabilities
  ```

  ```bash
  set -o pipefail
  out=results/w33d2-cdSoPF
  sha256sum -c "$out/host-check.sha256" &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_consolidation.py "$out/build-cuda/mfem-consolidation" cuda "$out" \
      2>&1 | tee "$out/cuda-host-validation.log"
  ```

- W33D2 is accepted for the Terzaghi CPU verification and build-stage capability report. W33D3, the structural-acoustic coupling benchmark, is next.

### 2026-11-22 — W33D3 (piston–tube frequency response and interface signs passed)

- Added a CPU reference for a damped rigid piston driving a sealed, rigid-ended acoustic tube. The structural displacement and linear finite-element pressure use a monolithic harmonic block and the existing MFEM dense phasor factorization. The benchmark uses SI units, positive piston motion into the tube, and the `exp(i omega t)` convention. At the piston, the load on the structure is `−A p`, and the acoustic outward pressure gradient is `−rho omega² u`. The model supports positive frequencies and plane waves. [Coupled operator](../solver/structural_acoustic.hpp) · [Boundary sign reference](https://doc.comsol.com/6.4/doc/com.comsol.help.aco/aco_ug_multiphysics_couplings.14.03.html)
- The 14-frequency sweep spans 20–269.5 Hz. The numerical and analytical sweeps both peaked at the sampled `104 Hz`. Doubling the tube resolution from 24 through 192 elements reduced the complex response errors by about a factor of four each time. On the 192-element mesh, maximum displacement error normalized by peak reference displacement was `1.82e-5`. Maximum pressure error normalized by reference rigid-wall pressure at each frequency was `2.92e-4`. Maximum displacement phase error away from negligible response was `1.82e-5 rad`. Each is below `2e-3` in its reported units. At the `245 Hz` tube antiresonance the piston amplitude was `3.91e-10 m` and the pressure force matched the applied force within `2.32e-5 N`. [Check](../tests/check_structural_acoustic.cpp) · [Run log](../results/w33d3-isKdW4/check.log)
- The independent mechanical force, weak acoustic velocity and interface power balance errors were within `3.70e-13 N`, `3.99e-14 m/s` and `2.36e-15 W`, against `1e-10` in each unit. Isolated sign inversions of pressure traction and fluid acceleration both failed the benchmark. The existing W28D3 damped harmonic regression passed after extracting the shared phasor solve. Usage was 30% used in the five-hour window and 56% in the weekly window at entry, and 36% and 57% near closeout. [Pressure sign inversion](../results/w33d3-isKdW4/pressure-load.log) · [Acceleration sign inversion](../results/w33d3-isKdW4/acceleration.log) · [Harmonic regression](../results/w33d3-isKdW4/w28d3.log)

  ```bash
  out=results/w33d3-isKdW4
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_structural_acoustic.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_structural_acoustic"
  "$out/check_structural_acoustic"
  ```

- W33D3 is accepted. W33D4, coupling backend and setup qualification, is next.

### 2026-11-22 — W33D4 (headless coupling coverage verified, native consolidation pending)

| Coupling | Qualified setup and reference path | Device boundary |
| --- | --- | --- |
| Electrical conduction and Joule heating | Headless CPU `mfem-thermal` with the `electrical` block on the fixed Tet10 slab. The 2 V case reproduced 4 mA and 8 mW. The saved FreeCAD convection document supplied the base thermal mesh, and replaying the resulting electrical job with FreeCAD off the Python path produced byte-identical results. [Headless check](../results/w33d4-SW6phN/electrothermal.log) · [Example job](../results/w33d4-SW6phN/biased.job.json) | CPU-only electrical solve and heat deposition. Electrode setup uses job JSON. |
| Mixed pore-pressure consolidation | Headless CPU `mfem-consolidation cpu` with Tet10 displacement and continuous P1 pressure. The three one-sided Terzaghi cases reproduced the W33D2 inputs and CPU results byte for byte. Fine-grid maximum pressure and settlement errors were 1.20% and 0.171%, and the independent drainage balance was within `4.51e-14 mm³`. [Headless check](../results/w33d4-SW6phN/consolidation.log) · [Example job](../results/w33d4-SW6phN/terzaghi-fine.job.json) | Compiled CUDA sparse block and history actions and mixed CPU/CUDA MINRES. Assembly, constraints and state/output stay on CPU. The CUDA-linked executable reproduced all three references in CPU mode. Native parity remains pending. [Capabilities](../results/w33d4-SW6phN/consolidation-cuda-capabilities.json) · [CUDA-linked CPU check](../results/w33d4-SW6phN/consolidation-cuda-linked-cpu.log) |
| Structural–acoustic piston and tube | Standalone headless CPU harmonic benchmark with a one-dimensional, rigid-ended acoustic tube and a damped piston. The 14-frequency sweep reproduced the 104 Hz sampled peak and the 245 Hz antiresonance. Normalized pressure error was `2.92e-4` and interface power mismatch was `2.36e-15 W`. [Benchmark](../tests/check_structural_acoustic.cpp) · [Run log](../results/w33d4-SW6phN/acoustic.log) | Dense CPU reference. The benchmark supplies its own fixture. |
| Reversible bulk thermoelasticity | Headless CPU `mfem-thermoelastic cpu` for the insulated Tet10 cases. Fresh histories matched the references used for the W32D4 host comparison byte for byte. [CPU check](../results/w33d4-SW6phN/thermoelastic.log) | Host-qualified CUDA block residual and tangent, mixed CPU/CUDA linear solve and energy, and CPU assembly and history output. [W32D4 host check](../results/w32d4-host-fix-WWtOQX/cuda-validation.log) |

- The FreeCAD convection save/reopen, sequential thermal expansion, explicit gap/pressure thermal contact, and partitioned frictional heat checks passed. These remain the existing FreeCAD or CPU headless workflows. [FreeCAD](../results/w33d4-SW6phN/freecad.log) · [Expansion](../results/w33d4-SW6phN/expansion.log) · [Thermal contact](../results/w33d4-SW6phN/thermal-contact.log) · [Frictional heat](../results/w33d4-SW6phN/frictional-heat.log)
- The staged SM86-linked consolidation executable at `results/w33d2-cdSoPF/build-cuda/mfem-consolidation` passed checksum verification. The native rerun of the fine fixture stopped before launch with exit 2 and `cudaGetDeviceCount: cudaErrorNoDevice, visible devices=0`. The host test checks all three Terzaghi fixtures with CPU/CUDA tolerances of `1e-8 MPa` for pressure, `1e-10 mm` for displacement, and `1e-10 mm³` for drainage. The supported combinations are recorded locally. Usage at entry was 38% used in the five-hour window and 58% used in the weekly window, and 41% and 58% near closeout. [Local CUDA attempt](../results/w33d4-SW6phN/consolidation-cuda-local.log) · [Host checksums](../results/w33d4-SW6phN/host-check.sha256)

  ```bash
  set -o pipefail
  out=results/w33d4-SW6phN
  cmake -S . -B "$out/build-cpu" -DMFEM_DIR="$PWD/deps/mfem-build-cpu" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-Wall -Wextra -Werror"
  cmake --build "$out/build-cpu" --target mfem-thermal mfem-consolidation mfem-thermoelastic -j2
  PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem \
    python tests/check_thermal_freecad.py "$out/build-cpu/mfem-thermal" "$out"
  env -u PYTHONPATH PYTHONDONTWRITEBYTECODE=1 python tests/check_joule_heating.py "$out/build-cpu/mfem-thermal" "$out"
  env -u PYTHONPATH PYTHONDONTWRITEBYTECODE=1 python tests/check_consolidation.py "$out/build-cpu/mfem-consolidation" cpu "$out"
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu -isystem deps/mfem \
    tests/check_structural_acoustic.cpp deps/mfem-build-cpu/libmfem.a -o "$out/check_structural_acoustic"
  "$out/check_structural_acoustic"
  ```

  ```bash
  set -o pipefail
  out=results/w33d4-SW6phN
  sha256sum -c "$out/host-check.sha256" &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_consolidation.py \
      results/w33d2-cdSoPF/build-cuda/mfem-consolidation cuda "$out" 2>&1 | tee "$out/cuda-host-validation.log"
  ```

- W33D4 remains unchecked pending a native CUDA consolidation pass. The next dependency is the host command above.

### 2026-11-22 — W33D4 (host consolidation fix and acceptance)

- Verified all nine staged SHA-256 checksums. The original CUDA run completed the coarse case but exceeded its `1e-8 MPa` CPU/CUDA pressure tolerance with a difference of `2.13e-8 MPa`. Tightened the shared MINRES relative and absolute stopping tolerances from `1e-12` and `1e-15` to `1e-14` and `1e-17`. The benchmark acceptance tolerances stayed fixed. Both executables were rebuilt in an isolated directory, and all three regenerated inputs matched the original jobs byte for byte. Fresh CPU results passed the independent Terzaghi and drainage checks and supplied the updated parity reference. [Original failure](../results/w33d4-SW6phN/cuda-host-validation.log) · [CPU validation](../results/w33d4-host-fix-Rtc90n/cpu-validation.log)
- All three cases passed on the RTX 3060 with driver `615.78.08`, including a repeat run. Largest CPU/CUDA differences were `7.51e-10 MPa` pressure, `1.75e-14 mm` displacement and `2.88e-16 mm³` drainage, within `1e-8 MPa`, `1e-10 mm` and `1e-10 mm³`. Block and history actions used CUDA and the MINRES solve used both CPU and CUDA. Assembly, constraints and state/output ran on CPU. The earlier coverage table applies with native consolidation now qualified for these three headless fixtures. [CUDA validation](../results/w33d4-host-fix-Rtc90n/cuda-validation.log) · [Repeat run](../results/w33d4-host-fix-Rtc90n/cuda-repeat.log)
- W33D4 is accepted. W34D1, cohesive traction–separation and unloading, is next.

### 2026-11-22 — W34D1 (mode-I separation work and irreversible unloading passed)

- Added a CPU mode-I cohesive integration-point law in opening and traction units of mm and MPa. Stiffness and peak strength set the initiation opening. Prescribed fracture energy per reference area sets the zero-traction opening through `2 Gc / strength`. Active damage follows a linear softening envelope, and unloading and reloading use the same degraded secant. The response returns the branch tangent, recoverable energy, cumulative dissipation, and a separate trial maximum opening for the caller to commit. Closure produces zero cohesive traction. Compressive contact and tangential coupling are outside this law. [Cohesive operator](../solver/cohesive_traction.hpp) · [Linear energy-softening reference](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEELMRefMap/simaelm-c-cohesivebehavior.htm)
- The check used `1000 MPa/mm` initial stiffness, `12 MPa` peak traction and `2.4 N/mm` fracture energy. Trapezoidal work through the constitutive branch points recovered `2.4 N/mm` exactly to reported precision, equivalent to `8.88 N mm` for uniform opening over `3.7 mm²`. The unload/reload loop had zero net work to reported precision, with maximum work balance error `2.22e-16 N/mm` against `1e-12 N/mm`. A discarded failure trial preserved the accepted partially damaged response, and failed faces stayed traction-free upon reopening. Smooth-branch tangent differences were within `3.00e-9 MPa/mm` against `1e-7 MPa/mm`. Invalid parameters and history failed clearly. The undefined-behavior sanitizer run and W24D2 crack-band regression passed. [Check](../tests/check_cohesive_traction.cpp) · [Run log](../results/w34d1-9usaid/check.log) · [Sanitizer](../results/w34d1-9usaid/ubsan.log) · [Crack-band regression](../results/w34d1-9usaid/crack-band-regression.log)
- Usage at entry was 43% used in the five-hour window and 58% used in the weekly window. Near closeout it was 55% and 60%.

  ```bash
  out=results/w34d1-9usaid
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_cohesive_traction.cpp -o "$out/check_cohesive_traction"
  "$out/check_cohesive_traction"
  ```

- W34D1 is accepted for the CPU mode-I law. W34D2, crack-tip integral or stress-intensity recovery, is next.

### 2026-11-22 — W34D2 (linear-elastic J-integral path and refinement checks passed)

- Added a signed 2D CPU J-integral per unit thickness in N/mm from sampled in-plane stress and displacement gradients, using piecewise-straight contours and composite two-point Gauss quadrature. The caller supplies the crack advance direction and a counterclockwise path between traction-free crack flanks within the homogeneous elastic region. The check uses analytical crack fields and independently differentiated displacement samples. [Contour operator](../solver/j_integral.hpp) · [Contour integral reference](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEANLRefMap/simaanl-c-contintegral.htm)
- The plane-strain mode-I reference used `K_I = 40 MPa sqrt(mm)` and a crack-parallel T stress of `15 MPa`. Its analytical `J = K_I²(1−nu²)/E` was `0.0208 N/mm`. Across three distinct contours, increasing quadrature subdivisions per segment from 4 to 64 reduced maximum J error from `2.22e-5` to `2.36e-11 N/mm`. The finest contour spread was `1.08e-11 N/mm`. Both fine errors passed the `1e-9 N/mm` tolerance. Displacement sampling refinement from `0.02 mm` to `0.0025 mm` reduced error from `5.94e-7` to `6.47e-9 N/mm` against `1e-6 N/mm`. Reversing the path reversed the sign, while rotating and translating the crack, contour and field preserved J. A uniform stress field gave zero within `1e-13 N/mm`. The undefined-behavior sanitizer and W34D1 cohesive regression passed. [Check](../tests/check_j_integral.cpp) · [Run log](../results/w34d2-o1wrlS/check.log) · [Sanitizer](../results/w34d2-o1wrlS/ubsan.log) · [Cohesive regression](../results/w34d2-o1wrlS/cohesive.log)
- Usage at entry was 57% used in the five-hour window and 61% used weekly. Near closeout it was 59% and 61%.

  ```bash
  out=results/w34d2-o1wrlS
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_j_integral.cpp -o "$out/check_j_integral"
  "$out/check_j_integral"
  ```

- W34D2 is accepted for 2D elastic contour recovery. W34D3, crack growth and path validation, is next.

### 2026-11-22 — W34D3 (maximum tangential stress crack growth passed)

- Added a CPU 2D crack-tip advance for isotropic linear elasticity. The maximum tangential stress criterion computes a signed local kink from open-tip `K_I` and `K_II`, then advances one prescribed length when the hoop stress intensity reaches toughness. Positive `K_II` kinks clockwise. Below toughness the tip is preserved. The trial leaves the input geometry intact. The caller accepts the trial and recovers new intensities for the next advance. A pure mode-I adapter converts the signed-contour recovery's nonnegative J to `K_I = sqrt(E' J)` with the supplied effective modulus. The qualified scope is analytical driving fields and geometric tip advance. Mesh cutting and remeshing are outside this increment. [Crack advance](../solver/crack_growth.hpp) · [Tangential stress equations](https://docs.software.vt.edu/abaqusv2025/English/SIMACAETHERefMap/simathe-c-crackpropdir.htm) · [Inclined crack reference](https://mooseframework.inl.gov/modules/xfem/theory/examples/inclinedCrack.html)
- For a center crack of half-length 3 mm and toughness `40 MPa sqrt(mm)` the reference onset was `13.0294003 MPa` remote tension and `J_c = 0.0208 N/mm`. The tip arrested below toughness and advanced at equality. Under supercritical tension the two tips each advanced 1 mm and matched their straight reference paths to reported precision for 4, 8 and 16 increments. For mirrored 45-degree inclined cracks, the test bracketed the analytical `14.5673124 MPa` threshold and reproduced the signed local kinks of `±53.1301024 degrees`. Peak angle, endpoint and hoop intensity errors were `1.11e-16 rad`, `0 mm` and `0 MPa sqrt(mm)`, against `1e-12` in each unit. The pure-shear kink and invalid-input checks passed. The undefined-behavior sanitizer and J-integral and cohesive regressions passed. [Check](../tests/check_crack_growth.cpp) · [Run log](../results/w34d3-5A5eFj/check.log) · [Sanitizer](../results/w34d3-5A5eFj/ubsan.log) · [J-integral regression](../results/w34d3-5A5eFj/j_integral.log) · [Cohesive regression](../results/w34d3-5A5eFj/cohesive_traction.log)
- Usage at entry was 61% used in both account windows. Near closeout it was 63% used in the five-hour window and 62% in the weekly window.

  ```bash
  out=results/w34d3-5A5eFj
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_crack_growth.cpp -o "$out/check_crack_growth"
  "$out/check_crack_growth"
  ```

- W34D3 is accepted for the analytical straight-growth and initial-kink cases. W34D4, device fracture operators and crack results, is next.

### 2026-11-22 — W34D4 (fracture batch result histories verified on CPU, native CUDA pending)

- Added `mfem-fracture cpu|cuda JOB.json RESULT.json`. It uses the same mode-I cohesive and maximum tangential stress numerics as the CPU point operators, with one independent batch for each law. The input is the bounded `mfem_fracture_batch_v1` schema with reference-area weights, tip positions and directions, per-attempt openings and stress intensities, and an acceptance flag. It exposes per-attempt traction, tangent, damage, stored and dissipated energy, crack-tip position, direction, kink, and advancement. The result labels trial data and increments the accepted-step counter only on commit. Packing, commit and result output run on the host. Contour recovery remains CPU-side and the batch consumes supplied tip intensities. [Batch operators](../solver/fracture_device.hpp) · [Headless entry point](../solver/fracture_main.cpp) · [Example input](../results/w34d4-bae3LJ/fracture.job.json)
- The nine-attempt fixture used 129 area-weighted cohesive points and three tips. It included unloading, closure, separation and reopening. Both builds produced byte-identical CPU JSON and dissipated `7.1064 N mm` against the prescribed area-weighted energy. The straight and mirrored kink endpoints matched the analytical values to reported precision. A rejected trial proposed full damage and tip advances, and the following accepted attempt recovered the prior maxima and tip positions. The W34D1 cohesive, W34D2 contour and W34D3 crack-growth regressions passed. [CPU check](../results/w34d4-bae3LJ/cpu.log) · [CUDA-linked CPU check](../results/w34d4-bae3LJ/cuda-linked-cpu.log) · [CPU result](../results/w34d4-bae3LJ/fracture.cpu.json)
- The SM86 executable SHA-256 is `e246cd62b4a5b1daab97e6b779ce4d47dc344c89fb92e1fc7c14f7df6069e94c`. Native CUDA stopped before launch with exit `2` at `cudaGetDeviceCount: cudaErrorNoDevice, visible devices=0`. The host check requires CUDA residency for both batch kernels, nine completed batches of each type, identical acceptance and advance decisions, and all numerical histories within their stated limits. Limits are `1e-11 N mm` for energy, `1e-12 mm` for opening and tip position, `1e-12 rad` for kink, `1e-12` for damage and direction components, `1e-11 MPa` for traction, `1e-10 MPa/mm` for tangent, and `1e-11 MPa sqrt(mm)` for hoop intensity. Usage at entry was 65% used in the five-hour window and 62% used in the weekly window, and 72% and 63% near closeout. [Local CUDA log](../results/w34d4-bae3LJ/cuda-local.log) · [Host checksums](../results/w34d4-bae3LJ/host-check.sha256) · [Parity check](../tests/check_fracture_device.py)

  ```bash
  out=results/w34d4-bae3LJ
  cmake -S . -B "$out/build-cpu" -DMFEM_DIR="$PWD/deps/mfem-build-cpu" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-Wall -Wextra -Werror"
  cmake --build "$out/build-cpu" --target mfem-fracture
  PYTHONDONTWRITEBYTECODE=1 python tests/check_fracture_device.py "$out/build-cpu/mfem-fracture" cpu "$out"
  ```

  ```bash
  set -o pipefail
  out=results/w34d4-bae3LJ
  sha256sum -c "$out/host-check.sha256" &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_fracture_device.py "$out/build-cuda/mfem-fracture" cuda "$out" \
      2>&1 | tee "$out/cuda-host-validation.log"
  ```

- W34D4 remains unchecked. The next dependency is the checksummed native CUDA comparison above.

### 2026-11-22 — W34D4 (CUDA acceptance)

- Verified all eight recorded SHA-256 checksums and ran the staged fracture check on the host RTX 3060 with driver `615.78.08`. The headless CLI passed CUDA residency and completed nine cohesive and nine crack-advance batches. Acceptance, advance and rejected-trial history checks passed. Total dissipation was `7.1064 N mm`, matching the CPU history at reported precision. The largest CPU/CUDA crack-tip position and kink differences were `5.56e-17 mm` and `1.11e-16 rad`, below `1e-12` in each unit. [Host CUDA log](../results/w34d4-bae3LJ/cuda-host-validation.log)
- W34D4 is accepted for the cohesive and crack-advance batch reference. The batch consumes supplied stress intensities, and packing, commit and output use CPU. W35D1, rainflow counting and fatigue damage accumulation, is next.

### 2026-11-22 — W35D1 (rainflow sequence and experimental fatigue-life comparison passed)

- Added CPU three-point rainflow counting for one finite scalar history. It removes plateaus and interior monotone samples, retains the endpoints and returns range, mean and full or half count for each cycle. Added Palmgren–Miner accumulation using a supplied life law evaluated at half-range amplitude and cycle mean. Positive infinite life is supported and damage can exceed one. The routine uses raw cycles and applies the caller's life law. [Fatigue operators](../solver/fatigue_cycles.hpp) · [ASTM E1049](https://store.astm.org/standards/e1049)
- The nine-reversal ASTM example matched all seven range/mean entries and counted four equivalent cycles. Inserting plateaus and monotone samples left the tally unchanged. Constant, monotone and equal-range cases passed, along with explicit infinite life and invalid inputs. An independently summed synthetic mean-sensitive life law gave damage `0.33` within `1e-14`. [Cycle-count benchmark](https://doc.comsol.com/6.4/doc/com.comsol.help.models.fatigue.cycle_counting_benchmark/cycle_counting_benchmark.html) · [Check](../tests/check_fatigue_cycles.cpp)
- The two measured A37JC rolling-direction rotating-bending tests used the published fully reversed S–N fit in Eq. (4) and load-block counts from Tables A4 and A6. The comparison applies the experimental multiplicities to representative closed cycles. Miner damage at failure was `0.8672031345` for high-to-low and `1.02069681` for low-to-high, within `0.005` of the published rounded damage values `0.87` and `1.02`. Predicted second-block lives were 931,923 and 165,645 cycles versus measured 772,804 and 171,816 cycles, about 20.6% high and 3.6% low. These are model-to-experiment differences. The undefined-behavior sanitizer run passed. [Hectors et al. fatigue dataset](https://www.mdpi.com/2075-4701/13/3/621) · [Run log](../results/w35d1-W96lLq/check.log) · [Sanitizer](../results/w35d1-W96lLq/ubsan.log)
- Usage at entry was 74% used in the five-hour window and 63% in the weekly window. Near closeout it was 82% and 65%.

  ```bash
  out=results/w35d1-W96lLq
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_fatigue_cycles.cpp -o "$out/check_fatigue_cycles"
  "$out/check_fatigue_cycles"
  ```

- W35D1 is accepted. W35D2, strain-life evaluation with mean-stress correction, is next.

### 2026-11-22 — W35D2 (SAE 1045 strain-life and SWT reference passed)

- Added uniaxial Coffin–Manson–Basquin and Smith–Watson–Topper (SWT) life from dimensionless local strain amplitude and, for SWT, the local peak stress in MPa. Peak stress includes the mean stress. Both equations use reversals internally and return cycles to failure. The inversion brackets the solution in log space. Zero strain amplitude and non-tensile SWT peaks return infinite life under this model. The caller supplies local cycle stress and strain. [Strain-life operator](../solver/strain_life.hpp) · [Published worked SAE 1045 reference, Example 2.1](https://help.3ds.com/2020/English/DSSIMULIA_Established/FesafeFatigueTheoryPdf/FesafeFatigueTheory.pdf?contextscope=all&id=ec4c2b323514437ab28626dcee8b6896)
- All three worked cycle pairs matched the published reversal lives within `0.374%` against `0.5%`. At strain range `0.0024`, both uncorrected lives were `7.1894e6 cycles`. The SWT lives were `1.06868e7` and `4.01788e6 cycles` at the published peaks of 189.9 and 239.1 MPa. The published block benchmark gave Miner damage `1.170e-5` without correction and `1.273e-5` with SWT. The computed values were `1.165773384e-5` and `1.271591978e-5`, both within `0.5%`. An independent fully reversed forward/inverse check recovered 10,000 cycles for both equations. Invalid inputs and the zero-damage branches passed. The undefined-behavior sanitizer and W35D1 fatigue regression passed. [Acceptance check](../tests/check_strain_life.cpp) · [Run log](../results/w35d2-GrKfjI/check.log) · [Sanitizer](../results/w35d2-GrKfjI/ubsan.log) · [Rainflow regression](../results/w35d2-GrKfjI/w35d1.log)
- Usage at entry was 84% used in the five-hour window and 65% used in the weekly window. Near closeout the five-hour window had reset to 2% used and the weekly window was at 66%.

  ```bash
  out=results/w35d2-GrKfjI
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_strain_life.cpp -o "$out/check_strain_life"
  "$out/check_strain_life"
  ```

- W35D2 is accepted for the published SAE 1045 worked reference. W35D3, forming state transfer and springback, is next.

### 2026-11-22 — W35D3 (conservative layer transfer and springback refinement passed)

- Added a CPU section workflow for monotonic pure bending of a homogeneous rectangular strip. A uniaxial elastic-perfectly plastic law supplies the axial plastic strain at layer edges. The piecewise-linear state is remapped to a nonmatching through-thickness partition by exact overlap integration of its zeroth and first moments. Tool release holds the transferred plastic strain fixed and solves the zero-force, zero-moment elastic equilibrium for axial strain and curvature. The model covers the section state for monotonic bending and elastic unloading. [Forming and springback operators](../solver/forming_springback.hpp) · [Rectangular elastic–plastic bending reference](https://web.mit.edu/2.31/www/fall01/beam.pdf)
- Independent integration on both the nonuniform asymmetric donor and the formed-strip meshes found maximum remap errors of `9.49e-20 mm` for the strain integral and `9.76e-19 mm²` for the first moment, against `1e-13` in each unit. Changing only the receiver partition preserved the retained curvature within `1e-13 mm⁻¹`. Invalid and mismatched partitions failed clearly. [Acceptance check](../tests/check_forming_springback.cpp) · [Run log](../results/w35d3-bV4nlk/check.log)
- The 2 mm by 3 mm strip used `E = 210000 MPa`, `350 MPa` yield stress and `0.005 mm⁻¹` imposed curvature. Its analytical retained curvature was `0.00259259259 mm⁻¹`. Refining from 8 to 64 donor layers decreased curvature error from `3.76e-5` to `5.37e-7 mm⁻¹`, below `1e-6 mm⁻¹`. The released force and moment were within `3.63e-13 N` and `4.70e-13 N mm` against `1e-10` in their respective units. The peak released stress was `175.023 MPa`, inside the elastic range. Elastic-only bending returned to zero curvature, and reversed forming reversed the retained curvature. The undefined-behavior sanitizer and W35D2 strain-life regression passed. [Sanitizer](../results/w35d3-bV4nlk/ubsan.log) · [Strain-life regression](../results/w35d3-bV4nlk/w35d2.log)
- Usage at entry was 4% used in the five-hour window and 66% used in the weekly window. Near closeout it was 7% and 67%.

  ```bash
  out=results/w35d3-bV4nlk
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver tests/check_forming_springback.cpp -o "$out/check_forming_springback"
  "$out/check_forming_springback"
  ```

- W35D3 is accepted for the bounded rectangular-strip reference. W35D4, forming and fatigue script and GUI qualification, is next.

### 2026-11-22 — W35D4 (CPU script and FreeCAD workflows passed, structural gate open)

- Built the standalone [forming and fatigue CLI](../solver/forming_fatigue_main.cpp) on CPU with `-Wall -Wextra -Werror`. Its version 1 JSON interface runs the rectangular-strip forming, conservative layer transfer and springback workflow, or strain-life fatigue from a rainflow strain history or supplied cycle counts. SWT uses cycle peak stresses supplied with the counted cycles. The [FreeCAD command](../addon/mfem_freecad/forming_fatigue.py) imports the same jobs into a persistent step and runs the selected step. Its properties retain the job, executable path, actual backend, scalar summary and full result history.
- Ran the [script and GUI check](../tests/check_forming_fatigue.py) with the executable built by `cmake --build results/w35d4-MtLt5P/build-cpu --target mfem-forming-fatigue` and SHA-256 `8bacccc8b9ea532e8dcef454a043bb384b2b60500f8ed646db54f7f9871bdf07`.

  ```bash
  out=results/w35d4-MtLt5P
  PYTHONDONTWRITEBYTECODE=1 python tests/check_forming_fatigue.py "$out/build-cpu/mfem-forming-fatigue" "$out"
  ```

- Forming curvature error against the analytical `0.00259259259 mm⁻¹` decreased from `3.76e-5` to `5.37e-7 mm⁻¹` across 8, 16, 32 and 64 donor layers. The final error passed the `1e-6 mm⁻¹` tolerance. The transfer preserved both plastic moments within `1e-14` in their respective units of mm and mm². Released force and moment were within `1e-10 N` and `1e-10 N mm` at all refinements. Fatigue reproduced the exact ASTM range/mean tally of seven events and four equivalent cycles. SAE 1045 SWT life had maximum relative error `0.297%` against `0.5%`. Miner damage was `1.271591978e-5` against the reference `1.273e-5`, with cumulative damage also checked per cycle. All three prior focused C++ checks passed after recompiling. [Script log](../results/w35d4-MtLt5P/script.log) · [Fine forming history](../results/w35d4-MtLt5P/forming-64.result.json) · [Rainflow history](../results/w35d4-MtLt5P/fatigue-rainflow.result.json) · [SWT history](../results/w35d4-MtLt5P/fatigue-swt.result.json)
- In live FreeCAD 1.1.4, ran `check_gui(output / "build-cpu/mfem-forming-fatigue", output)` from the same test module with `output` set to the absolute results directory and `addon` and `tests` on its Python path. The fixture creates the three setup objects from JSON and saves and reopens them. It selects each setup and invokes `Gui.runCommand("MFEM_FormingFatigue")`. The running session had already initialized the workbench, so the test registered the current command in that session before running it. All three complete histories matched the script JSON exactly and persisted across a second save/reopen, with `cpu` recorded on each. [GUI log](../results/w35d4-MtLt5P/gui.log) · [Saved setup](../results/w35d4-MtLt5P/forming-fatigue-setup.FCStd) · [Saved results](../results/w35d4-MtLt5P/forming-fatigue-results.FCStd)
- Backend coverage for the qualified workflows is CPU for forming, transfer, release, rainflow, strain-life, SWT, damage accumulation and FreeCAD persistence. Earlier host evidence covers beam/constraint action (W25D4), laminate shell/solid action (W26D4), stability actions with host eigensolve (W27D4), modal mass action with host spectrum combinations (W28D4), implicit transient linear solves (W29D4), explicit impact elastic action and state update (W30D4), and cohesive and crack-advance batches (W34D4), each for its recorded fixture and stage split. [General structural gate](SOLVER_ROADMAP.md#product-completion-gates)
- W35D4 stays unchecked. The new forming and fatigue workflows have no implemented GPU stage, and the existing fracture batch evidence covers cohesive and crack advance only. Local `nvidia-smi -L` could not communicate with the driver, and no `/dev/nvidia*` device was visible. The next gate check is to qualify a supported device configuration for these CPU-only workflows on the host using the saved forming refinement and fatigue fixtures. Compare stage histories, both plastic moments, released force and moment, the exact rainflow tally, and per-cycle life and damage against the saved CPU references. Require explicit CUDA stage and usage evidence and verify the supported-case matrix against the roadmap before closing the gate. [Device visibility log](../results/w35d4-MtLt5P/cuda-visibility.log)

### 2026-11-22 — W35D4 supervisor follow-up (CUDA implementation resumed)

- The host sees an NVIDIA GeForce RTX 3060 with driver 615.78.08. An independent CPU rerun passed all four forming refinements, the ASTM rainflow tally and the SAE 1045 SWT reference. The forming/fatigue executable still reported CPU for both workflows. The developer resumed W35D4 to implement CUDA stages and stage a native parity check against the saved histories. [Host GPU visibility](../results/w35d4-MtLt5P/supervisor-cpu-zzy1gx/gpu-visibility.log) · [CPU rerun](../results/w35d4-MtLt5P/supervisor-cpu-zzy1gx/script.log)

### 2026-11-22 — W35D4 (SM86 forming and fatigue staged for native qualification)

- A version 1 job can set `"backend": "cuda"` explicitly. Omission or `"backend": "cpu"` preserves CPU result semantics. The forming kernel evaluates each virgin strip layer's elastic-perfectly plastic strain and slope. The fatigue kernel inverts strain-life or SWT and divides count by life independently per cycle. Both use shared CPU/device formulas. Rolling up the fatigue damage in cycle order, rainflow counting, conservative layer transfer, elastic tool release, sectional resultants and output stay on CPU. With supplied cycles the rainflow stage is reported as unused. [CLI](../solver/forming_fatigue_main.cpp) · [Device implementation](../solver/forming_fatigue_cuda.cuh)
- CUDA explicitly checks device availability, allocations, pointer residency, copies, launch and synchronization. Successful results include actual stage backends, one successful kernel launch, positive processed-item count and verified device storage. Empty CUDA fatigue batches are rejected. A CPU-only binary rejects an explicit CUDA request. FreeCAD selects the corresponding executable by default, requires the result backend to match the saved job, and saves the reported backend, stages and history. [FreeCAD command](../addon/mfem_freecad/forming_fatigue.py)
- The CPU and CUDA-capable executables each reproduced all six saved CPU histories exactly in default mode. The three original C++ regressions passed after recompiling, and live FreeCAD 1.1.4 saved and reopened the CPU histories produced by the CUDA-capable binary. The original CPU inputs, results and saved documents passed their starting checksums. The staged executable contains SM86 code with SHA-256 `0be14407985e077c50a2a20c5071c7249fdee6d53eefcd09a511aed5d232da6c`. Local explicit CUDA returned a clear `cudaGetDeviceCount` error before creating a result. The supervisor confirmed native visibility on the RTX 3060. [CPU run](../results/w35d4-cuda-dridSI/cpu-rebuilt.log) · [CUDA build, CPU run](../results/w35d4-cuda-dridSI/cuda-linked-cpu.log) · [Live CPU GUI log](../results/w35d4-cuda-dridSI/gui-cpu.log) · [Local CUDA attempt](../results/w35d4-cuda-dridSI/cuda-local.log) · [Host manifest](../results/w35d4-cuda-dridSI/host-check.sha256)
- Native acceptance requires six successful launches across the six jobs, with 8/16/32/64 forming layers and 7/3 fatigue cycles, using device input and output storage. Both layer grids and cycle metadata must match exactly, including the seven-event ASTM tally. At every forming stage compare force and moment within `1e-10 N` and `1e-10 N mm`. Compare axial strain, curvature, layer plastic strain, layer slope and both transferred plastic moments within `1e-12` in their recorded units. Fatigue life must match within `1e-11` relative. Per-cycle, cumulative and total damage use `1e-11` relative or `1e-18` absolute. The saved FreeCAD setup must rerun all six on CUDA and the reopened results must match every CUDA CLI history exactly, including usage and stages. The host check also verifies rejection of a CUDA rainflow job with no cycles. [Script check](../tests/check_forming_fatigue.py) · [Native FreeCAD macro](../tests/forming_fatigue_cuda.FCMacro)
- Run from the repository root in the native desktop session on the RTX 3060. The FreeCAD command uses isolated config paths. The two expected pass markers are checked separately.

  ```bash
  out=results/w35d4-cuda-dridSI
  ref=results/w35d4-MtLt5P
  mkdir -p "$out/native" &&
    sha256sum -c "$out/host-check.sha256" &&
    nvidia-smi -L > "$out/native/device.log" &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_forming_fatigue.py \
      "$out/build-cuda/mfem-forming-fatigue" "$out/native" --cuda-reference "$ref" \
      > "$out/native/script.log" 2>&1 &&
    rg -F 'PASS native CUDA forming and fatigue histories' "$out/native/script.log" &&
    MFG_FORMING_TEST_BACKEND=cuda MFG_FORMING_TEST_ROOT="$PWD" MFG_FORMING_TEST_OUTPUT="$PWD/$out/native" \
    MFG_FORMING_TEST_EXECUTABLE="$PWD/$out/build-cuda/mfem-forming-fatigue" \
    PYTHONDONTWRITEBYTECODE=1 timeout 90s freecad \
      --user-cfg "$PWD/$out/native/user.cfg" --system-cfg "$PWD/$out/native/system.cfg" \
      "$PWD/tests/forming_fatigue_cuda.FCMacro" > "$out/native/freecad.log" 2>&1 &&
    rg 'PASS FreeCAD .* cuda command and save/reopen' "$out/native/gui.log"
  ```

- The roadmap combines qualified feature combinations with at least one GPU configuration per advertised primary analysis family. Existing evidence covers beam with constraints and shell with solid on separate assemblies, a CPU prestressed-mode checkpoint and CPU imperfect-column continuation, CUDA linear buckling and modal actions with a host eigensolve, a linear CUDA implicit transient with restart, and a prestressed CUDA explicit impact with host contact. Fracture covers the supplied-intensity cohesive and crack-advance batches. The staged forming/fatigue case would add device stages for the rectangular-strip and coupon workflows. The combined solid/shell/beam assembly still lacks evidence in these checkpoints, and the prestressed-mode and postbuckling examples remain CPU qualifications. Keep those limits in the supported-case matrix. W35D4 stays unchecked pending native forming/fatigue CLI and GUI results and confirmation that the advertised gate combinations are covered. [Structural roadmap](SOLVER_ROADMAP.md#product-completion-gates)

### 2026-11-22 — W35D4 (native forming and fatigue qualification passed)

- Verified all 20 SHA-256 entries and ran the staged CLI test and isolated FreeCAD 1.1.4 macro on the RTX 3060 with driver 615.78.08. CUDA executed six launches with device-resident buffers for 8, 16, 32 and 64 forming layers and 7 and 3 fatigue cycles. All compared forming quantities matched the CPU histories exactly, including both plastic moments and released force and moment. The rainflow tally matched exactly, life and damage histories passed the declared tolerances, and both final Miner damage values matched exactly. The empty CUDA batch was rejected as specified. [Native CLI log](../results/w35d4-cuda-dridSI/native/script.log) · [Checksums and driver](../results/w35d4-cuda-dridSI/cuda-host-validation.log)
- The isolated FreeCAD process ran all six jobs from saved setups and recovered the exact CUDA histories and backend metadata after saving and reopening. The live FreeCAD session independently passed the same workflow. [Isolated GUI log](../results/w35d4-cuda-dridSI/native/gui.log) · [Saved results](../results/w35d4-cuda-dridSI/native/forming-fatigue-results.FCStd) · [Live GUI log](../results/w35d4-cuda-dridSI/host-cuda/gui.log)
- The forming and fatigue portion passes. W35D4 remains unchecked while the developer qualifies a combined solid/shell/beam reference and records the structural support matrix. The roadmap permits CPU stages and asks for a supported GPU configuration per primary analysis family.

### 2026-11-22 — W35D4 (coupled solid/shell/beam CPU reference passed, SM86 staged)

- Added a headless [coupled static check](../tests/check_solid_shell_beam.cpp) using the W26D4 [Tet10 and offset laminate Tri6 fixture](../results/w26d4-29tJrA/freecad-cpu/shell-solid.json), the existing packed shell/solid and beam actions, and affine reduction. The beam root is offset `0.5 mm` from the shell face and the tip extends `3 mm` beyond its edge. The root uses two shell director rotations and the in-plane angle of the two-point shell chord. The six shell/solid nodes share translations; only the four off-face solid nodes are supported. A tip force of `(1.5, -2, -4) N` and a tip couple of `(0.35, -0.25, 0.2) N mm` exercise the directors, eccentricity and chord couple.
- Independently scattered the element matrices into a CPU full matrix, formed the CPU reduced system, and compared the full mixed action, all 36 reduced columns, the reduced solve, and all 18 equation reactions. Rigid motion tested the connection kinematics and element null action. The check independently transforms the beam root wrench and balances every interface force and director couple; it balances the beam root, the resultant across the six shared nodes, and the global support wrench. The solid cut carried `(1.5, -2, -4) N` and `(-0.65, -13, 6.2) N mm` about the shell attachment. Away from the beam's two attachment nodes, the shell transferred a peak nodal force component of `7.56 N`. The chord force pair had magnitude `1.55 N` per node.
- CPU and the CUDA-linked MFEM debug backend returned identical state and reaction data. The maximum full-action difference was `9.09e-13`, the reduced matrix and state matched exactly, and the reduced residual and nodal interface imbalance were at most `1.55e-13` in their respective force/moment units. Force and moment balance errors were `1.23e-13 N` and `5.93e-13 N mm`. The full and reduced actions, residual, reactions and interface balance are checked within `1e-9` in the applicable N, N mm or reduced matrix units; displacement, rotation and compatibility are checked within `1e-11 mm` or `1e-11 rad`. The reduced load tolerance is `1e-12` in the corresponding force or moment units. [CPU log](../results/w35d4-coupled-4yaA1V/cpu.log) · [CPU fields](../results/w35d4-coupled-4yaA1V/cpu.json) · [MFEM debug log](../results/w35d4-coupled-4yaA1V/debug.log)

  ```bash
  out=results/w35d4-coupled-4yaA1V
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_solid_shell_beam.cpp \
    deps/mfem-build-cpu/libmfem.a -o "$out/check_cpu" &&
    "$out/check_cpu" cpu results/w26d4-29tJrA/freecad-cpu/shell-solid.json "$out/cpu.json"
  ```

- The staged SM86 executable has SHA-256 `ed0ea648d96f2c18f68e05defd98a9bbd12c7b6479fd6805b37271c4f8cf0716`. The native test requires 41 coupled applications and current device buffers for both constituent actions and the reduction, with successful synchronization. It also compares all saved state, reaction and interface fields with the CPU result. Matrix construction, graph setup, column capture and dense factorization, independent cuts, reaction recovery and output use CPU. Local native execution exited `2` at `cudaGetDeviceCount: cudaErrorNoDevice`; no native result was produced here. The prior native forming/fatigue results match their starting checksums. [Manifest](../results/w35d4-coupled-4yaA1V/host-check.sha256) · [Host script](../results/w35d4-coupled-4yaA1V/run-host.sh) · [Local device log](../results/w35d4-coupled-4yaA1V/cuda-local.log)

  ```bash
  out=results/w35d4-coupled-4yaA1V
  sha256sum -c "$out/host-check.sha256" &&
    bash "$out/run-host.sh" > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'PASS saved CPU and native CUDA coupled fields and interface wrenches' "$out/cuda-host-validation.log"
  ```

| Structural family | Bounded reference and evidence | CUDA configuration and host stages |
| --- | --- | --- |
| Linear static mixed elements | [Beam/constraints](../results/w25d4-P0tTXC/cuda-host-validation.log), [laminate shell/solid](../results/w26d4-29tJrA/cuda-host-validation.log), and [coupled solid/shell/beam](../results/w35d4-coupled-4yaA1V/cuda-host-validation.log) | CUDA shell/solid and beam actions plus reduction in the combined fixture. Element matrices, dense factorization and reaction interpretation use CPU. |
| Nonlinear static and contact | [Adaptive two-material curved Tet10 with Coulomb reversal, restart and energy audit](../results/w22d4-coulomb-tBeN4u/cuda-host-validation.log) | CUDA bulk and normal actions, Coulomb batches and Krylov vectors. CPU search, projection, friction transport and scatter, history commits and iteration control. |
| Modal and spectral | [CPU prestressed pinned-beam modes](../results/w28d2-wZYhQA/check.log) from signed axial-preload checkpoints; [two-mode response spectrum](../results/w28d4-otfqiK/cuda-host-validation.log) | CUDA mass action on the spectrum fixture; eigensolve, participation, combinations and the loaded-beam reference use CPU. |
| Stability | [CPU imperfect Euler column continuation](../results/w27d3-0jTuPK/check.log) with signed seeds and end shortening; [linear column and plate buckling](../results/w27d4-2ehD57/cuda-host-validation.log) | CUDA sparse action, column sampling and eigenpair residual actions for linear buckling. Assembly and eigensolve use CPU, as does the separate postbuckling continuation. |
| Implicit transient | [Linear transient with 401 frames, restart and FreeCAD timestamps](../results/w29d4-G4KeID/cuda-host-validation.log) | CUDA linear acceleration solves. Assembly, time updates and checkpointing use CPU. |
| Explicit impact | [Prestressed bar impact with contact and saved energy histories](../results/w30d4-4lBDDJ/cuda-host-validation.log) | CUDA elastic action and state update. Prestress loading, contact and energy reporting use CPU. |
| Fracture | [Supplied-intensity cohesive and crack-advance histories](../results/w34d4-bae3LJ/cuda-host-validation.log) | CUDA cohesive and advance batches. Packing, commit and output use CPU. |
| Forming and fatigue | [Four strip refinements and rainflow/SWT coupon cases](../results/w35d4-cuda-dridSI/native/script.log), with [FreeCAD save/reopen](../results/w35d4-cuda-dridSI/native/gui.log) | CUDA layer constitutive state and per-cycle life/damage. Remap, release, rainflow, cumulative damage and persistence use CPU. |

- W35D4 stays unchecked for supervisor sign-off. Within the bounded [structural gate](SOLVER_ROADMAP.md#product-completion-gates) matrix above, the remaining check is native CUDA parity and verified residency for the single coupled solid/shell/beam reference on the RTX 3060. The matrix records the supported configurations and the CPU-only prestressed-mode and postbuckling examples.

### 2026-11-22 — W35D4 (structural gate acceptance)

- Verified all 13 checksums and ran the staged coupled static test on the RTX 3060 with driver 615.78.08. The Tet10 solid, laminated Tri6 shell and offset beam passed 41 coupled device applications with verified residency. The maximum full-action difference from direct CPU assembly was `4.55e-13`, with zero difference in the saved state and interface wrenches and `9.77e-15` maximum difference in the saved constraint reactions. Independent force and moment balance errors were `1.22e-13 N` and `5.96e-13 N mm`, and the peak remote shell force was `7.56 N`. [Host log](../results/w35d4-coupled-4yaA1V/cuda-host-validation.log) · [Saved CUDA result](../results/w35d4-coupled-4yaA1V/cuda.result.json)
- Accepted W35D4 for the reference configurations listed in the support matrix after the forming and fatigue CLI and FreeCAD checks and the coupled assembly check passed. The matrix records CUDA stage coverage and the scope of the CPU-only prestressed-mode and postbuckling references. W36D1, the error estimator and adaptivity benchmark, is next in the dispatcher queue.

### 2026-11-22 — W36D1 (CPU diffusion adaptivity passed)

- Added a serial CPU reference for scalar unit diffusion on straight, two-dimensional Q1 quadrilaterals. The [estimator](../solver/diffusion_adaptivity.hpp) uses MFEM's Zienkiewicz–Zhu recovery to compare each discrete element gradient with a recovered continuous gradient. Refinement marks a descending subset carrying the requested share of squared indicators. Coarsening merges complete leaf sibling groups below a root-sum-square error threshold. Both use a one-level hanging-node limit and transfer the active field for the next solve. This qualification covers the diffusion reference API; the existing CLI and FreeCAD workflows have no adaptivity integration.
- The [benchmark](../tests/check_diffusion_adaptivity.cpp) prescribes the analytical harmonic trace `r^(2/3) sin(2θ/3)` on a 270-degree L-shaped domain. The energy error is the L2 norm of the gradient difference. The degree-24 and degree-48 quadrature estimates agreed within 1% throughout. With a 65% squared-indicator marking share, adaptive refinement reached error `0.0500010` at 128 true DOFs (89 free), beating the finest uniform error of `0.0552474` at 833 true DOFs (705 free). The test requires reaching the uniform accuracy at less than 75% of its DOFs. The recovery estimate divided by the actual energy error ranged from `0.679` to `1.260` over the benchmark. [DOF and error history](../results/w36d1-p47atK/error-vs-dofs.csv)
- Coarsening at a per-parent threshold of 20% of the fine global estimate reduced 232 true DOFs to 137. Energy error changed from `0.0355756` to `0.0483759`, within the tested factor of 1.5. Readaptation reduced the error to `0.0336064` at 247 true DOFs. The recovered-gradient affine patch passed before and after mesh changes, and the affine coarsening transfer had L2 error `1.12e-16` against `1e-12`. The warnings-as-errors build passed, and the undefined-behavior sanitizer run reproduced the log byte for byte. [Acceptance log](../results/w36d1-p47atK/check.log) · [Sanitizer log](../results/w36d1-p47atK/ubsan.log)

  ```bash
  out=results/w36d1-p47atK
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu \
    -isystem deps/mfem tests/check_diffusion_adaptivity.cpp deps/mfem-build-cpu/libmfem.a \
    -o "$out/check_diffusion_adaptivity" &&
    "$out/check_diffusion_adaptivity"
  ```

- W36D1 is accepted for the stated CPU workflow. W36D2, reproducible parameter sweeps and result aggregation, is next.

### 2026-11-22 — W36D2 (headless and FreeCAD parameter sweep passed)

- Added a [shared sweep runner](../addon/mfem_freecad/parameter_sweep.py) for the CPU rectangular-strip forming workflow. A version 1 sweep embeds the ordinary forming job and varies strip width, imposed curvature, or both. It runs the Cartesian product in width-first order, retaining the supplied value order within each axis. Each row records the two realized parameters, forming moment in N mm, and released curvature in mm⁻¹. The report includes metric ranges and excludes timestamps and temporary paths so it can be compared directly across reruns.
- The [acceptance check](../tests/check_parameter_sweep.py) reran the saved W35D4 64-layer donor model at widths 2 and 4 mm and imposed curvatures `0.001`, `0.005`, and `−0.005 mm⁻¹` on a freshly built CPU executable. All six cases matched the analytical strip moment and springback. Maximum released-curvature error was `5.37e-7 mm⁻¹` against `1e-6 mm⁻¹` in the plastic cases, and the elastic cases released to zero within `1e-12 mm⁻¹`. Doubling width doubled the forming moment while leaving released curvature unchanged. Reports from two headless runs matched byte for byte. The one-axis case retained the base curvature, and duplicate values and invalid forming geometry failed without emitting an aggregate. [Sweep input](../results/w36d2-KzO2c3/sweep.json) · [Headless log](../results/w36d2-KzO2c3/headless.log) · [Aggregate](../results/w36d2-KzO2c3/headless.json)
- In live FreeCAD 1.1.4, created a fixture-based setup through the same object constructor used by the new **Forming parameter sweep** command. The existing session had already initialized the workbench, so the current command was registered in that session for the check. Invoked the command on the saved and reopened setup, saved and reopened the result, then reran it. Both FreeCAD runs matched the headless JSON byte for byte. A failed case left the earlier successful report intact. The saved setup embeds the job and axes and stores the executable path. [GUI log](../results/w36d2-KzO2c3/gui.log) · [Saved setup](../results/w36d2-KzO2c3/SweepSetup.FCStd) · [Saved result](../results/w36d2-KzO2c3/SweepResults.FCStd)

  ```bash
  out=results/w36d2-KzO2c3
  cmake --build "$out/build-cpu" --target mfem-forming-fatigue &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_parameter_sweep.py \
      "$out/build-cpu/mfem-forming-fatigue" results/w35d4-MtLt5P/forming-64.job.json "$out"
  ```

- To repeat the GUI check, place `addon` and `tests` on the live FreeCAD Python path. Call `check_parameter_sweep.check_gui(output / "build-cpu/mfem-forming-fatigue", output)` with the absolute results directory used above. Compare `headless.json` and `freecad.json` with `cmp`.
- W36D2 is accepted for the stated CPU forming model family. W36D3, sensitivity calculation, is next.

### 2026-11-22 — W36D3 (CPU truss compliance sensitivities passed)

- Added a [CPU truss sensitivity reference](../solver/truss_sensitivity.hpp) using the existing axial stiffness and homogeneous multipoint elimination. For fixed geometry, nodal forces and constraints it solves once for displacement, evaluates compliance `C = fᵀu` in N mm, and returns one derivative per member area in N/mm. The area derivative is `−(E/L) δ²`, where `δ` is the solved axial extension. The scope is linear statics with positive areas and a nonsingular reduced system. The check rejects zero area, a mechanism and a nonzero prescribed displacement.
- The [benchmark](../tests/check_truss_sensitivity.cpp) applies `(420, −830) N` to a three-member planar truss with two free translations, three distinct areas and three moduli. The displacement matched an independent two-DOF equilibrium within `1e-13 mm` and the compliance of `18.2550373317 N mm` within `1e-11 N mm`. The area-scaling identity `Σ Aₑ ∂C/∂Aₑ = −C` passed within `1e-11 N mm`.
- Every coordinate derivative and one mixed-sign design direction were checked by central differences at relative step scales `1e-2`, `1e-3` and `1e-4`. The maximum relative discrepancy decreased from `7.50e-5` through `7.50e-7` to `7.49e-9`, below the `2e-8` acceptance tolerance. The line-element and multipoint regressions also passed. [Sensitivity log](../results/w36d3-G9LZvM/truss_sensitivity.log) · [Line-element regression](../results/w36d3-G9LZvM/line_elements.log) · [Multipoint regression](../results/w36d3-G9LZvM/multipoint_constraints.log)

  ```bash
  out=results/w36d3-G9LZvM
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu \
    -isystem deps/mfem tests/check_truss_sensitivity.cpp deps/mfem-build-cpu/libmfem.a \
    -o "$out/check_truss_sensitivity" &&
    "$out/check_truss_sensitivity"
  ```

- W36D3 is accepted for the CPU reference. W36D4, the first optimization workflow, is next.

### 2026-11-22 — W36D4 (CPU truss topology optimization passed)

- Added a [headless CPU topology reference](../solver/truss_topology.hpp) for a fixed ground structure, fixed supports and one fixed load case. It minimizes compliance using the W36D3 area sensitivities and cubic density penalization with a `1e-4` stiffness floor. Projected descent enforces densities in `[0, 1]` and a weighted material volume `Σ ρₑ Aₑ Lₑ`; backtracking accepts only compliance-decreasing steps. The reference returns the final densities and accepted compliance and volume history.
- The [benchmark](../tests/check_truss_topology.cpp) reused the W36D3 geometry and load and set the three full member volumes to `600 mm³` each. At a budget of `1200 mm³`, compliance fell from `63.8536508621` to `28.6468562603 N mm` in five accepted steps, a `55.14%` reduction against the required `50%`. Every accepted step stayed within `1e-12` of the target volume fraction, and the repeated run produced exactly the same history and densities. The final densities were within `1e-8` of `[0, 1, 1]`. [Accepted history](../results/w36d4-V20I8R/accepted-history.csv)
- With the diagonal member genuinely removed, compliance was `28.6492640693 N mm`. This matched the independent two-DOF solution within `1e-11 N mm` and was the best of the three feasible binary two-member layouts. The interpolated and removed-member results agreed within `1e-4` relative. A second case with unequal full member volumes `450/600/600 mm³` also satisfied the `1200 mm³` target within `1e-8 mm³` while reducing compliance from `52.1863910349` to `28.6474581459 N mm`. An invalid volume budget was rejected. Both the sanitizer run and the W36D3 regression reproduced their respective acceptance logs byte for byte. [Acceptance log](../results/w36d4-V20I8R/check.log) · [Sanitizer log](../results/w36d4-V20I8R/ubsan.log) · [Sensitivity regression](../results/w36d4-V20I8R/sensitivity.log)

  ```bash
  out=results/w36d4-V20I8R
  c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -isystem deps/mfem-build-cpu \
    -isystem deps/mfem tests/check_truss_topology.cpp deps/mfem-build-cpu/libmfem.a \
    -o "$out/check_truss_topology" &&
    "$out/check_truss_topology"
  ```

- W36D4 is accepted for the CPU ground-structure reference. W37D1, the versioned user-material extension interface, is next.

### 2026-11-22 — W37D1 (user-material ABI v1 and Maxwell parity passed)

- Added a versioned [C material-point ABI](../solver/user_material_v1.h) and [shared-library loader](../solver/user_material.hpp) for the Linux CPU reference. The descriptor reports ABI version and size, material ID, parameter and state counts, and supported devices. The callback takes tensor small strain, a tangent direction, an increment duration and read-only committed state. It returns stress and tangent action in MPa and disposable trial state. The caller owns the buffers and decides when to commit. ABI v1 accepts CPU callbacks with host pointers, and an explicit CUDA request fails before evaluation. This checkpoint covers the standalone material-point API.
- The [independently compiled C fixture](../tests/fixtures/user_material_maxwell.c) implements a single-branch generalized Maxwell law and advertises CPU capability. The [check](../tests/check_user_material.cpp) matched built-in CPU Maxwell through an instantaneous increment, relaxation, a rejected and retried reversal, and unloading. Maximum stress error was `2.22e-16 MPa`, stored strain error was zero, and branch stress error was `7.11e-15 MPa`, against the `5e-12` tolerances in the respective units. The maximum tangent-action discrepancy from centered differences of the built-in stress was `1.54e-10 MPa` against `2e-8 MPa`.
- The loader rejected the separately built incompatible ABI descriptor, an explicit CUDA request, and a wrong state size. Committed state remained identical after both a deliberately rejected trial and a callback failure. The existing analytical Maxwell and CPU material-point state regressions passed. [Acceptance log](../results/w37d1-kBS3Ho/check.log) · [Maxwell regression](../results/w37d1-kBS3Ho/maxwell.log) · [State regression](../results/w37d1-kBS3Ho/state.log)

  ```bash
  out=results/w37d1-kBS3Ho
  cc -std=c11 -O2 -Wall -Wextra -Werror -fPIC -shared -Isolver \
    tests/fixtures/user_material_maxwell.c -lm -o "$out/maxwell.so" &&
    cc -std=c11 -O2 -Wall -Wextra -Werror -fPIC -shared -DMFG_FIXTURE_ABI_VERSION=2 \
      -Isolver tests/fixtures/user_material_maxwell.c -lm -o "$out/incompatible.so" &&
    c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
      -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_user_material.cpp \
      deps/mfem-build-cpu/libmfem.a -ldl -o "$out/check_user_material" &&
    "$out/check_user_material" "$out/maxwell.so" "$out/incompatible.so"
  ```

- W37D1 is accepted for the CPU material-point ABI. W37D2, the custom element/operator example, is next.

### 2026-11-22 — W37D2 (custom connector and CPU capability reporting passed)

- Added a versioned [C local-operator ABI](../solver/user_operator_v1.h) and [MFEM adapter](../solver/user_operator.hpp) for Linux CPU reference use. A shared library reports its ABI version and size, ID, local dimension, parameter count and device support. The callback applies a square linear operator to borrowed host arrays. The adapter publishes a finite result only on success. The caller owns global DOF mapping and constraints. ABI v1 reports CPU support, and requesting CUDA fails before applying the operator.
- The separately compiled [C example](../tests/fixtures/user_operator_connector.c) implements an oblique two-node connector with different axial and transverse stiffnesses on six translational DOFs. The [acceptance check](../tests/check_user_operator.cpp) compared all six columns with independently assembled built-in directional springs. The maximum action difference was zero at reported precision, and uniform translation produced zero force. Under an applied load of `(13, −8, 16) N`, the matrix-free constrained solve took two iterations. Displacement matched the assembled CPU solve within `5.55e-17 mm`, and the largest reaction error and free residual were `3.55e-15 N`. The respective action, displacement and balance limits are `1e-12 N`, `1e-13 mm` and `1e-12 N`.
- The check confirmed reported CPU and host-memory capabilities and rejected an explicit CUDA request, an incompatible ABI version, a wrong parameter count and a zero connector axis. The callback failure preserved the output vector. UBSan reproduced the acceptance log exactly, the W37D1 user-material check reproduced its prior log, and the multipoint regression passed. [Acceptance log](../results/w37d2-sdZ1VJ/check.log) · [Sanitizer log](../results/w37d2-sdZ1VJ/ubsan.log) · [Multipoint regression](../results/w37d2-sdZ1VJ/multipoint.log)

  ```bash
  out=results/w37d2-sdZ1VJ
  cc -std=c11 -O2 -Wall -Wextra -Werror -fPIC -shared -Isolver \
    tests/fixtures/user_operator_connector.c -lm -o "$out/connector.so" &&
    cc -std=c11 -O2 -Wall -Wextra -Werror -fPIC -shared -DMFG_FIXTURE_OPERATOR_ABI_VERSION=2 \
      -Isolver tests/fixtures/user_operator_connector.c -lm -o "$out/incompatible.so" &&
    c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
      -isystem deps/mfem-build-cpu -isystem deps/mfem tests/check_user_operator.cpp \
      deps/mfem-build-cpu/libmfem.a -ldl -o "$out/check_user_operator" &&
    "$out/check_user_operator" "$out/connector.so" "$out/incompatible.so"
  ```

- W37D2 is accepted for the CPU local operator example. W37D3, the Abaqus input-deck subset importer, is next.

### 2026-11-23 — W37D3 (Abaqus subset import and CPU verification passed)

- Added the [headless importer](../scripts/import_abaqus.py) and [subset documentation](ABAQUS_SUBSET.md). A flat deck of C3D8 bricks with one linear static step converts to a schema-v2 CPU job. Native fields carry region materials, prescribed translations and concentrated forces. Original node IDs use the native mapping. The `abaqus` metadata records element labels, named node and element sets, section assignments and step name.
- The [acceptance check](../tests/check_abaqus_import.py) verified sparse original labels, two element groups with separate section materials at `1000` and `2000 MPa`, the shared face, a named boundary set, a single-node restraint and a mix of set and single-node loads. The [deck](../tests/fixtures/abaqus_two_region_hex8.inp) ran on a freshly built CPU solver. The interface and tip displaced `0.01` and `0.015 mm` under `10 N`. The maximum displacement discrepancy was `6.94e-18 mm` against `1e-10 mm`, and the support resultant balanced the load within `1e-9 N`. Result node IDs matched the source IDs. [Imported job](../results/w37d3-RjZcH6/imported.json) · [CPU result](../results/w37d3-RjZcH6/result.json) · [Acceptance log](../results/w37d3-RjZcH6/check.log)
- All 11 negative cases returned exit status 1 with line-numbered diagnostics and empty stdout. These cover unsupported keywords, options and element type, nonlinear geometry, a nonzero model-level restraint, missing references, overlapping sections and repeated loads. [Diagnostics](../results/w37d3-RjZcH6/diagnostics.log) · [Acceptance checksums](../results/w37d3-RjZcH6/acceptance.sha256)

  ```bash
  out=results/w37d3-RjZcH6
  cmake -S . -B "$out/build-cpu" -DMFG_CUDA=OFF -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS_RELEASE='-O1 -DNDEBUG' -DMFEM_DIR="$PWD/deps/mfem-build-cpu" &&
    cmake --build "$out/build-cpu" --target mfem-solid -j1 &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_abaqus_import.py "$out/build-cpu/mfem-solid" "$out"
  ```

- W37D3 is accepted for the documented import subset. W37D4, mesh and result exchange and batch interoperability, is next.

### 2026-11-23 — W37D4 (Hex8 mesh/result exchange and batch parity passed)

- Added an [ordered batch runner](../scripts/exchange_batch.py) and [exchange documentation](MESH_RESULT_EXCHANGE.md) for native v2 linear Hex8 CPU jobs and the W37D3 Abaqus subset. Each successful case retains the solved job, original result, solver log, VTK unstructured grid and metadata JSON. Before attaching results to the mesh, the exporter verifies node order, connectivity and region IDs. The VTU carries undeformed geometry, persistent point and cell labels, regions, displacements, applied forces and support reactions. The JSON metadata preserves material definitions, named source sets, section assignments, step name and actual backend when applicable.
- The [acceptance check](../tests/check_mesh_result_exchange.py) constructed the native two-material solid independently with a different node order and reversed element order. VTK 9.7.1 read both exported grids. Coordinates, connectivity by persistent labels, regions, materials and units matched exactly, and the imported group, section and step metadata was preserved. Maximum native/imported differences were `1.73e-18 mm` displacement, zero applied force and `4.44e-16 N` support reaction, against `1e-12 mm` and `1e-9 N`. The tip reached `0.015 mm` and reactions balanced `10 N`. [Acceptance log](../results/w37d4-VPRYQv/check.log) · [Batch report](../results/w37d4-VPRYQv/verified/accepted/batch.json) · [Native VTU](../results/w37d4-VPRYQv/verified/accepted/native/result.vtu) · [Imported VTU](../results/w37d4-VPRYQv/verified/accepted/imported/result.vtu) · [Imported metadata](../results/w37d4-VPRYQv/verified/accepted/imported/metadata.json)
- A mismatched result node order was rejected before export. A failed import and a failed solve were recorded in order without publishing VTUs for those cases. The intervening valid case still converged and reproduced its VTU byte for byte. A rerun against an existing destination was rejected and preserved the prior report. The W37D3 regression passed again and the prior CPU executable was verified against its recorded checksum. [Mixed outcome report](../results/w37d4-VPRYQv/verified/partial/batch.json) · [Import regression](../results/w37d4-VPRYQv/import-regression.log) · [Acceptance checksums](../results/w37d4-VPRYQv/acceptance.sha256)

  ```bash
  out=$(mktemp -d results/w37d4-recheck-XXXXXX)
  sha256sum -c results/w37d3-RjZcH6/acceptance.sha256 &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_mesh_result_exchange.py \
      results/w37d3-RjZcH6/build-cpu/mfem-solid "$out"
  ```

- W37D4 is accepted for the documented CPU exchange. W38D1, pinned HIP bring-up, is next.

### 2026-11-23 — W38D1 (CPU references passed, pinned HIP build and native parity blocked)

- Staged a [baseline HIP build recipe](../scripts/build_hip_baseline.sh) pinned to the existing clean MFEM revision `a01719101027383954b69af1777dc828bf795d62`, ROCm `7.2.0`, and `gfx1100`. A Linux ROCm 7.2-supported RX 7900 XTX is a candidate qualification host. The solver route accepts explicit HIP for fixed-step Tet4 bulk, frictionless rigid-plane and small-sliding contact. It checks the active MFEM backend, synchronizes the final residual and optional tangent check, and verifies that their output buffers are current device allocations. The result reports the physical device, contact stage, Krylov vector backend and CPU control and recovery stages. [MFEM backend reference](https://mfem.org/howto/assembly_levels/) · [ROCm 7.2 compatibility](https://rocm.docs.amd.com/en/docs-7.2.0/compatibility/compatibility-matrix.html) · [AMD Radeon Linux support](https://rocm.docs.amd.com/projects/radeon-ryzen/en/docs-7.2/docs/compatibility/compatibilityrad/native_linux/native_linux_compatibility.html)
- Built the current CPU source in isolation and ran the [baseline check](../tests/check_hip_baseline.py) on the existing operators and contacts. The patch, rigid plane and W01D1 two-body compression converged. Their tangent errors were `1.82e-10`, `2.82e-11` and `1.74e-11`. The rigid-plane reaction was `107.44947236 N` and the two-body contact force was `10.02720779 N`. Every result field apart from elapsed time matched the prior W37D3 CPU binary exactly. The rebuilt CPU binary rejected an explicit HIP request with exit 2 before solving. [CPU check](../results/w38d1-YR4Ije/cpu.log) · [CPU result comparison](../results/w38d1-YR4Ije/cpu-comparison.log) · [CPU binary checksum](../results/w38d1-YR4Ije/cpu-executable.sha256)

  ```bash
  out=results/w38d1-YR4Ije
  compression=results/w01d1-8F6imo/source/results/deformable-tests/compression-cpu.job.json
  PYTHONDONTWRITEBYTECODE=1 python tests/check_hip_baseline.py \
    "$out/build-cpu/mfem-solid" "$compression" "$(mktemp -d "$out/cpu-recheck-XXXXXX")/run"
  ```

- The local HIP build command exited 2 before CMake because `/opt/rocm/bin/hipcc` and `/opt/rocm/.info/version` are missing. No `hipcc`, `rocminfo` or `rocprofv3` is available in the sandbox. PCI and sysfs expose an `amdgpu`-bound Phoenix `1002:15bf` with KFD target `110003`, distinct from the pinned `gfx1100` target. The corresponding `/dev/kfd` and `/dev/dri/renderD129` device nodes are absent inside the sandbox. The HIP compiler path and runtime evidence remain unverified. [Local preflight](../results/w38d1-YR4Ije/preflight.log) · [Exact build failure](../results/w38d1-YR4Ije/config-hip.log)
- Resume on a supported `gfx1100` host with an isolated ROCm 7.2.0 prefix containing HIP, hipBLAS and hipSPARSE development libraries, plus `rocminfo` and `rocprofv3`. Verify the staged sources and fixtures before the build. Build the CPU reference from the same pinned source on that host. Native acceptance requires both residency checks on all three fixtures, nonzero contact and HIP Krylov on both contact fixtures, exact topology counts and active small-sliding node count, displacement and penetration within `1e-8 mm`, forces and reactions within `1e-6 N`, element stress within `1e-5 MPa`, determinant within `1e-8`, and directional tangent relative error below `1e-6`. Save the runtime results and kernel trace. [Host source and fixture checksums](../results/w38d1-YR4Ije/host-check.sha256) · [AMD profiler reference](https://rocm.docs.amd.com/projects/rocprofiler-sdk/en/docs-7.2.1/how-to/using-rocprofv3.html)

  ```bash
  root=$PWD
  out="$root/results/w38d1-YR4Ije"
  rocm="$out/toolchain/rocm-7.2.0"
  compression="$root/results/w01d1-8F6imo/source/results/deformable-tests/compression-cpu.job.json"
  export LD_LIBRARY_PATH="$rocm/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
  sha256sum -c "$out/host-check.sha256" &&
    test -r /dev/kfd && test -w /dev/kfd &&
    "$rocm/bin/rocminfo" > "$out/rocminfo.log" &&
    rg -q 'Name:[[:space:]]+gfx1100([[:space:]]|$)' "$out/rocminfo.log" &&
    bash scripts/build_hip_baseline.sh "$rocm" "$out/hip" > "$out/host-hip-build.log" 2>&1 &&
    cmake -S deps/mfem -B "$out/host-cpu/mfem" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=17 \
      -DMFEM_USE_MPI=OFF -DMFEM_USE_METIS=OFF -DMFEM_ENABLE_EXAMPLES=OFF \
      -DMFEM_ENABLE_MINIAPPS=OFF -DMFEM_ENABLE_TESTING=OFF &&
    cmake --build "$out/host-cpu/mfem" --parallel 4 &&
    cmake -S . -B "$out/host-cpu/solver" -DCMAKE_BUILD_TYPE=Release -DMFG_CUDA=OFF \
      -DMFEM_DIR="$out/host-cpu/mfem" &&
    cmake --build "$out/host-cpu/solver" --target mfem-solid --parallel 2 &&
    PYTHONDONTWRITEBYTECODE=1 python tests/check_hip_baseline.py "$out/host-cpu/solver/mfem-solid" \
      "$compression" "$out/native" --hip-solver "$out/hip/solver/mfem-solid" > "$out/native.log" 2>&1 &&
    rg -F 'PASS native HIP Tet4 operator, rigid-plane and small-sliding contact parity' "$out/native.log" &&
    mkdir "$out/trace" &&
    (cd "$out/trace" && "$rocm/bin/rocprofv3" --kernel-trace --output-format csv -- \
      "$out/hip/solver/mfem-solid" "$out/native/small-sliding-hip.job.json" "$out/trace/profiled.result.json") &&
    rg -m 2 'KERNEL_DISPATCH' "$out/trace" -g '*kernel_trace.csv'
  ```

- W38D1 stays unchecked pending the pinned native build and AMD device parity. W38D2 was left open.

### 2026-11-23 — W39D1 (one-rank and two-rank MPI Tet4 action passed)

- Added a [CPU MPI Tet4 mesh reference](../solver/distributed_tet4.hpp) that builds an explicit balanced partition from stable element ID order. Each rank starts with the same straight conforming Tet4 mesh and source labels. Each element belongs to its partition rank, while the lowest incident rank owns each shared vertex. The mapping verifies local connectivity against the source after MFEM constructs its ParMesh. Source vertex and element IDs remain 64-bit. A P1 vector DOF is identified for comparison by its source node ID and XYZ component, independently of the MFEM/HYPRE true-DOF numbering.
- The [acceptance check](../tests/check_mpi_partition.cpp) used 12 tetrahedra and 12 vertices, with nonsorted labels above `2³²`. The two-rank partition assigned six elements to each rank, with eight and four owned vertices and four shared interface vertices. Every element and vertex had exactly one owner, and the vertex owners agreed with local MFEM true-DOF ownership. The CPU HYPRE parallel elasticity action agreed with independent serial assembly within `7.11e-15 N` at one rank and `1.07e-14 N` at two ranks. The saved one-rank and two-rank actions matched by stable labels within `1.07e-14 N`, below `1e-10 N`. [One-rank log](../results/w39d1-WOhyH5/one-rank.log) · [Two-rank log](../results/w39d1-WOhyH5/two-rank.log) · [Two-rank fields](../results/w39d1-WOhyH5/two-rank.json) · [Checksums](../results/w39d1-WOhyH5/acceptance.sha256)
- Used Open MPI 5.0.11 and the W15D1 isolated dependencies, MFEM `a57763ace9c9ff67a57cdb4457a6d7caf79eae93` and HYPRE `d3243638e7dee5208cb4ea643610fa9bdb74123b`. The sandbox launcher initially failed at PMIx `socket()` with errno 1 and exit 213. The exact two-rank command then ran outside the sandbox and exited 0. [Sandbox log](../results/w39d1-WOhyH5/two-rank-sandbox.log)

  ```bash
  out=results/w39d1-WOhyH5
  p=results/w15d1-LhfCEu/install
  mpicxx -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem "$p/mfem-tribol/include" -isystem "$p/hypre/include" tests/check_mpi_partition.cpp \
    "$p/mfem-tribol/lib/libmfem.a" "$p/hypre/lib/libHYPRE.a" -o "$out/check_mpi_partition" &&
    "$out/check_mpi_partition" "$out/one-rank.json" &&
    mpirun -n 2 "$out/check_mpi_partition" "$out/two-rank.json" "$out/one-rank.json"
  ```

- W39D1 is accepted for the fixed-mesh CPU MPI reference. W39D2, device halo exchange, is next.
- The supervisor independently launched both rank counts under Open MPI 5.0.11 with a 25-second timeout per run. The new JSON outputs matched the developer's acceptance files byte for byte. Both runs exited 0. [Host environment and checksums](../results/w39d1-WOhyH5/host-mpi-n5Ao6D/environment.log) · [Independent two-rank log](../results/w39d1-WOhyH5/host-mpi-n5Ao6D/two-rank.log)

### 2026-11-23 — W39D2 (MPI halo CPU parity passed, SM86 staged)

- Added a [fixed Tet4 distributed elasticity action](../solver/distributed_tet4_halo.hpp) using the W39D1 local rows, stable vertex IDs and owners. Ranks exchange the ghost requests once by ID. Each application packs owner displacements, fills ghost rows and evaluates the local linear elasticity matrices. It then sends ghost residual contributions back to their owners, accumulates them and clears the ghost outputs. CPU and CUDA share the same plan and local action. CUDA packs, unpacks, applies the element matrices and accumulates on device. MPI exchanges explicit host staging buffers, and element matrices are constructed on CPU. The reference uses ordinary MPI host-buffer semantics. [Open MPI CUDA transport reference](https://docs.open-mpi.org/en/main/tuning-apps/accelerators/cuda.html)
- The [check](../tests/check_mpi_device_halo.cpp) reuses the W39D1 12-element geometry and compares both the original displacement and a second scaled action by stable ID. Ghost inputs start as NaNs and returned ghost forces must be zero. The CPU-only executable passed at one rank. The CUDA-linked executable passed at two CPU ranks after the sandbox PMIx socket restriction was bypassed for the exact local check. Both runs agreed with the independent W39D1 one-rank reference within `1.42e-14 N`, against `1e-10 N`. The two-rank run sent four XYZ halo values per direction, or 12 doubles and 96 bytes in each phase per action. [One-rank CPU log](../results/w39d2-Q6JcQ1/one-rank-cpu.log) · [Two-rank CPU log](../results/w39d2-Q6JcQ1/two-rank-cpu.log) · [Saved two-rank action](../results/w39d2-Q6JcQ1/two-rank-cpu.json)
- Built and linked the executable with CUDA `12.8.93` for SM86 and the W39D1 MPI MFEM and HYPRE libraries. The SM86 executable SHA-256 is `e8ce241d1ca9950d1848b77417ac36085f1fd4276eb4c597a24f6fa4919860dd`. Local explicit CUDA returned `cudaErrorNoDevice, visible=0` and wrote no result. PCI enumeration shows one NVIDIA RTX 3060 and an AMD adapter, so the two-CUDA-device acceptance also needs a different hardware configuration. [Device preflight](../results/w39d2-Q6JcQ1/device-preflight.log) · [Local CUDA log](../results/w39d2-Q6JcQ1/cuda-local.log) · [Host manifest](../results/w39d2-Q6JcQ1/host-check.sha256)
- Run the staged binary on a compatible Linux/Open MPI host with two CUDA SM86 devices visible to both ranks. Acceptance requires distinct CUDA UUIDs, verified device allocations, positive kernel counts on both ranks, 12 values through each halo phase, and both global force actions within `1e-10 N` of W39D1. The result must report CUDA element and halo actions and host-staged MPI. Record the host device list, log and JSON result.

  ```bash
  out=results/w39d2-Q6JcQ1
  reference=results/w39d1-WOhyH5/one-rank.json
  sha256sum -c "$out/host-check.sha256" &&
    nvidia-smi -L > "$out/host-device-list.log" &&
    mpirun -n 2 "$out/check_cuda" cuda "$reference" "$out/two-rank-cuda.json" \
      > "$out/cuda-host-validation.log" 2>&1 &&
    rg -F 'PASS Tet4 halo elasticity against W39D1' "$out/cuda-host-validation.log"
  ```

- W39D2 stays unchecked pending this two-GPU check. W39D3 remains open.
- Supervisor verified all seven staged checksums and reran the staged binary on the host. The two-rank CPU result matched the developer's result byte for byte. In CUDA mode, both MPI ranks reached device discovery and returned `cudaSuccess, visible=1` with the RTX 3060 and driver 615.78.08. The run exited 1 before any kernels launched and wrote no CUDA result. W39D2 remains open and is deferred in the dispatcher until a compatible host with two distinct CUDA SM86 devices is available. [Host inventory and hashes](../results/w39d2-Q6JcQ1/host-mpi-MK59mM/environment.log) · [CPU rerun](../results/w39d2-Q6JcQ1/host-mpi-MK59mM/two-rank-cpu.log) · [Native CUDA attempt](../results/w39d2-Q6JcQ1/host-mpi-MK59mM/two-rank-cuda.log)

### 2026-11-23 — W39D3 (two-rank CPU Tri3 contact passed)

- Added a [distributed contact reference](../solver/distributed_contact.hpp) for one explicit frictionless Tri3 interface. MPI replicates current owner facet records and filters ghost copies before sending. The owner of each slave facet owns its directed candidates, keyed by the stable slave and master element labels and face numbers. The existing broad phase, narrow phase and three-point penalty integration select one master per slave quadrature point. Stable facet ordering makes the seam tie deterministic. Each nodal residual is accumulated only on its vertex owner. This reference uses host collectives on homogeneous CPU ranks and replicates the interface records.
- The [acceptance fixture](../tests/check_mpi_contact.cpp) split a master seam across two ranks, used an opposite-rank slave and gave mirrored ghost copies stale coordinates. Both rank counts produced the same two unique candidates and three active samples in compression, with both master facets receiving force. Three nodal contributions crossed to the remote owner. The physical forces were `+100 N` and `−100 N`. Net force and moment norms were `1.42e-14 N` and `3.55e-15 N mm`, below `1e-10` in their respective units. The owned nodal results matched the one-rank run exactly and had zero difference from the serial penalty operator. Reopening kept the two candidates and produced zero active samples and force. Repeated owner records failed explicitly. The moving Tri3 penalty regression passed. [One-rank log](../results/w39d3-XroalK/one-rank.log) · [Two-rank log](../results/w39d3-XroalK/two-rank.log) · [Saved fields](../results/w39d3-XroalK/two-rank.json) · [Regression log](../results/w39d3-XroalK/regression.log)
- Reused the W39D1 MPI MFEM and HYPRE installations with Open MPI 5.0.11. The two-rank launcher hit the sandbox PMIx socket restriction and exited 213. The exact two-rank acceptance command ran outside the sandbox and exited 0. [Sandbox log](../results/w39d3-XroalK/two-rank-sandbox.log) · [Checksums](../results/w39d3-XroalK/acceptance.sha256)

  ```bash
  out=results/w39d3-XroalK
  p=results/w15d1-LhfCEu/install
  mpicxx -std=c++17 -O2 -Wall -Wextra -Werror -Isolver -Ideps/include \
    -isystem "$p/mfem-tribol/include" -isystem "$p/hypre/include" tests/check_mpi_contact.cpp \
    "$p/mfem-tribol/lib/libmfem.a" "$p/hypre/lib/libHYPRE.a" -o "$out/check_mpi_contact" &&
    "$out/check_mpi_contact" "$out/one-rank.json" &&
    mpirun -n 2 "$out/check_mpi_contact" "$out/two-rank.json" "$out/one-rank.json"
  ```

- W39D3 is accepted for the stated CPU interface. W39D4 is the next scaling task. W39D2 remains deferred for two-GPU validation.
- The supervisor independently ran both rank counts under Open MPI 5.0.11 with a 25-second timeout per run. Both exited 0 and produced byte-identical copies of the developer's corresponding one- and two-rank results. [Host environment and checksums](../results/w39d3-XroalK/host-mpi-MaGU3y/environment.log) · [Independent two-rank log](../results/w39d3-XroalK/host-mpi-MaGU3y/two-rank.log)

### 2026-11-23 — W39D4 (CPU scaling measurements and one-GPU structure passed, full matrix open)

- Added a [scaling check](../tests/check_mpi_scaling.cpp) and [rank comparison](../tests/compare_mpi_scaling.py) without changing the W39D1–D3 operators or staged binaries. The fixed 6,144-Tet4 elasticity case and the frictionless Tri3 contact patch run 24 measured applications after warm-up. Per-rank measurements cover wall time, the bulk MPI collectives, logical off-rank bytes and structural process peak RSS. CUDA reports the operator buffer allocation bytes and samples free device memory before and after operator construction. MPI payload excludes self, control messages and transport overhead. [CUDA memory API](https://docs.nvidia.com/cuda/cuda-driver-api/cuda-driver-api/group__CUDA__MEM.html)
- One- and two-rank CPU structural results matched by stable ID within `3.33e-16 N`, against `1e-9 N`. At one and two ranks the structural timings were `13.91` and `7.71 ms` for 24 applications, with `0` and `176256 bytes` of off-rank bulk payload. The two-rank maximum bulk MPI time was `2.64 ms`. Per-rank peak process RSS was `40808 KiB` at one rank and `58816/76052 KiB` at two ranks, including replicated mesh and runtime storage. CPU contact balanced `−25/+25 N` in both runs. Its wall time was `0.0754/0.0912 ms` with `0/11520 bytes` of payload. These are measured snapshots of the two reference workloads. [CPU comparison](../results/w39d4-yZr9YG/cpu-comparison.json) · [Two-rank CPU log](../results/w39d4-yZr9YG/two-rank-cpu.log)
- The SM86 executable ran natively on the RTX 3060 with one MPI rank. It verified CUDA-resident buffers, launched two kernels per structural action and matched the one-rank CPU force field within `5.36e-15 N`. Its 24 structural applications took `1.58 ms` with `7438896 bytes` of operator device buffers, a `10485760-byte` drop in free device memory, and zero off-rank payload. Contact remained CPU. The sandbox launcher failed on PMIx sockets for two ranks and reported zero CUDA devices. The exact two-rank CPU and singleton CUDA benchmark commands both exited 0 outside the sandbox. [Native one-GPU log](../results/w39d4-yZr9YG/one-rank-cuda.log) · [Device memory and parity](../results/w39d4-yZr9YG/one-gpu-comparison.log) · [SM86 manifest](../results/w39d4-yZr9YG/host-check.sha256)
- The second compatible CUDA device is unavailable. The existing native inventory and two-rank probe report one RTX 3060. Distributed Tri3 contact currently uses CPU collectives, and a distributed thermal operator is unavailable. The staged host command therefore closes only the outstanding **structural** one- and two-GPU measurement. Full acceptance also needs distributed contact and thermal GPU operator paths with their own native timing, memory, communication and parity records. [Host inventory](../results/w39d2-Q6JcQ1/host-mpi-MK59mM/environment.log) · [Two-rank device discovery](../results/w39d2-Q6JcQ1/host-mpi-MK59mM/two-rank-cuda.log)

  ```bash
  out=results/w39d4-yZr9YG
  sha256sum -c "$out/host-check.sha256" &&
    nvidia-smi -L > "$out/host-devices.log" &&
    mpirun -n 1 "$out/check_cuda" cuda "$out/host-one-gpu.json" > "$out/host-one-gpu.log" 2>&1 &&
    mpirun -n 2 "$out/check_cuda" cuda "$out/host-two-gpu.json" > "$out/host-two-gpu.log" 2>&1 &&
    PYTHONDONTWRITEBYTECODE=1 python tests/compare_mpi_scaling.py \
      "$out/host-one-gpu.json" "$out/host-two-gpu.json" > "$out/host-gpu-comparison.json"
  ```

- W39D4 remains unchecked. W39D2 and W40D1 were left as recorded.
- The supervisor independently verified the seven staged checksums and ran the one- and two-rank CPU benchmarks and one-rank CUDA benchmark. The CPU structure comparison reported `3.33e-16 N` maximum difference with `176256` structural and `11520` contact off-rank bytes over 24 applications at two ranks. The RTX 3060 passed the one-rank structural action with verified CUDA storage, two launches per action and `7438896` operator buffer bytes. Both ranks in the two-GPU run exited at discovery with `cudaSuccess, visible=1, required=2`. [CPU comparison](../results/w39d4-yZr9YG/host-scaling-QBQ43i/cpu-comparison.json) · [One-GPU log](../results/w39d4-yZr9YG/host-scaling-QBQ43i/one-rank-cuda.log) · [Two-GPU attempt](../results/w39d4-yZr9YG/host-scaling-QBQ43i/two-rank-cuda.log)

### 2026-11-23 — W39D4 (two-rank CPU and one-GPU thermal diffusion passed)

- Added a [scalar Tet4 diffusion action](../solver/distributed_tet4_thermal.hpp) and [MPI scaling check](../tests/check_mpi_thermal_scaling.cpp). The action reuses the stable-ID partition and sends one temperature per shared vertex in the forward halo and one nodal thermal residual per shared vertex in reverse. MFEM assembles the element matrices on the host. CUDA performs packing, element action and accumulation on verified device buffers. Field transfers and MPI collectives use host staging. This reference covers steady, linear diffusion with constant conductivity. The fixture has 6,144 elements and uses `0.15 W/(mm K)`. The check compares the stable-ID nodal field against an independently assembled serial MFEM bilinear form and the saved one-rank field. Each comparison and the global heat balance must agree within `1e-9 W`.
- The local one-rank CPU run passed with a maximum serial error of `2.04e-14 W` and net flux of `3.92e-14 W`. It used `906768 bytes` of operator buffers, `34356 KiB` peak process RSS and `1.189 ms` for 24 applications, with no off-rank payload. [Local CPU log](../results/w39d4-thermal-LRsdZx/one-rank-cpu.log)
- The native supervisor hashes match the staged executables and both new sources. The two-rank CPU field was identical to the local one-rank field. The ranks took about `1.011 ms` each for 24 applications, used `456444 bytes` of operator buffers per rank and reached `72988/55352 KiB` peak process RSS. The maximum sum of forward and reverse bulk MPI time on one rank was `0.407 ms`. The off-rank payload was `58752 bytes` for 24 applications, with 153 scalar sends in each phase per application across both ranks. Payload excludes control messages and transport overhead. [Native hashes and environment](../results/w39d4-thermal-LRsdZx/host-thermal-abZh31/environment.log) · [Two-rank CPU log](../results/w39d4-thermal-LRsdZx/host-thermal-abZh31/two-rank-cpu.log)
- The RTX 3060 single-rank run differed from the local CPU field by at most `2.20e-15 W` and from serial MFEM by `2.01e-14 W`. The net flux was `1.86e-14 W`. It reported verified device storage, two launches per application, `906768 bytes` of device operator buffers, a `2097152-byte` drop in free device memory after construction, and `226860 KiB` peak process RSS. It took `0.605 ms` for 24 applications with zero off-rank payload. [Native CUDA log](../results/w39d4-thermal-LRsdZx/host-thermal-abZh31/one-rank-cuda.log) · [Native CUDA measurements](../results/w39d4-thermal-LRsdZx/host-thermal-abZh31/one-rank-cuda.json)
- Run the following from the repository root. The script verifies the SM86 executable, CPU executable, inputs and sources, then writes fresh results in an isolated directory. On a host with two compatible devices visible to both ranks, append `--two-gpu` to also compare the thermal action across two distinct GPU UUIDs against the freshly measured singleton CUDA field. That run checks the same flux tolerances, 153 scalars per phase, and actual device launches and storage on each rank. [Host script](../results/w39d4-thermal-LRsdZx/run-host.sh) · [Checksums](../results/w39d4-thermal-LRsdZx/host-check.sha256)

  ```bash
  bash results/w39d4-thermal-LRsdZx/run-host.sh
  ```

- W39D4 remains unchecked. The native two-rank thermal CUDA probe exited before launch with `cudaSuccess, visible=1, required=2`. Structural and thermal qualification still require two distinct devices. The distributed frictionless Tri3 contact fixture remains on CPU. The existing curved CUDA normal operator takes Tri6 geometry, so the distributed Tri3 device stage still needs a compatible operator integration and its own parity and scaling run. [Thermal two-device probe](../results/w39d4-thermal-LRsdZx/host-thermal-abZh31/two-rank-cuda.log)

### 2026-11-23 — W39D4 (distributed Tri3 CUDA broad phase staged)

- The additive [Tri3 driver](../solver/distributed_contact_broad_phase.hpp) uses the W39D3 owner records and MPI exchange. It uploads the gathered current positions and the rank's slave/master connectivity to the existing [CUDA bounds and candidate kernels](../solver/contact_broad_phase_cuda.cuh). The sorted device candidates are the list supplied to the existing CPU facet filter, closest-point projection, active quadrature selection and penalty integration. Host MPI still exchanges owner facets and routes residual contributions. This covers the explicit frictionless seam fixture. The accepted CPU driver and earlier manifests continue to verify.
- The [one-rank CPU check](../results/w39d4-contact-3ZhT2B/cpu-final.log) passed with zero nodal difference from both the accepted distributed CPU path and serial CPU penalty in all three poses. Compression produced stable pairs `(9000000023,0,9000000011,1)` and `(9000000023,0,9000000017,3)`, with active quadrature points `0,2` on the first and `1` on the second. Slave/master force was `+100/-100 N`, net force was `1.42e-14 N` and net moment was `3.55e-15 N mm`, against `1e-10` in each unit. Opening retained both candidates and returned zero active samples and force. Separation returned no candidates or force. The closed CPU pose took `31.4 µs` wall time, including `5.14 µs` for search, `5.26 µs` for CPU projection and scatter, and `13.62/0.54 µs` for the facet/force collectives, with zero off-rank payload. These are single-application measurements. [Fields and stage measurements](../results/w39d4-contact-3ZhT2B/cpu-final.json)
- The [acceptance fixture](../tests/check_mpi_contact_broad_phase.cpp) records per rank and pose the actual search backend, stable IDs, wall and stage times, verified device bytes and kernel launches, host/device transfers and logical off-rank MPI payload. The timed CUDA interval includes launch and synchronization. MPI byte totals count replicated record payload and exclude self, collective metadata and transport overhead. On two ranks only rank 1 owns a slave. The check requires two search launches and verified device storage on that rank, and zero search launches, transfers and allocations on rank 0, which continues to participate in host MPI. The closed/open poses must download the count and two candidate records. The separated pose must download the count alone, after two kernels. CPU and CUDA candidate and active IDs and owned residuals must match exactly. The two ranks must report distinct CUDA UUIDs and route three residual contributions to remote owners in compression.
- The SM86 executable and native commands are staged and checksummed. The local CUDA attempt exited at discovery with `cudaErrorNoDevice, visible=0, required=1`, before any kernel. Run the script from the repository root for native two-rank CPU and one-GPU contact acceptance. On a host with two compatible devices visible to both ranks, append `--two-gpu` for the distinct-device check. [Local discovery log](../results/w39d4-contact-3ZhT2B/local-cuda.log) · [Host script](../results/w39d4-contact-3ZhT2B/run-host.sh) · [Checksums](../results/w39d4-contact-3ZhT2B/host-check.sha256)

  ```bash
  bash results/w39d4-contact-3ZhT2B/run-host.sh
  bash results/w39d4-contact-3ZhT2B/run-host.sh --two-gpu
  ```

- W39D4 remains unchecked for hardware deferral. Native contact checks and distinct two-device structural and thermal validation remain pending. Earlier one-GPU thermal and structural evidence stands.
- The supervisor verified all 12 contact manifest checksums and ran the staged script. The two-rank CPU and one-rank CUDA contact checks passed. The RTX 3060 used two candidate kernel launches and `428 bytes` of verified device buffers for the compressed case. Both stable candidate pairs and all nodal forces matched the CPU reference, with zero difference from serial assembly. A separate two-rank CUDA attempt exited at discovery on both ranks with `cudaSuccess, visible=1, required=2`. Projection, penalty integration and force routing used CPU and host MPI. [Contact one-GPU result](../results/w39d4-contact-3ZhT2B/host-contact-QO8dy6/one-rank-cuda.json) · [Two-rank CPU log](../results/w39d4-contact-3ZhT2B/host-contact-QO8dy6/two-rank-cpu.log) · [Contact two-device probe](../results/w39d4-contact-3ZhT2B/host-contact-6eWlzG/two-rank-cuda.log)
- W39D4 remains unchecked and deferred. The remaining hardware checks are the staged two-rank CUDA runs for structure, thermal diffusion and Tri3 candidate search with two distinct SM86 devices. [Single-GPU structural parity](../results/w39d4-yZr9YG/host-scaling-QBQ43i/single-gpu-parity.json) · [Thermal host rerun](../results/w39d4-thermal-LRsdZx/host-thermal-SdU5eM/one-rank-cuda.log)

### 2026-11-24 — W40D1 (fresh FreeCAD CPU package passed, native CUDA check staged)

- [Local binary packaging](../scripts/package_binary.sh) stages Linux x86-64 `MFEM-Solid-0.1.0-cpu` and `MFEM-Solid-0.1.0-cuda` module directories from the pinned MFEM 4.8.0 CPU and SM86 builds. The CUDA variant also carries the CPU runtime and keeps its CUDA and compiler libraries under `runtime/cuda/lib`. It uses the host NVIDIA driver. To install locally, place one variant in the FreeCAD user data directory under `Mod` and restart FreeCAD. To remove it, remove that module directory. The existing source archive path is separate. No package was published. [CPU package build](../results/w40d1-JnDW2i/package-cpu.log) · [CUDA package build](../results/w40d1-JnDW2i/package-cuda.log)
- [Packaged solver lookup](../addon/mfem_freecad/package_runtime.py) resolves automatic paths from the module location and checks the chosen binary's capability report. It distinguishes a missing CUDA runtime from a CUDA build with no visible SM86 device. Explicit executable overrides and checkout defaults keep their existing behavior. Both variants were copied outside the checkout and converged on CPU with identical displacement. The relocated executables resolved their runtime libraries without checkout paths or missing dependencies. The hybrid capability and explicit unsupported-CUDA regressions passed on both binaries. [Linkage](../results/w40d1-JnDW2i/linkage.log) · [Discovery check](../results/w40d1-JnDW2i/discovery-check.log) · [CPU regression](../results/w40d1-JnDW2i/hybrid-cpu.log) · [CUDA regression](../results/w40d1-JnDW2i/hybrid-cuda.log)
- FreeCAD 1.1.4 started with fresh user, system, data and cache paths. It discovered `MFEMWorkbench` and `FEM_SolverMFEM` from the relocated CPU package without a checkout Python path. The registered tension example ran through the solver panel and imported the 27-node, 48-element native result. It saved the document with automatic executable lookup. The full displacement field matched the packaged CLI result exactly. The sandbox launch could not initialize Qt's XCB platform. The isolated native-display retry passed. [GUI log](../results/w40d1-JnDW2i/gui-cpu-ty6rkH/gui.log) · [Saved example](../results/w40d1-JnDW2i/gui-cpu-ty6rkH/Example.FCStd)
- W40D1 remains unchecked for native CUDA GUI acceptance. The staged CUDA executable reports `cuda_compiled=true` and `cudaErrorNoDevice` with an empty visible architecture list in this tool environment. Run the same GUI example on a native desktop with a visible SM86 device. The macro requires a converged CUDA result imported in FreeCAD, completion at 100% and a saved FCStd. Run from the repository root. [CUDA capability report](../results/w40d1-JnDW2i/cuda-capabilities.json) · [GUI test](../tests/package_example.FCMacro) · [Package checksums](../results/w40d1-JnDW2i/package.sha256)

  ```bash
  out=results/w40d1-JnDW2i
  sha256sum -c "$out/package.sha256" &&
    bash "$out/run-gui.sh" "$out/packages/MFEM-Solid-0.1.0-cuda" cuda
  ```

### 2026-11-26 — W40D1 (native CUDA FreeCAD package passed)

- The supervisor verified every entry in the staged package checksum manifest and ran the CUDA package through the isolated native-display FreeCAD example on the RTX 3060 with driver 615.78.08. FreeCAD 1.1.4 discovered the relocated package, completed the CUDA solver panel run, imported the result and wrote the saved document and JSON result. [Device inventory](../results/w40d1-JnDW2i/supervisor-cuda-devices.log) · [GUI run log](../results/w40d1-JnDW2i/supervisor-cuda-gui.log) · [Saved example](../results/w40d1-JnDW2i/gui-cuda-9VD6hs/Example.FCStd) · [Solver result](../results/w40d1-JnDW2i/gui-cuda-9VD6hs/gui-result.json)
- W40D1 is accepted for the relocated CPU and CUDA package workflows and capability detection. W40D2, model preflight for stale selections and unsupported combinations, is next.

### 2026-11-26 — W40D2 (model preflight passed in FreeCAD)

- Added **Check model** to the solver panel. It validates the current settings through the same export path as **Solve**, then reports the analysis, mesh, backend, mesh counts and any named contact sets. Stale selections identify the selection label and internal name, CAD object and subelement. Unsupported combinations identify the pair or mesh and the supported configuration. Conflicting restraints identify both objects, the original mesh node ID and component. [Solver panel](../addon/mfem_freecad/gui.py) · [Exporter](../addon/mfem_freecad/bridge.py)
- FreeCAD 1.1.4 rejected `First.Face999` in both the **Moving interface** contact set and **Clamped edge side** native restraint. It identified **Contact at the seam** and **Structural volume mesh** when rejecting CUDA for the Tet4 surface-pair model. A conflicting displacement identified **Move foot**, **Hold foot** and mesh node 1, X. Both GUI buttons reported the same errors as the exporter. No rejected attempt started a process or created a run directory. Restoring valid selections and CPU reproduced the original job and listed both named contact sets. [Acceptance check](../tests/check_model_preflight.py) · [Headless log](../results/w40d2-Xn04Z9/headless.log) · [Isolated native GUI log](../results/w40d2-Xn04Z9/gui-DT4OFZ/gui.log)
- Existing CAD face loads, moved rigid support, named contact save/reopen and mixed Hex8/wedge/pyramid FreeCAD checks passed. W40D2 is accepted. W40D3 is next. [CAD loads](../results/w40d2-Xn04Z9/face-export.log) · [Rigid contact](../results/w40d2-Xn04Z9/contact-faces.log) · [Named contact](../results/w40d2-Xn04Z9/general-contact.log) · [Hybrid solids](../results/w40d2-Xn04Z9/hybrid.log)

  ```bash
  out=results/w40d2-Xn04Z9
  PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem PYTHONDONTWRITEBYTECODE=1 \
    python tests/check_model_preflight.py "$out/headless"
  bash "$out/run-gui.sh"
  ```

### 2026-11-26 — W40D3 (native cancellation, retry and stale-result checks passed)

- The FreeCAD solver panel guards each run against overlap and compares the completed result with the captured document, solver, analysis, mesh, node IDs and full exported job. It checks result schema, backend and mesh size before import. Cancellation or panel teardown discards pending output. The forced-stop timer applies only to the cancelled process. Import updates the JSON path and native last-accepted-result link together in a document transaction. Newly accepted links persist in saved documents. [Solver panel](../addon/mfem_freecad/gui.py)
- The isolated FreeCAD 1.1.4 check used the staged CPU solver. It rejected a cancelled run even though converged JSON already existed, rejected a failed launch and malformed JSON, and preserved the previous accepted result across those cases and a solver-settings edit. Retry imported a fresh result. A result from a closed document did not attach to a replacement with the same document and solver names. After save/reopen, the last accepted result was available. The teardown test captured and released its final gated output after destroying the panel, then verified that the accepted link had not advanced. [Acceptance fixture](../tests/check_solver_panel_lifecycle.py) · [Native GUI log](../results/w40d3-3toZ14/gui-ANjKYW/gui.log) · [Accepted document](../results/w40d3-3toZ14/gui-ANjKYW/Accepted.FCStd)
- The same native check passed the W40D2 preflight regression and verified that rejected increments do not advance accepted load. W40D3 is accepted. W40D4 is next. [Cancellation log](../results/w40d3-3toZ14/gui-ANjKYW/cancelled.log) · [Model edit log](../results/w40d3-3toZ14/gui-ANjKYW/edited.log) · [Document closure log](../results/w40d3-3toZ14/gui-ANjKYW/closed.log)

  ```bash
  bash results/w40d3-3toZ14/run-gui.sh
  ```

### 2026-11-26 — W40D4 (reopened CUDA probes, histories, animation and exports passed)

- The [MFEM result data panel](../addon/mfem_freecad/result_data.py) probes persisted nodal displacement and von Mises stress by mesh node ID. It shows the backend, forces and penetration, and exports nodal fields and saved histories to CSV. Newly imported native results embed solver history and accepted subincrement summaries. Dense subincrement displacement and reaction arrays remain in the solver JSON. The contact panel reads the persisted pair histories when available. Older saved models can use their external history and an unambiguous native result.
- Isolated FreeCAD 1.1.4 reopened the archived RTX 3060 tension and rigid-contact documents. All 27 nodal displacements and independently computed von Mises values in each case matched their original CUDA JSON within `1e-12` absolute or relative in mm and MPa. All 20 tension and 21 contact history rows matched exactly. The rigid-contact summary matched `107.44947236022551 N` and `0.0010744947236024306 mm` penetration. Each portable copy reopened with the external result path unavailable and produced byte-identical CSV exports. No CUDA solve was rerun. [Fixture and comparison](../tests/check_reopened_gpu_results.py) · [GUI log](../results/w40d4-l8Bhhs/gui-SlSS8B/gui.log) · [Tension CSV](../results/w40d4-l8Bhhs/gui-SlSS8B/tension/nodes.csv) · [Contact history CSV](../results/w40d4-l8Bhhs/gui-SlSS8B/contact/history.csv)
- The matching curved Tet10 setup also reopened after importing the archived W22D4 CUDA output. All 26 accepted subincrement summaries matched the CUDA data in CSV and the named contact panel reproduced the selected gap, pressure and nonzero slip within `1e-12` absolute or relative in their recorded units. [Accepted subincrements CSV](../results/w40d4-l8Bhhs/gui-SlSS8B/curved-contact/accepted-subincrements.csv) · [Portable contact result](../results/w40d4-l8Bhhs/gui-SlSS8B/curved-contact/Portable.FCStd)
- The native FEM animation test hit an exception on Close and a viewer teardown crash in this build. The MFEM panel animates the final displacement field on the native result mesh. The passing check observed two timer-driven frames, applied the positive and negative extrema and verified restoration to scale 1. The final isolated run exited 0. W40D4 is accepted. [Initial native failure](../results/w40d4-l8Bhhs/gui-TqXMXi/failure.txt) · [Parity checksums](../results/w40d4-l8Bhhs/parity.sha256)

  ```bash
  bash results/w40d4-l8Bhhs/run-gui.sh
  ```

### 2026-11-26 — W41D1 (CPU package lifecycle passed, stock native FEM deferred)

- The supported package profile is Arch Linux x86-64, FreeCAD `1.1.4-3` (revision 45040), system Python `3.14.8`, Qt/PySide `6.12.0`, XCB with software OpenGL, and the MFEM workbench using the Linux `0.1.0` CPU package. A fresh profile installed the archived W40D1 package, replaced it with the current add-on at the same local package version, reopened the original FCStd, and repeated the solve after moving the package outside the checkout and linking it into the profile. All three solves found the installed executable automatically. The update exposed a deferred viewport-fit crash during document teardown. With automatic result viewing off, the panel now leaves the viewport alone after import. The rebuilt update and move checks exited cleanly. [Install](../results/w41d1-LIzQ7a/profile-4EOCIN/install/gui.log) · [Update](../results/w41d1-LIzQ7a/profile-4EOCIN/update/gui.log) · [Move profile](../results/w41d1-LIzQ7a/profile-4EOCIN/move/profile.json) · [Initial viewport stack](../results/w41d1-LIzQ7a/profile-SKP8XW/update/gui.log)
- Backend, schema, units, status, mesh counts and reaction keys matched exactly. Reload rounded a prescribed `0.19999999999999996 mm` to `0.2 mm`. The updated and moved runs differed from the initial run by at most `1.180e-16 mm` in nodal displacement, `2.842e-14 N` in total support reaction and `3.553e-14 N` in nodal reactions. Contact force was identical. The checks used absolute bounds of `1e-12 mm` and `1e-9 N`, including for near-zero reactions. [Lifecycle fixture](../tests/check_package_lifecycle.FCMacro) · [Parity check](../tests/check_package_lifecycle_parity.py) · [Measured parity](../results/w41d1-LIzQ7a/profile-4EOCIN/parity.log)
- Native FEM registration remains blocked. With stock FreeCAD and no add-on in a second fresh profile, activating FEM reproduced `KeyError: 'float32'` in system VTK `9.7.1-1` with NumPy `2.5.4-1`. FreeCAD imports `femobjects.base_fempostextractors`, which imports `vtkCommonCore`. The VTK NumPy AOS override fails when it indexes the `float32` template in `_vtk_array_mixin.py:248`. The no-add-on control timed out at 10 seconds with status 124. The installed-profile FEM launch failed at the same point. Standalone Python imports VTK and exposes the `float32` template, so matching version strings alone do not qualify native FEM startup. Neither GUI control used the VTK mapper workaround. [No-add-on stack](../results/w41d1-LIzQ7a/native-blank-wjU3F0/gui.log) · [Installed stock FEM stack](../results/w41d1-LIzQ7a/profile-45B2Q0/install/gui.log) · [Standalone comparison](../results/w41d1-LIzQ7a/vtk-after-fem.log)
- W41D1 remains unchecked and is deferred in the dispatcher. The remaining acceptance is the native FEM submenu, active-analysis placement and solver edit check on a FreeCAD/VTK profile that activates stock FEM without the workaround. W41D2 is the next eligible dispatch. [Dispatcher deferral](../results/herdr-dispatch/deferred.json) · [Check hashes](../results/w41d1-LIzQ7a/checkpoint.sha256)

  ```bash
  bash results/w41d1-LIzQ7a/run-controls.sh
  ```

### 2026-11-26 — W41D2 (tuned multicore CPU benchmark passed, matched CUDA timings pending)

- The [complete-job benchmark](../tests/check_multicore_benchmark.py) runs the 10,368-Tet4 tension block, the W20D4 frictional contact cycle with 34 Tet4s and 67 accepted increments, and a five-frame thermal diffusion and thermoelastic case with 64 independent curved Tet10 cells from W32D4. On the Ryzen 5 8600G, the separate MFEM 4.8.0 CPU build used GCC 16.2.1, Release `-O3 -march=native` and OpenMP. Three trials each used 1, 2, 4 and 6 pinned physical-core workers. The fastest measured setting with at least two workers defines the multicore baseline. The one-worker settings remain in the report. Process wall time includes startup, preprocessing, solve and result output. The benchmark records both sampled solver RSS and the `wait4` launch-to-exit high-water mark, which can include the launcher footprint. [Build and CPU inventory](../results/w41d2-cSHb9H/cpu-profile.log) · [All CPU trials](../results/w41d2-cSHb9H/cpu-final/summary.json)

  | Complete CPU job | Workers | Median wall | Median sampled solver peak RSS | Median launch-to-exit RSS |
  | --- | ---: | ---: | ---: | ---: |
  | Structural | 2 | 875.97 ms | 25,768 KiB | 41,004 KiB |
  | Frictional contact | 6 | 5.827 ms | 9,800 KiB | 41,084 KiB |
  | Thermal and thermoelastic | 6 | 24.426 ms | 12,368 KiB | 41,084 KiB |

- Tet4 bulk residual and tangent use OpenMP and Krylov uses CPU control and OpenMP vector kernels. Friction search, projection, normal and Coulomb evaluation, scatter and history use CPU. In the thermal case, block residual and tangent, Krylov and energy use OpenMP sparse matvecs with host control. Geometry or matrix assembly, constraints and output use CPU. The observed CPU-time-to-wall ratios were `1.97`, `4.05` and `3.84` respectively. The one-worker structural run was slightly faster at `874.15 ms`, so structural showed no wall-time gain from this tuning. [CPU stage and error summary](../results/w41d2-cSHb9H/cpu-final-summary.txt)
- All CPU thread settings passed identical-job parity for displacement, force, stress, temperature, energy and accepted contact records where present. The largest structural displacement difference was `4.16e-17 mm`. Frictional outputs agreed exactly across the CPU thread settings. Thermal maximum differences were `7.96e-13 K`, `1.84e-14 mm` and `3.68e-16 J` in the energy-balance field. The exact friction case also matched the archived native CUDA output. The tiled thermal result matched the archived one-cell CUDA temperature and displacement within `2.84e-13 K` and `7.18e-15 mm` per cell. Those archives provide accuracy evidence. The matched complete-job timing run is still pending. [Archived CUDA parity](../results/w41d2-cSHb9H/archived-parity.log)
- W41D2 remains unchecked. The three explicit CUDA runs exited 2 before a solve. The solid executable reported no usable CUDA device or driver, and the thermal executable reported `cudaGetDeviceCount: cudaErrorNoDevice, visible devices=0`. The checksummed native command reruns the pinned CPU trials and then repeats the identical jobs on CUDA, verifies numerical parity and actual CUDA stages, and reports per-process sampled GPU memory and both wall times. The friction check requires positive device batch counts. Native results must include all three cases before closing W41D2. [CUDA capability report](../results/w41d2-cSHb9H/cuda-capabilities.json) · [Thermal discovery log](../results/w41d2-cSHb9H/local-thermal-cuda.log) · [Host manifest](../results/w41d2-cSHb9H/host-check.sha256)

  ```bash
  bash results/w41d2-cSHb9H/run-host.sh
  ```


#### 2026-11-26 — W41D2 native host closeout

- The checksummed host command exited 0. Rechecked all 13 manifest entries and compared each saved CUDA result against the tuned CPU reference. The Ryzen 5 8600G and RTX 3060 (driver `615.78.08`) ran all three complete jobs, with three trials per setting. Wall times are medians. Host RSS is the median sampled peak of the solver process. GPU memory is the sampled per-process framebuffer high-water mark, including CUDA allocations and runtime overhead. [CPU summary](../results/w41d2-cSHb9H/host-50OEsd/cpu/summary.json) · [CUDA summary](../results/w41d2-cSHb9H/host-50OEsd/cuda/summary.json) · [GPU inventory](../results/w41d2-cSHb9H/host-50OEsd/cuda/gpu-inventory.txt)

  | Complete job | Tuned CPU workers | CPU wall | CUDA wall | CPU/CUDA host RSS | CUDA memory |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | Structural | 4 | 873.40 ms | 532.49 ms | 25,928 / 475,216 KiB | 108 MiB |
  | Frictional contact | 6 | 5.781 ms | 304.03 ms | 9,664 / 461,436 KiB | 106 MiB |
  | Thermal and thermoelastic | 6 | 23.890 ms | 364.05 ms | 12,296 / 483,664 KiB | 120 MiB |

- Structural CUDA ran the bulk residual, tangent and Krylov vector work. Geometry, Newton and Krylov control, and output used CPU. The friction solve also executed 77 CUDA Coulomb residual batches and 36 tangent-sample batches per trial. Candidate search, projection, normal contact, anchor transport, force scatter, tangential differencing and history used CPU. Thermal ran 10 CUDA block residual evaluations and 219 block tangent actions per trial. Assembly, constraints and history used CPU. The thermal linear solve and energy used both CPU and CUDA. [CUDA run log](../results/w41d2-cSHb9H/host-50OEsd/cuda.log)
- All nine CUDA outputs met the configured parity tolerances. Maximum structural displacement difference was `4.86e-17 mm`. Frictional displacement differed by `1.73e-17 mm`, the maximum interface-force difference was `1.39e-17 N`, and slip and pressure matched exactly. Thermal differed by at most `5.06e-12 K`, `5.55e-14 mm`, `7.17e-12 N` in reactions and `2.98e-16 J` in energy balance. The structural job was 1.64× faster on CUDA than the tuned multicore baseline. The small friction and thermal jobs were 52.6× and 15.2× slower on CUDA, respectively. The comparison includes startup, host stages and output, and the timings apply to these fixtures on this host. Framebuffer polling can miss brief allocation peaks. W41D2 is accepted. W41D3 is next.

### 2026-11-26 — W41D3 (package control passed, independent user run blocked)

- The developer control copied the exact W41D1 CPU package into a clean FreeCAD user directory outside the checkout and verified all 35 files. The installed executable solved the supplied 27-node, 48-element rigid-contact example on CPU. The Z contact force was `107.44947236022759 N`, penetration was `0.0010744947236024274 mm`, and force imbalance was `9.11e-12 N` against `1e-8 N`. W41D1 already verified the packaged tension example through the GUI. These are clean-profile controls. No independent user's observations were available. [Package hashes](../results/w41d3-UdgvBA/package.sha256) · [Contact check](../results/w41d3-UdgvBA/contact-check.log) · [Prior GUI install control](../results/w41d1-LIzQ7a/profile-4EOCIN/install/gui.log)
- **Release blocker.** Stock FreeCAD 1.1.4-3 on this profile fails when entering native FEM with system VTK 9.7.1-1 and NumPy 2.5.4-1. The no-add-on clean-profile control hit `KeyError: 'float32'` in VTK NumPy AOS override registration and timed out with exit 124. An independent walkthrough needs a profile that can enter stock FEM without the workaround. [Native FEM control](../results/w41d1-LIzQ7a/native-blank-wjU3F0/gui.log)
- **Fresh-model blocker.** The headless FreeCAD control created the guide's 10 × 2 × 2 mm box and a first-order Gmsh mesh object. FreeCAD's own executable lookup returned `Gmsh binary not found. Please install Gmsh or set path to binary in FEM's Gmsh preferences page.` Neither a Netgen executable nor a Netgen Python module was present. The native user run needs a working tetrahedral mesher on its test profile. [Mesher control](../results/w41d3-UdgvBA/fresh-box-mesher-verified.log)
- **Guide and discoverability issue.** The existing guide directs users to a developer checkout and its launch macro. The portable package exposes the tension example in MFEM Solid and supplies the rigid-contact example as a JSON job. The [independent-run sheet](../results/w41d3-UdgvBA/independent-run.md) gives package-relative steps, expected results and evidence requirements. W41D3 remains unchecked until someone who did not build the add-on records the install, examples and fresh-model walkthrough on a compatible profile.

### 2026-11-26 — W41D4 (native failure repeated and remaining work ordered)

- Repeated stock FEM startup in a new native FreeCAD profile with no MFEM add-on and no VTK mapper workaround. FreeCAD `1.1.4-3` again raised `KeyError: 'float32'` while system VTK `9.7.1-1` registered NumPy AOS overrides at `_vtk_array_mixin.py:248`. The control timed out after 10 seconds and exited 124. The native FEM release blocker remains reproducible independently of MFEM. [Repeated native FEM log](../results/w41d1-LIzQ7a/native-blank-2Sczhs/gui.log)
- The mesher issue was a missing executable selection on the clean profile. Using the host's existing Gmsh `4.15.2` path in disposable FreeCAD preferences, the fresh 10 × 2 × 2 mm box produced 113 nodes and 275 Tet4s. The verified portable CPU package exported native face restraints, converged, held the prescribed 0 and 0.1 mm end displacements, and saved/reopened the exact displacement vectors. The loaded-end reaction was `40.2202523 N` and force imbalance was `1.02e-12 N`. This was a headless developer control. [Fresh model check](../tests/check_fresh_package_model.py) · [Result log](../results/w41d4-SdxRxO/fresh-box.log) · [Saved FreeCAD model](../results/w41d4-SdxRxO/fresh-box/FreshBox.FCStd)

Remaining work, in dependency order

1. Qualify a compatible stock FreeCAD/VTK profile under W41D1. Rerun the no-add-on startup and then the packaged native registration check. Require clean FEM activation, a single MFEM action in the native solver submenu, active-analysis insertion and a working solver edit dialog.
2. Update the package-relative install and fresh-model instructions for that profile. Include how to select an installed Gmsh executable in a fresh profile, where to find the packaged tension example, and how to run the supplied rigid-contact JSON. Check those instructions against the release candidate under W42D3.
3. Complete the W41D3 independent walkthrough against the same package and profile. Require a tester who did not build the add-on to record install, supplied examples, and a new native FEM model through solve and save/reopen. [Independent-run sheet](../results/w41d3-UdgvBA/independent-run.md)

W41D4 is accepted for the ordered split and repeated control. Native registration and independent-user acceptance remain deferred under W41D1 and W41D3. [Evidence checksums](../results/w41d4-SdxRxO/checkpoint.sha256)

### 2026-11-26 — W42D1 (frozen CPU and CUDA candidate suites passed)

- Frozen Linux x86-64 MFEM Solid `0.1.0` CPU and SM86 CUDA module directories from separate Release builds against pinned MFEM 4.8.0. The 82 packaged files verify against candidate manifest SHA-256 `26b129dc2a095c41521ddd12311fb3bd7d72f87f763906f7c3940e1ec90ec936`. The CPU runtime bundled with the CUDA variant matches the standalone CPU runtime byte for byte. The CUDA package resolves its configured libraries from its own tree and the host. The frozen source inputs, test scripts, fixtures and CPU results have separate manifests. [Candidate](../results/w42d1-9GorHv/candidate.sha256) · [Build provenance](../results/w42d1-9GorHv/build-provenance.log) · [Source inputs](../results/w42d1-9GorHv/source-input.sha256) · [Suite manifest](../results/w42d1-9GorHv/suite.sha256)
- All 19 CPU tests passed using the packaged executables. The [test registry](../results/w42d1-9GorHv/test-registry.md) records stable IDs and tolerances for analytic and manufactured solid cases, pressure and hybrid elements, independent contact and energy checks, adaptive restart, thermal and thermoelastic, consolidation, fracture, forming and fatigue. In the independent CalculiX 2.23 rerun, MFEM and CCX reported `99.977188 N` and `99.75064 N` on the shared body mesh, a `0.227114%` difference against 1%. MFEM force imbalance was `5.13e-8 N` against `1e-5 N`. The formulations differ in constitutive law and contact enforcement. [CPU status](../results/w42d1-9GorHv/run-cpu-4iVHi2/status.tsv) · [CalculiX comparison](../results/w42d1-9GorHv/run-cpu-4iVHi2/logs/CCX-CONTACT.log) · [CPU evidence hashes](../results/w42d1-9GorHv/cpu-evidence.sha256)
- The initial frozen CUDA suite ran on the host RTX 3060 (SM86, driver `615.78.08`). Eight CUDA IDs passed. Three shared multiphysics checks initially failed before solving because the runner staged CPU result JSON but omitted each test's source job JSON. After confirming those frozen checks pass with the missing inputs staged from the checksummed CPU run, the runner was fixed to stage both inputs and baselines, and its updated hash was added to the suite manifest. The complete CUDA suite then passed from a fresh directory: all 11 IDs returned zero, with actual CUDA stages and the required analytic/energy and CPU/CUDA parity assertions. The first run and targeted recovery remain preserved. [Initial status and logs](../results/w42d1-9GorHv/run-cuda-XJsBrW/status.tsv) · [Initial recovery status](../results/w42d1-9GorHv/run-cuda-XJsBrW/recovery-status.tsv) · [Re-frozen suite runner](../results/w42d1-9GorHv/run-suite.sh) · [Clean CUDA status and logs](../results/w42d1-9GorHv/run-cuda-rBpnGp/status.tsv) · [GPU inventory](../results/w42d1-9GorHv/run-cuda-rBpnGp/gpu-inventory.txt) · [CUDA evidence hashes](../results/w42d1-9GorHv/cuda-evidence.sha256)
- W42D1 is accepted. The stable IDs and tolerances are in the [test registry](../results/w42d1-9GorHv/test-registry.md). HIP, two-device MPI, native FEM startup and independent-user acceptance remain deferred. Native FEM startup and independent-user walkthrough remain open under W41D1 and W41D3.

  ```bash
  out=results/w42d1-9GorHv
  sha256sum -c --quiet "$out/cpu-evidence.sha256" &&
    bash "$out/run-suite.sh" cuda "$out/run-cpu-4iVHi2"
  ```

### 2026-11-26 — W42D2 (Linux x86-64 CPU and SM86 CUDA GUI and headless workflows passed)

- Verified the 82-file W42D1 candidate manifest and installed the exact Linux x86-64 CPU package in an isolated FreeCAD 1.1.4 profile. The copied package matched the frozen candidate byte for byte. Headless runs of the installed tension and rigid-contact jobs both converged with 27 nodes and 48 elements. Contact force was `107.44947236 N` with imbalance `9.11e-12 N` against `1e-8 N`. The native-display FreeCAD process found the installed MFEM workbench and ran the tension example with automatic solver lookup. It saved the result and reopened the accepted link, device, displacement and solver history. GUI and CLI displacement, nodal stress and reaction differences were zero at recorded precision. The runner exited 0. [Install profile](../results/w42d2-S8z2jk/cpu-all-9savYW/install.log) · [Native GUI log](../results/w42d2-S8z2jk/cpu-all-9savYW/gui.log) · [Parity and reopen](../results/w42d2-S8z2jk/cpu-all-9savYW/check.log) · [Saved document](../results/w42d2-S8z2jk/cpu-all-9savYW/Example.FCStd)
- The exact SM86 CUDA package copied byte for byte into its own clean profile and passed the same headless and native GUI workflow on the host RTX 3060 (driver `615.78.08`). Tension and rigid contact both converged on CUDA; contact force was `107.44947236 N` and imbalance `8.22e-12 N`. FreeCAD saved and reopened the accepted CUDA result with exact displacement, stress, reaction, contact force and solver-history parity against the CLI output. The developer shell's separate CUDA probe returned `cudaErrorNoDevice`; running the reviewed workflow in the host session provided the required device evidence. [CUDA install profile](../results/w42d2-S8z2jk/cuda-all-PC7Pc3/install.log) · [Device inventory](../results/w42d2-S8z2jk/cuda-all-PC7Pc3/devices.log) · [Native GUI log](../results/w42d2-S8z2jk/cuda-all-PC7Pc3/gui.log) · [Parity and reopen](../results/w42d2-S8z2jk/cuda-all-PC7Pc3/check.log) · [Saved document](../results/w42d2-S8z2jk/cuda-all-PC7Pc3/Example.FCStd)
- W42D2 is accepted for Linux x86-64 CPU and NVIDIA SM86 CUDA. The first isolated CPU GUI launch aborted when Qt could not initialize its `xcb` platform in the tool sandbox. The isolated native-display rerun passed. The initial CUDA probe in the developer shell likewise saw no device, while the host run passed. Both initial logs remain archived. HIP, two-device MPI, other OSes and non-SM86 CUDA devices remain unqualified; stock native FEM startup and independent-user acceptance remain open under W41D1 and W41D3. [Initial CPU GUI log](../results/w42d2-S8z2jk/cpu-all-5iHPzh/gui.log) · [Initial CUDA probe](../results/w42d2-S8z2jk/local-cuda.log) · [Workflow checksums](../results/w42d2-S8z2jk/workflow.sha256) · [Result and install archive](../results/w42d2-S8z2jk/evidence.sha256)

- Independent archive readback confirmed the CUDA solver log, accepted result link, displacement and history. The maximum CPU-to-CUDA displacement and force differences across the two installed CLI examples were `7.36e-16 mm` and `8.67e-13 N`. [Archive readback](../results/w42d2-S8z2jk/cuda-host-review.log) · [CUDA result hashes](../results/w42d2-S8z2jk/cuda-evidence.sha256)

  ```bash
  bash results/w42d2-S8z2jk/run-workflow.sh cuda all
  ```

### 2026-11-26 — W42D3 (frozen package documentation and migration verified)

- The [candidate capability matrix](CANDIDATE_CAPABILITIES.md) links all 19 CPU and 11 native SM86 CUDA passing test IDs and covers the 10 CPU and 18 CUDA positive capability flags. The audit verified seven candidate, suite, install and result manifests. Candidate manifest SHA-256 is `26b129dc2a095c41521ddd12311fb3bd7d72f87f763906f7c3940e1ec90ec936`. The matrix distinguishes packaged CLI procedures, qualified FreeCAD workflows, and host stages. The [user guide](USER_GUIDE.md) now uses the package-relative install, built-in tension example, headless rigid-plane example, and migration steps. [Audit log](../results/w42d3-t5l17M/docs-check.log)
- The frozen CPU package solved a fresh 10 × 2 × 2 mm model in headless FreeCAD 1.1.4 using Gmsh 4.15.2 in a disposable profile. The mesh had 114 nodes and 288 Tet4s. The prescribed ends, loaded-end reaction of `40.2227108 N`, force imbalance of `1.82e-12 N`, and exact saved/reopened displacement passed. Packaged CAD face and rigid-support export checks passed, including moved and rotated support geometry. Packaged model preflight identified stale faces, conflicting restraints and an unsupported device/contact combination. [Fresh model](../results/w42d3-t5l17M/fresh-box.log) · [Face loads](../results/w42d3-t5l17M/face_export.log) · [Rigid support](../results/w42d3-t5l17M/contact_faces.log) · [Preflight](../results/w42d3-t5l17M/preflight.log)
- The pre-package rigid-plane FCStd opened with its legacy native result and checkout executable override. After clearing the override, the packaged CPU solver reran the v1 model. Displacement and normal contact-force differences were `0 mm` and `0 N` against limits of `1e-12 mm` and `1e-9 N`. The migrated copy reopened with its accepted result link and exact embedded solver history. [Migration log](../results/w42d3-t5l17M/migration.log) · [Saved migration](../results/w42d3-t5l17M/Migrated.FCStd)
- W42D3 is accepted for the frozen Linux x86-64 CPU and SM86 CUDA candidate. Stock FEM startup and independent-user acceptance remain open under W41D1 and W41D3. HIP, two-device MPI and other OS/device combinations remain outside this package qualification. The next dependency is W42D4 final gate replay. [Documentation and evidence checksums](../results/w42d3-t5l17M/evidence.sha256)

  ```bash
  python3 results/w42d3-t5l17M/check-docs.py
  sha256sum -c --quiet results/w42d3-t5l17M/evidence.sha256
  ```

### 2026-11-26 — W42D4 (final Linux x86-64 CPU and SM86 CUDA replay passed)

- Verified all 82 files of the frozen MFEM Solid 0.1.0 Linux x86-64 candidate. Candidate manifest SHA-256 is `26b129dc2a095c41521ddd12311fb3bd7d72f87f763906f7c3940e1ec90ec936`. Replayed the W42D3 audit after the documentation fixes and verified its checksums. The exact package's qualified combinations remain CPU and single-GPU NVIDIA SM86 CUDA on Linux x86-64, with FreeCAD 1.1.4 in the MFEM Solid workbench and the individual CLI combinations and host stages listed in the [capability matrix](CANDIDATE_CAPABILITIES.md). [Candidate manifest](../results/w42d1-9GorHv/candidate.sha256) · [Final documentation replay](../results/w42d4-H1RFdx/docs.log)
- Fresh `bash results/w42d1-9GorHv/run-suite.sh cpu` replay passed all 19 cases. Independent CalculiX contact force was within `0.227114%` against a 1% limit. The adaptive curved Tet10 Coulomb case reproduced 26 accepted subincrements, with corrected energy remainder `7.18e-8 N mm` maximum per subincrement and `7.25e-8 N mm` accumulated against `5e-7` and `2e-6 N mm`. A fresh clean-profile `run-workflow.sh cpu headless` install passed tension and rigid contact, with contact force `107.44947236 N` and force imbalance `9.11e-12 N`. [CPU status](../results/w42d1-9GorHv/run-cpu-1Oqtbv/status.tsv) · [CPU energy log](../results/w42d1-9GorHv/run-cpu-1Oqtbv/logs/TET10-FRICTION-ENERGY.log) · [Installed headless check](../results/w42d2-S8z2jk/cpu-headless-c0cDd3/check.log)
- The developer shell's fresh CUDA probe returned `cudaErrorNoDevice` and its GUI launch could not initialize Qt `xcb`; both were environment limitations. The prescribed [native replay](../results/w42d4-H1RFdx/run-native.sh) was run in the available host session on an RTX 3060 (SM86, driver `615.78.08`). It passed the fresh 11-case CUDA suite and both CPU/CUDA installed-workflow replays. Tension and rigid contact solved in headless mode; the GUI example saved and reopened for both devices with result-field and history parity. All 11 CUDA statuses were zero. The native replay's evidence manifest verifies. [Device](../results/w42d4-H1RFdx/native-BnoxkK/devices.log) · [CUDA suite](../results/w42d4-H1RFdx/native-BnoxkK/suite-cuda.log) · [CPU GUI workflow](../results/w42d4-H1RFdx/native-BnoxkK/workflow-cpu-all.log) · [CUDA GUI workflow](../results/w42d4-H1RFdx/native-BnoxkK/workflow-cuda-all.log) · [Replay evidence hashes](../results/w42d4-H1RFdx/native-BnoxkK/evidence.sha256)
- **Roadmap gates.** Nonlinear structural Gate 1 was accepted for the W22D4 reference, and the packaged benchmark passed the current CPU replay with prior native CUDA parity. General structural Gate 2 was accepted for the bounded W35D4 reference matrix, including the native combined solid/shell/beam test. The frozen package reran forming/fatigue and fracture; the standalone mixed assembly, modal, stability and transient references retain their separate qualification. Broad engineering Gate 3 remains open. Stock FEM startup independently reproduces the system VTK NumPy `KeyError: 'float32'` under W41D1, the independent user acceptance under W41D3 remains pending, and distinct two-device structural/contact/thermal scaling under W39D4 and HIP qualification remain deferred. W41D2 measured single-device parity and memory against tuned multicore CPU, with a wall-time win for its structural case. The timed friction and thermal cases were faster on CPU. [Gate 1 reference](../results/w22d4-coulomb-tBeN4u/cuda-host-validation.log) · [Gate 2 reference](../results/w35d4-coupled-4yaA1V/cuda-host-validation.log) · [Stock FEM control](../results/w41d1-LIzQ7a/native-blank-2Sczhs/gui.log) · [Benchmark closeout](#2026-11-26--w41d2-native-host-closeout)
- W42D4 is accepted for the frozen Linux x86-64 CPU and single-GPU NVIDIA SM86 CUDA candidate. The candidate manifest SHA-256 remains `26b129dc2a095c41521ddd12311fb3bd7d72f87f763906f7c3940e1ec90ec936`. Roadmap Gates 1 and 2 retain acceptance for their bounded reference cases. Broad engineering Gate 3 remains open for stock FEM startup, independent-user acceptance, two-device scaling and HIP/other-platform qualification as detailed above. [Native runner](../results/w42d4-H1RFdx/run-native.sh) · [Replay checksums](../results/w42d4-H1RFdx/replay.sha256) · [Final native evidence](../results/w42d4-H1RFdx/native-BnoxkK/evidence.sha256)

  ```bash
  sha256sum -c --quiet results/w42d4-H1RFdx/replay.sha256
  bash results/w42d4-H1RFdx/run-native.sh
  ```

### 2026-11-26 — W43D1 (analysis selector and pre-launch checks passed)

- The MFEM Solver panel exposes **Analysis mode** with **Default** and **Nonlinear Tet10**. It reads and saves the existing document enumeration through the panel's normal settings path. Both **Check model** and **Solve** use the existing exporter guard. The error names the selected mesh and directs the user to select CPU and a Tet10 mesh or switch to Default. [Solver panel](../addon/mfem_freecad/gui.py)
- The FreeCAD 1.1.4 check used Qt widgets with the offscreen platform and native Tet4/Tet10 mesh objects. Both buttons rejected nonlinear Tet10 with CUDA and nonlinear mode on Tet4 before creating a process or run directory. CPU nonlinear Tet10 passed preflight and exported the same v2 job after FCStd save/reopen. Switching back restored the exact Default linear Tet10 job, and Default Tet4 continued to export a v1 CUDA job. These checks exercise UI and export without a GPU. The existing model-preflight GUI regression also passed. [Focused regression](../tests/check_nonlinear_mode_panel.py) · [Focused log](../results/w43d1-CFin6k/final/check.log) · [Saved document](../results/w43d1-CFin6k/final/AnalysisMode.FCStd) · [Preflight log](../results/w43d1-CFin6k/existing-preflight/check.log)
- W43D1 is accepted. The frozen W42 candidate checksums still verify. The next dependency is W43D2, the nonlinear increment controls. [Evidence checksums](../results/w43d1-CFin6k/evidence.sha256)

  ```bash
  run=$(mktemp -d "$PWD/results/w43d1-qt-XXXXXX")
  env -u QT_QPA_PLATFORMTHEME -u QT_IM_MODULE QT_QPA_PLATFORM=offscreen QT_STYLE_OVERRIDE=Fusion \
    XDG_DATA_HOME="$run/data" XDG_CONFIG_HOME="$run/config" XDG_CACHE_HOME="$run/cache" \
    PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem PYTHONDONTWRITEBYTECODE=1 \
    timeout 25s python3 tests/check_nonlinear_mode_panel.py "$run"
  ```

### 2026-11-26 — W43D2 (nonlinear increment controls and round trip passed)

- The MFEM Solver panel exposes adaptive stepping, minimum and maximum step fractions, growth factor, maximum cutbacks and accepted-subincrement history for Nonlinear Tet10. Bounds and growth are editable when adaptivity is enabled. Cutbacks and accepted history are available independently. Panel validation reports the required ranges before launch, and the exporter retains its existing validation. [Panel](../addon/mfem_freecad/gui.py)
- The offscreen Qt regression ran on FreeCAD 1.1.4. **Check model** and **Solve** rejected zero, reversed and above-one step fractions, subunit and overflowing growth, and negative, fractional or overflowing cutbacks. No rejected attempt created a process or run directory. The valid panel run wrote the expected `job.json` with fractions `1.23456789e-8` and `0.375`, growth `1.75`, four cutbacks and accepted history enabled. It used a no-op executable to exercise job creation. The reopened FCStd exported the exact same job. The regression also checked adaptive-off export, Default mode, W43D1 mode handling and the existing preflight cases. FreeCAD's existing FCStd `PropertyFloat` serialization uses 16 decimal places on this build, which limits precision for very small fractions after save/reopen. [Regression](../tests/check_nonlinear_controls_panel.py) · [Check log](../results/w43d2-QN5IiP/controls-CYOHDL/check.log) · [Exported job](../results/w43d2-QN5IiP/controls-CYOHDL/runs/run-6145cf9d910b/job.json) · [Saved document](../results/w43d2-QN5IiP/controls-CYOHDL/NonlinearControls.FCStd) · [Preflight log](../results/w43d2-QN5IiP/existing-preflight-mhwI0p/check.log)
- W43D2 is accepted. The frozen W42 candidate checksums still verify. W43D3 is the next dependency for the packaged nonlinear Tet10 solve and result round trip. [Evidence checksums](../results/w43d2-QN5IiP/evidence.sha256)

  ```bash
  run=$(mktemp -d "$PWD/results/w43d2-qt-XXXXXX")
  env -u QT_QPA_PLATFORMTHEME -u QT_IM_MODULE QT_QPA_PLATFORM=offscreen QT_STYLE_OVERRIDE=Fusion \
    XDG_DATA_HOME="$run/data" XDG_CONFIG_HOME="$run/config" XDG_CACHE_HOME="$run/cache" \
    PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem PYTHONDONTWRITEBYTECODE=1 \
    timeout 25s python3 tests/check_nonlinear_controls_panel.py "$run"
  ```

### 2026-11-26 — W43D3 (packaged nonlinear Tet10 panel, stress and CLI parity passed)

- Nonlinear Tet10 now returns element and nodal Cauchy stress using the neo-Hookean deformation gradient and the existing Tet10 sampling and reference-volume averaging. The native FreeCAD importer uses the resulting six-component arrays to populate the mechanical result. The linear stress, nonlinear affine/restart and curved friction/energy CPU regressions passed. CUDA stress recovery uses the same host calculation and was outside this CPU qualification. [Linear stress log](../results/w43d3-sA58EP/linear-stress.log) · [Restart log](../results/w43d3-sA58EP/nonlinear-restart.log) · [Contact energy log](../results/w43d3-sA58EP/contact-energy.log)
- Built a separate Linux x86-64 CPU development package with version `0.1.0` and MFEM `4.8.0`. Its file manifest SHA-256 is `1c2694d35389cd3efc95a335310ec0d11bc7c6e6bae9f6c477e01d2ff51c4989`. The disposable profile's installation matched the package and automatic executable lookup used its bundled CPU runtime. FreeCAD `1.1.4` and Gmsh `4.15.2` meshed a 4 × 2 × 2 mm CAD box into 2,433 nodes and 1,329 Tet10 elements. The installed Solver panel reached full load with two nominal increments and four accepted subincrements. [Package checksums](../results/w43d3-sA58EP/package.sha256) · [Exported job](../results/w43d3-sA58EP/qt-OCRCAm/runs/run-0ba7343c9700/job.json) · [Panel log](../results/w43d3-sA58EP/qt-OCRCAm/panel.log)
- Replaying that exact input through the installed CLI gave `0 mm` displacement and `0 N` per-DOF reaction differences against `1e-12 mm` and `1e-9 N`, with exact nominal and accepted subincrement histories. After FCStd reopen, the native stress and displacement each matched the solver output exactly against `1e-10 MPa` and `1e-12 mm`. The independent homogeneous stretch check gave `1.33e-11 MPa` maximum stress error against `1e-6 MPa` and a loaded-end reaction of `105.73746749 N` within `1e-6 N` of the analytical value. [Regression](../tests/check_packaged_nonlinear_tet10_gui.py) · [Report and tolerances](../results/w43d3-sA58EP/qt-OCRCAm/report.json) · [Saved model](../results/w43d3-sA58EP/qt-OCRCAm/NonlinearTet10.FCStd)
- W43D3 is accepted for the installed Qt Solver panel, its actual CPU process, and native FEM result objects. The panel test ran offscreen through the FreeCAD Python bindings. A separate FreeCAD main-window launch with the offscreen platform failed to create an OpenGL context and timed out with exit 124. The runner also supports a native display replay. The frozen W42 candidate checksums still verify. W43D4 remains the next dependency. [Main-window log](../results/w43d3-sA58EP/offscreen-lf9evM/check.log) · [Runner](../results/w43d3-sA58EP/run-gui.sh) · [Evidence checksums](../results/w43d3-sA58EP/evidence.sha256)

  ```bash
  sha256sum -c --quiet results/w43d3-sA58EP/package.sha256
  bash results/w43d3-sA58EP/run-gui.sh qt /home/meysam/Work/.tools/gmsh/bin/gmsh
  ```

### 2026-11-26 — W43D4 (packaged CPU and FCStd checks passed, SM86 replay pending)

- Added a focused installed Qt Solver panel regression for a CAD-derived linear Tet10 cylinder. The separate Linux x86-64 development package combines the current add-on with the byte-identical frozen W42 CPU and SM86 CUDA runtimes. The package manifest SHA-256 is `5b2cc84ab084c3c59a3db8330aa4d9b966026734b3419e11d615ff5c6f800bee`. The packaged CUDA executable SHA-256 is `c4f5de295111f5fea7407d4600edf2d0e0ebeb9220535292863e024ee97c0276`. The frozen W42 candidate still verifies. [Regression](../tests/check_packaged_tet10_cuda_gui.py) · [Package manifest](../results/w43d4-lzWZ4g/package.sha256)
- FreeCAD 1.1.4 and Gmsh 4.15.2 generated a curved model with 435 nodes and 188 Tet10 elements. Reopening the saved setup produced the same CPU job byte for byte. The packaged CPU panel solve used the assembled operator and converged in 236 iterations, with `4.48e-12 N` free residual and `1.16e-12 N` force imbalance. Imported displacement and all six nodal stress components matched exactly after reopening the solved FCStd, against limits of `1e-12 mm` and `1e-10 MPa`. [Setup](../results/w43d4-lzWZ4g/local-gGvpvB/LinearTet10Setup.FCStd) · [Saved CPU job](../results/w43d4-lzWZ4g/local-gGvpvB/cpu-runs/run-0f7931fd4f98/job.json) · [CPU report](../results/w43d4-lzWZ4g/replay-BeoCQ3/cpu-report.json) · [Solved CPU document](../results/w43d4-lzWZ4g/replay-BeoCQ3/LinearTet10-cpu.FCStd)
- The full check exited 2 after the CPU pass. The packaged SM86 executable reported `cudaErrorNoDevice` and no visible architectures. No CUDA solve or CUDA FCStd was produced. W43D4 remains unchecked. The host replay uses the checksummed setup and package and compares CPU and CUDA jobs with only the device selector changed. It requires SM86 and a genuine Tet10 CUDA matrix-free solve with positive stage times and linear iterations. CUDA must execute constraints, preconditioning, linear solve and equilibrium. Operator setup and stress postprocessing use CPU. Cross-backend limits are `1e-10 mm` displacement, `1e-7 MPa` nodal and element stress, and `1e-8 N` reactions, residual and balance. CUDA FCStd reopen must preserve the actual backend, stable IDs and native result fields. [Local blocker](../results/w43d4-lzWZ4g/replay-BeoCQ3/check.log) · [Capabilities](../results/w43d4-lzWZ4g/replay-BeoCQ3/cuda-capabilities.json) · [Host runner](../results/w43d4-lzWZ4g/run-host.sh) · [Replay checksums](../results/w43d4-lzWZ4g/evidence.sha256)

  ```bash
  bash results/w43d4-lzWZ4g/run-host.sh
  ```

### 2026-11-26 — W43D4 (packaged Tet10 CPU/SM86 GUI parity passed)

- Ran the checksum-guarded replay in the native host session on the NVIDIA RTX 3060, driver `615.78.08`, SM86. The installed FreeCAD `1.1.4` panel solved the same saved 435-node, 188-element Tet10 job through packaged CPU and CUDA. Both converged in 236 iterations. CUDA reported `cuda_matrix_free`; constraints, preconditioning, linear solve and equilibrium ran on CUDA, with positive timings, while operator setup and stress postprocessing ran on CPU. [Host check](../results/w43d4-lzWZ4g/host-8wuAkQ/check.log) · [CUDA report](../results/w43d4-lzWZ4g/host-8wuAkQ/cuda-report.json) · [Device inventory](../results/w43d4-lzWZ4g/host-8wuAkQ/device-inventory.log)
- CPU/CUDA maximum differences were `1.14e-16 mm` displacement, `2.53e-13 N` reaction and `3.08e-11 MPa` stress, within the recorded tolerances. Force balance was `1.21e-12 N`; free residual was `4.43e-12 N`. Reopened CUDA FCStd results preserved backend, IDs and native fields with zero displacement and stress error. The host evidence checksums and both frozen W42D4 replay/evidence manifests verify. [Parity report](../results/w43d4-lzWZ4g/host-8wuAkQ/parity.json) · [CUDA FCStd](../results/w43d4-lzWZ4g/host-8wuAkQ/LinearTet10-cuda.FCStd) · [Host evidence checksums](../results/w43d4-lzWZ4g/host-8wuAkQ/host-evidence.sha256)
- W43D4 is accepted. The normal dispatcher owns the next task.

### 2026-11-26 — W44D1 (two-region Hex8 export and mixed-family rejection passed)

- FreeCAD 1.1.4 exported two native Hex8 bricks sharing a face. The test checks all 12 sparse node IDs and row coordinates, the MFEM connectivity after native ordering conversion, the two CAD solid material assignments, and all 16 prescribed face DOFs against a hand-checked v2 JSON fixture. Materials are inserted in the opposite order to the mesh elements to verify assignment by solid. The 10 N native tip force exported as four axial loads of 2.5 N each, with zero maximum error against `1e-12 N`. Both Hex8/Tet4 and Hex8/Tet10 failed with the mesh label and object name. Returning to the two bricks reproduced the original export. [Regression](../tests/check_hex8_freecad_export.py) · [Checked fixture](../tests/fixtures/two_region_hex8_freecad_v2.json) · [Export and rejection log](../results/w44d1-tnKFmY/export.log) · [Exported job](../results/w44d1-tnKFmY/export/job.json)
- As a fixture control, the frozen CPU runtime solved the exported job with `7.00e-18 mm` maximum displacement error and `3.57e-15 N` reaction error against the two-modulus affine reference, within `1e-11 mm` and `1e-9 N`. The existing headless Hex8/Wedge6 and Hex8/Pyramid5 regression passed. W44D1 is accepted with no exporter changes. W44D2 remains the next dependency for installed CPU/CUDA solves and save/reopen. [Affine control](../results/w44d1-tnKFmY/affine.log) · [Hybrid regression](../results/w44d1-tnKFmY/hybrid.log) · [Evidence checksums](../results/w44d1-tnKFmY/evidence.sha256)

  ```bash
  run=$(mktemp -d "$PWD/results/w44d1-export-XXXXXX")
  XDG_DATA_HOME="$run/data" XDG_CONFIG_HOME="$run/config" XDG_CACHE_HOME="$run/cache" \
    PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem PYTHONDONTWRITEBYTECODE=1 \
    timeout 25s python3 tests/check_hex8_freecad_export.py "$run"
  ```

### 2026-11-26 — W44D2 (packaged Hex8 CPU and FCStd reopen passed, SM86 blocked)

- Added the installed-package Qt Solver panel regression using W44D1's two-region Hex8 model. The test assigns dense IDs before saving the setup because FreeCAD's FCStd mesh serializer can renumber sparse IDs. Both workers open the same setup and the CUDA worker requires the CPU and CUDA exports to match with only the device selector changed. The isolated CPU-only and SM86 installations use the same add-on and byte-identical frozen CPU runtime, with the existing W43D4 SM86 runtime in the CUDA variant. CPU package manifest SHA-256 is `3e2616b2a6fdee14ba7310a2ca69adae01813396bce09c900d1ef2884569f920`. CUDA package manifest SHA-256 is `5b2cc84ab084c3c59a3db8330aa4d9b966026734b3419e11d615ff5c6f800bee`. [Regression](../tests/check_packaged_hex8_gui.py) · [CPU package](../results/w44d2-bWI9sY/package.sha256) · [CUDA package](../results/w43d4-lzWZ4g/package.sha256)
- FreeCAD 1.1.4 ran the packaged CPU executable through its offscreen Qt panel and converged in two iterations. The setup replay exported the CPU job byte for byte. The analytic two-region displacement and support-reaction errors were `7.00e-18 mm` and `3.57e-15 N`, within `1e-11 mm` and `1e-9 N`. The reopened native result preserved all 12 IDs, both Hex8 connectivities and the CPU backend, with zero displacement error against `1e-12 mm`. [CPU report](../results/w44d2-bWI9sY/run-leWAwi/cpu/report.json) · [Saved setup](../results/w44d2-bWI9sY/run-leWAwi/cpu/Hex8Setup.FCStd) · [Solved CPU FCStd](../results/w44d2-bWI9sY/run-leWAwi/cpu/Hex8-cpu.FCStd)
- W44D2 stays unchecked. The exact replay exited 2 after the CPU pass. The installed CUDA solver has Hex8 compiled in, but returned `cudaErrorNoDevice` and no visible architectures. The remaining dependency is an RTX 3060/SM86 host replay. It must show the CUDA matrix-free operator and positive timings and iterations. Constraints, preconditioning, linear solve and equilibrium must run on CUDA, with setup and postprocessing on CPU. The limits are `1e-10 mm` displacement parity, `1e-8 N` reaction parity, balance and free residual, and `1e-12 mm` displacement after CUDA FCStd reopen. The runner archives the backend, result and checksum evidence. [Local replay](../results/w44d2-bWI9sY/local-replay.log) · [CUDA capabilities](../results/w44d2-bWI9sY/run-UAzr34/cuda/capabilities.json) · [Replay manifest](../results/w44d2-bWI9sY/replay.sha256)

  ```bash
  out=results/w44d2-bWI9sY
  sha256sum -c --quiet "$out/replay.sha256" &&
    bash "$out/run-host.sh" "$out/run-leWAwi/cpu/Hex8Setup.FCStd"
  ```

### 2026-11-26 — W44D2 (packaged Hex8 CPU/SM86 GUI parity passed)

- Ran the checksum-guarded replay on the RTX 3060 host, driver `615.78.08`, SM86, using the saved W44D1 two-region Hex8 model. The packaged FreeCAD `1.1.4` panel passed CPU and CUDA solves, native result import and FCStd save/reopen. CUDA reported the `cuda_matrix_free` operator, two linear iterations, and positive stage timings; constraints, preconditioning, linear solve and equilibrium executed on CUDA. [Host check](../results/w44d2-bWI9sY/run-TpAf0b/cuda/check.log) · [CUDA report](../results/w44d2-bWI9sY/run-TpAf0b/cuda/report.json) · [Device inventory](../results/w44d2-bWI9sY/run-TpAf0b/device-inventory.log)
- CUDA/CPU parity was `8.67e-18 mm` maximum displacement difference and `3.57e-15 N` maximum reaction difference. Force balance was `7.11e-16 N`; free residual was `1.93e-15 N`. Reopened native displacement error was zero. Host output, replay inputs, the W43D4 CUDA package and frozen W42D4 replay/evidence manifests all passed checksum verification. [Parity report](../results/w44d2-bWI9sY/run-TpAf0b/cuda/report.json) · [Solved CUDA FCStd](../results/w44d2-bWI9sY/run-TpAf0b/cuda/Hex8-cuda.FCStd) · [Host evidence checksums](../results/w44d2-bWI9sY/run-TpAf0b/host-evidence.sha256)
- W44D2 is accepted. The normal dispatcher owns the next task.

### 2026-11-26 — W44D3 (packaged hybrid CPU workflows and CUDA preflight passed)

- Extended the existing FreeCAD regression for four cases using standalone Wedge6 and Pyramid5 and the Hex8/Wedge6 and Hex8/Pyramid5 meshes. FreeCAD 1.1.4 used offscreen Qt with a byte-verified installation of the W43D4 CPU/SM86 package. Each case exported the checked v2 geometry, node IDs, material assignments, face restraints and 10 N surface load, solved through automatic packaged CPU lookup, and imported a native result with matching node IDs and connectivity. Maximum analytical displacement and reaction errors across the four cases were `1.21e-16 mm` and `2.34e-14 N` against `1e-11 mm` and `1e-9 N`. The pyramid cases exercise in-memory meshes. [Regression](../tests/check_hybrid_freecad.py) · [Packaged results](../results/w44d3-xO4VbK/final.log) · [Package checksums](../results/w43d4-lzWZ4g/package.sha256)
- With the CUDA executable installed, both **Check model** and **Solve** rejected CUDA for all four cases before creating a solver process or run directory. Each diagnostic named the mesh and read “require the assembled CPU backend. Select CPU in Compute device.” No GPU execution is required for this rejection check. The legacy headless mixed cases passed as well. W44D3 is accepted. W44D4 remains the next dependency. [Example diagnostic](../results/w44d3-xO4VbK/final/hex8-pyramid5/cuda-rejection.log) · [Headless regression](../results/w44d3-xO4VbK/headless-final.log) · [Evidence checksums](../results/w44d3-xO4VbK/evidence.sha256)

  ```bash
  base="$PWD/results/w44d3-xO4VbK/installed"
  run=$(mktemp -d "$PWD/results/w44d3-qt-XXXXXX")
  env -u QT_QPA_PLATFORMTHEME -u QT_IM_MODULE -u LD_LIBRARY_PATH -u MFEM_DEVICE -u MFEM_MEMORY \
    QT_QPA_PLATFORM=offscreen QT_STYLE_OVERRIDE=Fusion \
    XDG_DATA_HOME="$base/data" XDG_CONFIG_HOME="$run/config" XDG_CACHE_HOME="$run/cache" \
    PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem PYTHONDONTWRITEBYTECODE=1 \
    timeout 60s python3 tests/check_hybrid_freecad.py --package "$base/data/FreeCAD/v1-1/Mod/MFEM-Solid" "$run/cases"
  ```

### 2026-11-27 — W44D4 (mesh-specific Hex20 and Hex27 preflight passed)

- The development bridge identifies the selected mesh and the exact unsupported hex order. It directs FreeCAD users to first-order Hex8 and gives Hex27 users the v2 JSON CLI option. FreeCAD 1.1.4 offscreen Qt tests covered a native Hex20 volume and a selectable Hex27 connectivity stand-in because this FreeCAD version cannot construct a native Hex27 volume. Direct export, **Check model** and **Solve** reported the expected diagnostic before process or run-directory creation. Selecting the valid Hex8 mesh passed CPU and CUDA preflight and reproduced the expected job for each device. This check did not launch CUDA. [Regression](../tests/check_freecad_hex_order_preflight.py) · [Passing diagnostics](../results/w44d4-KelcE5/qt/check.log)
- The frozen CPU CLI passed manufactured Hex27 and Hex8 convergence. The existing Hex8 export and general model preflight regressions passed. The [capability matrix](CANDIDATE_CAPABILITIES.md) links the new development check while retaining the frozen solver scope. The W42D3 documentation audit passed against the updated links. The prior matrix captured in the evidence directory matches its historical digest. W44D4 is accepted. W45D1 remains the next dependency. [CLI check](../results/w44d4-KelcE5/cli.log) · [Documentation audit](../results/w44d4-KelcE5/docs-audit.log) · [Evidence checksums](../results/w44d4-KelcE5/evidence.sha256)

  ```bash
  run=$(mktemp -d "$PWD/results/w44d4-qt-XXXXXX")
  env -u QT_QPA_PLATFORMTHEME -u QT_IM_MODULE QT_QPA_PLATFORM=offscreen QT_STYLE_OVERRIDE=Fusion \
    XDG_DATA_HOME="$run/data" XDG_CONFIG_HOME="$run/config" XDG_CACHE_HOME="$run/cache" \
    PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem PYTHONDONTWRITEBYTECODE=1 \
    timeout 30s python3 tests/check_freecad_hex_order_preflight.py "$run"
  ```

### 2026-11-27 — W45D1 (packaged setup and export passed, native workbench replay pending)

- The Tet4 CPU bridge now emits validated Coulomb coefficients in the v1 named-pair job. The previous exporter guard only allowed the already-supported CPU solver path to receive frictionless pairs. The existing general-contact round-trip check passed with both Coulomb and frictionless export. The setup test uses a separate development package with the frozen W42 CPU runtime and the W42D2 isolated profile installation layout. The development package manifest SHA-256 is `c03813aa932c4480a08ab0778dba42edf528c0c478b9130e88f2161917694334`. [Package manifest](../results/w45d1-1ejGYQ/package.sha256) · [General-contact regression](../results/w45d1-1ejGYQ/regression.log)
- FreeCAD 1.1.4 headless package API check passed. The independent fixture verifies `Slider.Face2` and `Support.Face1`, stable surface and pair IDs, the two exterior face rows, the `mm_N_MPa` contract, `2300 N/mm³` normal penalty, search distance `0.06 mm` entered as `0.006 cm`, dimensionless coefficient `0.42`, and `815 MPa/mm` tangential stiffness. FCStd reopen reproduced the exact CPU job. [Regression](../tests/check_packaged_contact_setup.py) · [Checked fixture](../tests/fixtures/packaged_tet4_contact_setup_v1.json) · [Saved setup](../results/w45d1-1ejGYQ/headless-REJ8QX/Tet4ContactSetup.FCStd) · [Exported job](../results/w45d1-1ejGYQ/headless-REJ8QX/job.json)
- W45D1 stays unchecked. The installed native FreeCAD launch exited 134 before the macro because Qt could not initialize `xcb`. Connections to the existing X11 and Wayland sockets both returned `Operation not permitted` in the sandbox. The next dependency is the checksummed native replay on a display-enabled host. It must activate the installed MFEM workbench, create the sets and pair through its registered commands using real selections and scripted name dialogs, and pass the same save/reopen and fixture checks. No contact solve was run in this setup task. [Native launch log](../results/w45d1-1ejGYQ/native-MmiSKu/check.log) · [Display probe](../results/w45d1-1ejGYQ/display-probe.log) · [Replay checksums](../results/w45d1-1ejGYQ/replay.sha256)

  ```bash
  out=results/w45d1-1ejGYQ
  sha256sum -c --quiet "$out/replay.sha256" &&
    bash "$out/run-setup.sh" native
  ```

### 2026-11-27 — W45D1 (installed native contact setup passed)

- Replayed `run-setup.sh native` from the connected FreeCAD host session, retaining the checksummed disposable profile. FreeCAD `1.1.4` activated the installed MFEM workbench; its registered contact commands created the named surfaces and Coulomb pair from actual GUI selections. Save/reopen preserved the face references and pair properties, and the exported v1 CPU job matched the independent fixture. [Native command log](../results/w45d1-1ejGYQ/native-lDe4Pg/check.log) · [Saved FCStd](../results/w45d1-1ejGYQ/native-lDe4Pg/Tet4ContactSetup.FCStd) · [Exported job](../results/w45d1-1ejGYQ/native-lDe4Pg/job.json) · [Native evidence checksums](../results/w45d1-1ejGYQ/native-lDe4Pg/evidence.sha256)
- The native run, staged package, and replay inputs all passed checksum verification. The W42D4 replay and native evidence manifests still verify. W45D1 is accepted; the normal dispatcher owns the next task.

### 2026-11-27 — W45D2 (packaged CPU Coulomb panel passed, native workbench replay pending)

- The v1 bridge now exports the existing `LoadSchedule` property as `load_steps` so the normal Tet4 panel process can run closure, forward slip and reversal. Empty schedules preserve the previous export. The regression opens the native W45D1 setup and prescribes rigid motion with its three load factors `0.5, 0.99, 0.5`. The setup uses `0.1 mm` search padding to include the `0.0688 mm` maximum penetration. Both **Check model** and **Solve** retain the model-specific CUDA named-pair rejection before process or run-directory creation. The W45D1 package setup and nonlinear panel-controls regressions passed. [Regression](../tests/check_packaged_freecad_contact_gui.py) · [CUDA rejection](../results/w45d2-z9rO1E/qt-qIcv9K/cuda-rejection.log)
- The isolated FreeCAD 1.1.4 offscreen Qt panel ran the installed CPU executable. The case accepted all three increments. Tangential force changed from `−0.086 N` to `+0.0125 N` and accumulated slip from `0.01825625` to `0.03631719 mm`. Analytical force and slip errors were `9.67e-17 N` and `6.94e-18 mm` against `1e-10 N` and `1e-12 mm`. Maximum force-balance error was `6.41e-16 N`. CLI replay of the same job matched exactly apart from wall time. The solved FCStd reopened with its accepted object link, JSON path and exact embedded history, and zero native displacement error against `1e-12 mm`. [Report](../results/w45d2-z9rO1E/qt-qIcv9K/report.json) · [Solved FCStd](../results/w45d2-z9rO1E/qt-qIcv9K/Tet4CoulombSolved.FCStd) · [CPU evidence](../results/w45d2-z9rO1E/qt-qIcv9K/evidence.sha256)
- W45D2 stays unchecked. The exact native FreeCAD replay exited 134 before the macro when Qt could not initialize `xcb`. The remaining dependency is the checksummed display-enabled host replay, which opens **Solve / settings** through the installed workbench's registered `MFEM_Run` command and runs the same assertions. The development CPU package uses the unchanged W45D1 runtime. Its manifest SHA-256 is `a0c66477e4a52223aaae3ad81b1e347017ad38230f426e04fc5c5cc1debffe9e`. [Native launch log](../results/w45d2-z9rO1E/native-qDEouv/check.log) · [Package checksums](../results/w45d2-z9rO1E/package.sha256) · [Replay checksums](../results/w45d2-z9rO1E/replay.sha256)

  ```bash
  out=results/w45d2-z9rO1E
  sha256sum -c --quiet "$out/replay.sha256" &&
    bash "$out/run-contact.sh" native
  ```

### 2026-11-27 — W45D2 (installed native Tet4 Coulomb workflow passed)

- Replayed the checksummed native workflow from the connected FreeCAD host session. FreeCAD `1.1.4` opened the isolated package profile and ran the installed workbench's registered **MFEM_Run** command. The three accepted load factors produced tangential forces `−0.086 N` then `+0.0125 N` with accumulated slip `0.01825625` then `0.03631719 mm`; analytical slip error was `6.94e-18 mm` and force-balance error `6.41e-16 N`. The exported CPU CLI result matched the panel result exactly apart from wall time. Save/reopen retained the result link, JSON path, accepted history and native displacement with zero error. [Native command log](../results/w45d2-z9rO1E/native-11Az0L/check.log) · [Report](../results/w45d2-z9rO1E/native-11Az0L/report.json) · [Solved FCStd](../results/w45d2-z9rO1E/native-11Az0L/Tet4CoulombSolved.FCStd)
- The installed panel rejected the CUDA named-pair request before process launch and identified the supported CPU Tet4/nonlinear CPU Tet10 choices. The native output, replay inputs and package checksums passed; W42D4 replay and native evidence manifests still verify. W45D2 is accepted. The normal dispatcher owns the next task. [CUDA rejection](../results/w45d2-z9rO1E/native-11Az0L/cuda-rejection.log) · [Native evidence checksums](../results/w45d2-z9rO1E/native-11Az0L/evidence.sha256)

### 2026-11-27 — W45D3 (packaged curved Tet10 panel and restart checks passed, native replay pending)

- Extended the existing two-material curved Tri6 named Coulomb gate for an isolated CPU package. Its runtime is byte-identical to the W43D3 CPU package, with the current add-on. The development package manifest SHA-256 is `e248690ee1f81dd14c27541576523e90e58815d6086636896f22725b6d6315c2`. FreeCAD 1.1.4 used automatic packaged CPU lookup through the offscreen Qt Solver panel. Both **Check model** and **Solve** blocked CUDA nonlinear Tet10 and directed the user to CPU or Default analysis. They also rejected legacy contact and asked for named surface sets and an explicit pair. Neither rejection created a process or run directory. [Regression](../tests/check_tet10_freecad_adaptive_contact.py) · [Preflight log](../results/w45d3-lPJpXE/qt-FWsnkj/preflight.log) · [Package manifest](../results/w45d3-lPJpXE/package.sha256)
- The reconstructed gate reached load factor `0.75` with all 13 increments and 26 accepted subincrements. The same job matched the packaged CLI result exactly apart from wall time. Accepted histories also matched the archived fixture run after normalizing pair IDs. Tangential force reversed from `−2.39482 N` to `+0.462745 N`, and accumulated slip was preserved during opening and reached `0.03096059 mm`. Maximum force-balance and free-residual errors were `4.77e-9 N` against `1e-7 N`. FCStd reopen preserved the accepted result link, exact embedded history and all 26 accepted summaries. Native displacement and Cauchy stress errors were zero against `1e-12 mm` and `1e-10 MPa`. The contact result panel reproduced the selected gap, pressure, slip and forces. [Report](../results/w45d3-lPJpXE/qt-FWsnkj/report.json) · [Saved result](../results/w45d3-lPJpXE/qt-FWsnkj/curved-tet10-adaptive-solved.FCStd)
- The packaged CLI variants used the exported geometry and pair. The controlled cutback recovered seven rejected attempts and verified the committed displacement and friction state survived the exhausted trial. The forward-sliding restart variant used one accepted trace row per increment and inserted a hold before reversal. It stopped at increment 5 with 25 anchors, then matched the uninterrupted result apart from wall time and reproduced the final checkpoint byte for byte. [Cutback log](../results/w45d3-lPJpXE/qt-FWsnkj/cutback/recovered.log) · [Restart log](../results/w45d3-lPJpXE/qt-FWsnkj/restart/resumed.log)
- W45D3 stays unchecked. The exact native FreeCAD replay exited 134 before the macro because Qt could not initialize `xcb`. The next dependency is the checksum-guarded display-enabled replay, which must open the Solver panel using the installed workbench's registered `MFEM_Run` command and pass the same assertions. [Native launch log](../results/w45d3-lPJpXE/native-urIhmK/check.log) · [Replay checksums](../results/w45d3-lPJpXE/replay.sha256)

  ```bash
  out=results/w45d3-lPJpXE
  sha256sum -c --quiet "$out/replay.sha256" &&
    bash "$out/run-contact.sh" native
  ```

### 2026-11-27 — W45D3 (installed native nonlinear Tet10 contact passed)

- Replayed the checksummed isolated-profile workflow in native FreeCAD `1.1.4` through the installed workbench's registered **MFEM_Run** command. The curved named Coulomb case reached load factor `0.75`; all 13 increments and 26 accepted subincrements matched both CLI replays. Tangential force reversed from `−2.39482 N` to `+0.462745 N`; final accumulated slip was `0.03096059 mm`. The controlled cutback recovered seven rejected attempts, and restart from increment 5 reproduced the uninterrupted result. Reopened FCStd preserved results/history with zero displacement and stress error. [Native command log](../results/w45d3-lPJpXE/native-IQ2lTQ/check.log) · [Report](../results/w45d3-lPJpXE/native-IQ2lTQ/report.json) · [Solved FCStd](../results/w45d3-lPJpXE/native-IQ2lTQ/curved-tet10-adaptive-solved.FCStd)
- Legacy contact and CUDA nonlinear Tet10 both failed preflight with specific corrections before launching a process. Maximum force balance and free residual were `4.77e-9 N`, within the `1e-7 N` limits. The native run, replay inputs and package checksums passed; W42D4 replay and native evidence manifests still verify. W45D3 is accepted. The normal dispatcher owns the next task. [Preflight diagnostics](../results/w45d3-lPJpXE/native-IQ2lTQ/preflight.log) · [Native evidence checksums](../results/w45d3-lPJpXE/native-IQ2lTQ/evidence.sha256)

### 2026-11-27 — W45D4 (candidate frozen, CPU replay passed, native replay pending)

- Froze the W43–W45 source, tests and reference inputs in a separate directory. Built and installed 82 package files for Linux x86-64 CPU and NVIDIA SM86 CUDA against pinned MFEM 4.8.0. The package version remains `0.1.0`; the W45D4 manifest SHA-256 is `c39fc462640fc4e4dceb15cb135af7e664fe0515bd75106cc3e08ac13401ecb3`. The CPU runtime is byte-identical across package variants. CUDA toolkit/compiler libraries resolved from the package in the linkage check. The frozen W42 candidate and prior native evidence still verify. [Candidate manifest](../results/w45d4-nOTGzi/candidate.sha256) · [Source manifest](../results/w45d4-nOTGzi/source.sha256) · [Build provenance](../results/w45d4-nOTGzi/build-provenance.log)
- On the exact candidate, `scripts/test.sh cpu` passed in a disposable checkout, all 19 CPU suite IDs returned zero, and all ten CPU-side installed workflow checks passed. The latter cover nonlinear controls and stress, linear Tet10 and Hex8 CPU solves and FCStd reopen, hybrid CPU and higher-order preflight, and Tet4 and curved Tet10 named Coulomb setup, solve and persistence. GUI-side controls used offscreen Qt and setup API checks used headless FreeCAD. The legacy runner required the installed FreeCAD Python module paths; its initial missing-module attempt and the passing rerun are archived. [Legacy CPU check](../results/w45d4-nOTGzi/legacy-cpu-final.log) · [CPU status](../results/w45d4-nOTGzi/run-cpu-z1dovo/status.tsv) · [Installed workflow status](../results/w45d4-nOTGzi/workflows-cpu-w0yIdl/status.tsv) · [CPU workflow artifacts](../results/w45d4-nOTGzi/cpu-workflow-evidence.sha256)
- W45D4 stays unchecked. The candidate's CUDA legacy, 11-case and installed-workflow runners stopped at discovery with `cudaErrorNoDevice` and no visible SM86 device. The native FreeCAD runner exited 134 before its macro when Qt could not initialize `xcb`. The checksummed host replay requires an SM86 device and a native display. It runs `scripts/test.sh cuda`, compares all 11 CUDA case statuses against the W42 registry, replays linear Tet10 and Hex8 CUDA panel parity, and runs the four native CPU workbench cases. It archives fresh evidence separately. [CUDA suite probe](../results/w45d4-nOTGzi/suite-cuda-final.log) · [CUDA workflow probe](../results/w45d4-nOTGzi/workflows-cuda.log) · [Native GUI log](../results/w45d4-nOTGzi/workflows-native-xhyOT5/gui.log) · [Host runner](../results/w45d4-nOTGzi/run-host.sh)
- The package, install records, support matrix and replay manifests verify. W41D1 stock FEM startup, W41D3 independent-user acceptance, W39D2/W39D4 distinct two-device scaling and W38D1–W38D4 HIP qualification remain open. The dispatcher deferral file is byte-identical and Roadmap Gate 3 remains open. [Support matrix](../results/w45d4-nOTGzi/support-matrix.md) · [Matrix checksum](../results/w45d4-nOTGzi/support-matrix.sha256) · [Install records](../results/w45d4-nOTGzi/install-records.sha256) · [Replay manifest](../results/w45d4-nOTGzi/replay.sha256)

  ```bash
  bash results/w45d4-nOTGzi/run-host.sh
  ```

### 2026-11-27 — W45D4 (candidate and full native SM86 replay passed)

- The first full host replay passed all CUDA suites and workflows and three of four native workbench cases. W43D3 completed its nonlinear solve, CLI comparison and saved results, then its test cleanup called `panel.form.close()` after `Gui.Control.closeDialog()` had already destroyed the form. Fixed the test teardown to close the Qt form only in headless mode; preserved the initial failure and status evidence under `host-eCP37N/`. The candidate CPU/CUDA package manifest and runtime are unchanged. Updated the source/replay manifests to include the corrected snapshot test. [Cleanup fix](../tests/check_packaged_nonlinear_tet10_gui.py) · [Initial failure log](../results/w45d4-nOTGzi/workflows-native-BUANPr/W43D3/failure.txt) · [Updated source manifest](../results/w45d4-nOTGzi/source.sha256)
- Replayed the full host runner from the connected display-enabled FreeCAD session on the RTX 3060, driver `615.78.08`, SM86. Legacy `scripts/test.sh` passed on CPU and CUDA; all 19 CPU and 11 CUDA suite statuses passed, with CUDA statuses matching the W42 registry. Both installed CUDA workflows passed, and all four native CPU workbench cases W43D3/W45D1/W45D2/W45D3 passed. [Host status](../results/w45d4-nOTGzi/host-T1UcPM/status.tsv) · [CUDA suite statuses](../results/w45d4-nOTGzi/run-cuda-ORxAdn/status.tsv) · [Native workflow statuses](../results/w45d4-nOTGzi/workflows-native-8GrFb2/native-status.tsv) · [Host evidence checksums](../results/w45d4-nOTGzi/host-T1UcPM/evidence.sha256)
- The host, candidate, source, replay, install-record and support-matrix checksums all verify. W42D4 replay and native evidence checksums still verify. W41D1/W41D3, W39D2/W39D4 and W38D1–W38D4 remain deferred with their existing reasons; Roadmap Gate 3 remains open. W45D4 is accepted for the frozen Linux x86-64 CPU and single-GPU SM86 candidate. The normal dispatcher owns the next task. [Candidate manifest](../results/w45d4-nOTGzi/candidate.sha256) · [Support matrix](../results/w45d4-nOTGzi/support-matrix.md) · [Deferred state](../results/herdr-dispatch/deferred.json)
