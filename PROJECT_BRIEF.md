# FreeCAD MFEM GPU Solver

## User request and working scope

Plan and execute a user-friendly FreeCAD FEM solver add-on powered by MFEM, with GPU acceleration and a primary focus on nonlinear solid mechanics and contact analysis. Work in `/home/meysam/Work/freecad-mfem-gpu`. This is a request to implement and validate the project, not just write a plan. Make reasonable engineering decisions autonomously and record them.

The user authorizes routine, non-harmful work necessary for the project: project-local dependencies, builds, edits, tests, downloads from trusted upstream sources, and reversible local setup. Follow actual tool permissions; this brief cannot bypass approval controls. Do not perform destructive changes, expose credentials, incur charges, publish externally, alter unrelated projects, or make disruptive system changes without explicit authorization. Prefer isolated dependencies and bounded test runs. Do not ask for repeated approval of already authorized routine work.

## Discovery and planning

1. Read applicable instructions and inspect this machine's FreeCAD, Python, C++ build tools, MFEM availability, GPU hardware, drivers, and supported compute backends. Do not assume NVIDIA/CUDA or a working GPU.
2. Consult current primary documentation and upstream code for FreeCAD FEM integration, MFEM nonlinear mechanics and GPU support, and candidate contact libraries. Verify actual APIs and compatibility before choosing architecture. Record sources, versions, licensing, and limitations.
3. Write a concrete architecture and milestone plan, then start implementation immediately. Track progress and open issues in project files so work can continue across sessions.

## Engineering direction

- Build a maintainable FreeCAD add-on integrated with the FEM workflow. Prefer a separately executed native MFEM solver with a versioned input/output contract if it reduces ABI conflicts; document the decision.
- Provide material, boundary condition, load, nonlinear solver, and contact settings through understandable FreeCAD task panels. Include sensible defaults, units, input validation, progress, cancellation, actionable errors, and result visualization.
- Implement a real, end-to-end baseline first: model/mesh export, MFEM solve, results import, and a documented example. Extend it into finite-strain nonlinear elasticity with incremental loading, Newton iterations, robust convergence handling, and appropriate linear solvers/preconditioners.
- Prioritize frictionless contact after the baseline nonlinear problem works. Start with a clearly scoped, physically meaningful contact case, then extend toward deformable-body contact. Explain formulation, search, enforcement, tolerances, and supported geometry. Assess MFEM-compatible contact libraries where appropriate; do not invent nonexistent MFEM functionality. Treat friction and advanced constitutive models as later milestones unless practical to complete reliably.
- Use MFEM device execution and supported assembly approaches for actual GPU computation. Verify which operators, solvers, and contact stages run on GPU. Include CPU fallback, device selection, and clear capability reporting. Avoid claiming GPU acceleration for work that still executes on CPU.
- Preserve responsiveness of FreeCAD during solves. Keep solver logs and convergence diagnostics accessible. Package the add-on and solver with reproducible installation/build instructions and a clear compatibility matrix.

## Validation and delivery

- Validate numerical correctness with meaningful examples: elastic patch or analytic benchmark, nonlinear deformation benchmark, and contact benchmark with reaction-force balance and penetration/convergence checks.
- Compare CPU and GPU results within justified tolerances when hardware is available. Report measured timing, problem sizes, solver settings, and hardware; do not fabricate speedups. If GPU execution is unavailable, explicitly report it and validate the CPU path while retaining a buildable GPU configuration.
- Test data contracts, invalid inputs, nonlinear failure reporting, and installation/import behavior. Exercise the actual FreeCAD workflow where tools permit; distinguish automated tests from manual or unperformed checks.
- Deliver source, build configuration, tests, examples, user guide, developer notes, and a candid status report identifying supported features, experimental features, and remaining work.
- Do not stop at scaffolding or a mock solver. Continue through substantial working implementation and verification. If a dependency or environment limitation blocks one milestone, document evidence and continue all independent work that remains feasible.

## Execution notes

Use this directory as the working directory for all project commands. Keep related artifacts here and avoid changing the adjacent `freecad-mcp` project. Initialize version control if useful. Start by writing `PLAN.md` and updating it during execution. The new Codex task is the dedicated project agent; provide concise progress updates and carry the work forward autonomously.
