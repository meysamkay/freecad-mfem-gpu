# SPDX-License-Identifier: MIT
"""Check sequential CPU Tet10 thermal expansion on the FreeCAD convection slab."""

import json
from pathlib import Path
import subprocess
import sys

from check_tet10_cli import run

YOUNG = 1000.
POISSON = 0.3
REFERENCE = 293.15
COEFFICIENT = 1.2e-5


def mechanical_job(thermal):
    # Reverse the mechanical rows to exercise transfer by ID.
    count = len(thermal["node_ids"])
    nodes = thermal["nodes_mm"][::-1]
    return dict(
        schema_version=2, units="mm_N_MPa", device="cpu", nodes=nodes,
        node_ids=thermal["node_ids"][::-1],
        elements=[dict(type="tet10", region=7, nodes=[count - 1 - i for i in row])
                  for row in thermal["tet10"]],
        material=dict(young_modulus=YOUNG, poisson_ratio=POISSON),
        dirichlet=[dict(node=i, component=d, value=0.)
                   for i, (x, y, z) in enumerate(nodes)
                   for d, fixed in enumerate((x in (0., 1.), y == 0., z == 0.)) if fixed],
        thermal_expansion=dict(temperature_result="uniform.thermal.result.json",
                               reference_temperature_K=REFERENCE, coefficient_per_K=COEFFICIENT),
    )


def field_error(rows, reference):
    return max(abs(value - exact)
               for row, ref in zip(rows, reference, strict=True)
               for value, exact in zip(row, ref, strict=True))


def main(thermal_exe, solid_exe, out):
    thermal = json.loads((out / "first_reopen/thermal.job.json").read_text())
    job = mechanical_job(thermal)
    hot = REFERENCE + 100
    thermal_path = out / "uniform.thermal.job.json"
    thermal_result = out / "uniform.thermal.result.json"
    thermal_path.write_text(json.dumps(dict(thermal, prescribed_K=hot, ambient_K=hot)))
    subprocess.run([thermal_exe, thermal_path, thermal_result], check=True, timeout=30)

    result = run(solid_exe, out, "constrained-bar", job)
    assert result["operator_backend"] == "cpu_assembled"
    assert result["applied_force_N"] == [0., 0., 0.]
    transfer = result["thermal_expansion"]
    assert transfer["frame"] == 1 and transfer["time_s"] == 0.
    thermal_error = max(abs(t - hot) for t in transfer["temperature_K"])
    assert thermal_error < 1e-8
    strain = COEFFICIENT * (hot - REFERENCE)
    exact_displacement = [(0., (1 + POISSON) * strain * y, (1 + POISSON) * strain * z)
                          for _, y, z in job["nodes"]]
    displacement_error = field_error(result["displacement"], exact_displacement)
    assert displacement_error < 1e-10
    stresses = result["nodal_cauchy_stress_MPa"] + result["element_cauchy_stress_MPa"]
    axial = -YOUNG * strain
    stress_error = field_error(stresses, [(axial, 0., 0., 0., 0., 0.)] * len(stresses))
    assert stress_error < 1e-8
    support = [sum(r["value"] for r in result["reactions"]
                   if r["component"] == 0 and job["nodes"][r["node"]][0] == x) for x in (0., 1.)]
    reaction_error = max(abs(support[0] + axial), abs(support[1] - axial))
    assert reaction_error < 1e-8 and max(map(abs, result["support_reaction_N"])) < 1e-8

    # Pin all DOFs for the nonuniform frame. With zero total strain, stress
    # is locally hydrostatic. The Tet10 consistent mean has corner weights
    # -1/20 and midside weights 1/5 on the affine slab mesh.
    transient = out / "transient/thermal.result.json"
    history = json.loads(transient.read_text())
    job["thermal_expansion"].update(temperature_result="transient/thermal.result.json", frame=1)
    job["dirichlet"] = [dict(node=i, component=d, value=0.) for i in range(len(job["nodes"])) for d in range(3)]
    result = run(solid_exe, out, "transient-frame", job)
    assert result["node_ids"] == job["node_ids"]
    transfer = result["thermal_expansion"]
    assert transfer["frame"] == 1 and transfer["time_s"] == 1.
    temperatures = history["frames"][0]["temperature_K"][::-1]
    assert transfer["temperature_K"] == temperatures and max(temperatures) - min(temperatures) > 20.
    direct = [-YOUNG / (1 - 2 * POISSON) * COEFFICIENT * (t - REFERENCE) for t in temperatures]
    expected = [(s, s, s, 0., 0., 0.) for s in direct]
    nodal_error = field_error(result["nodal_cauchy_stress_MPa"], expected)
    means = [sum(direct[i] * (-0.05 if j < 4 else 0.2) for j, i in enumerate(element["nodes"]))
             for element in job["elements"]]
    mean_error = field_error(result["element_cauchy_stress_MPa"],
                             [(s, s, s, 0., 0., 0.) for s in means])
    assert max(nodal_error, mean_error) < 1e-8

    mismatch_nodes = [p[:] for p in job["nodes"]]
    mismatch_nodes[0][0] += 0.01
    run(solid_exe, out, "different-coordinates", dict(job, nodes=mismatch_nodes),
        "same node IDs and coordinates")
    run(solid_exe, out, "different-node-id", dict(job, node_ids=[99, *job["node_ids"][1:]]),
        "same node IDs and coordinates")
    run(solid_exe, out, "invalid-frame", dict(job, thermal_expansion=dict(job["thermal_expansion"], frame=21)),
        "1-based accepted frame index")
    run(solid_exe, out, "unsupported-backend", dict(job, device="cuda"), "requires a linear Tet10 CPU job")
    print(f"Constrained bar: thermal error {thermal_error:.3g} K, displacement error {displacement_error:.3g} mm, "
          f"stress error {stress_error:.3g} MPa, axial end reactions {support[0]:.9g}, {support[1]:.9g} N "
          f"(max error {reaction_error:.3g} N).")
    print(f"Nonuniform transient frame: nodal/element mean stress errors {nodal_error:.3g}/{mean_error:.3g} MPa; "
          "reversed IDs mapped exactly.")
    print("PASS sequential thermal expansion, constrained bar and transfer guards")


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
