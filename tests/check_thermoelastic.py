# SPDX-License-Identifier: MIT
"""Check the monolithic Tet10 thermoelastic history and optional native CUDA parity."""

import copy
import json
from pathlib import Path
import subprocess
import sys

YOUNG, POISSON = 1200., 0.25
ALPHA, CAPACITY, REFERENCE = 2.1e-4, 0.002, 300.
DT, VOLUME = 0.25, 1 / 6
STRESS, HEAT = 6., 0.036
SCHEDULE = [(-1., 0.), (-0.5, 1.), (0.5, 0.), (0., -0.3), (0., 0.)]
STATE_TOL = (1e-10, 1e-8)  # mm and K
ENERGY_TOL = 1e-11  # J


def jobs():
    source = Path(__file__).with_name("fixtures") / "curved_tet10_v2.json"
    job = json.loads(source.read_text())
    job["nodes"][7][2] = 0.
    job["material"] = dict(young_modulus=YOUNG, poisson_ratio=POISSON)
    # Uniform uniaxial stress gives x-traction on faces (1,2,3) and (0,3,2).
    # The projected area is 1/2 mm² and each midside gets a third of that.
    job["loads"] = [dict(node=i, component=0, value=sign * STRESS / 6)
                    for sign, midsides in ((1, (7, 9, 8)), (-1, (6, 9, 5))) for i in midsides]
    job["thermoelastic"] = dict(time_step_s=DT, reference_K=REFERENCE, coefficient_per_K=ALPHA,
                                conductivity_W_per_mm_K=0.001, capacity_J_per_mm3_K=CAPACITY,
                                steps=[dict(mechanical_factor=a, heat_factor=b) for a, b in SCHEDULE],
                                heat_loads_W=[dict(node=i, value=HEAT * VOLUME * (-0.05 if i < 4 else 0.2))
                                              for i in range(10)])
    diffusion = copy.deepcopy(job)
    diffusion["nodes"][7][2] = -0.125
    diffusion["thermoelastic"]["heat_loads_W"] = [dict(node=1, value=HEAT * VOLUME)]
    return {"homogeneous": job, "curved-diffusion": diffusion}


def run(exe, backend, out, name):
    job_path = out / f"{name}.job.json"
    target = out / f"{name}.{backend}.json"
    proc = subprocess.run([exe, backend, job_path, target], capture_output=True, text=True, timeout=60)
    if proc.returncode:
        raise RuntimeError(f"{name} {backend} exited {proc.returncode}\n{proc.stderr}")
    result = json.loads(target.read_text())
    stages = result["stage_backend"]
    assert result["backend"] == backend
    assert stages["block_residual"] == stages["block_tangent"] == backend
    assert stages["assembly_constraints"] == stages["history_output"] == "cpu"
    assert stages["linear_solve"] == stages["energy"] == ("cpu+cuda" if backend == "cuda" else "cpu")
    assert result["tangent_actions"] > 0 and result["residual_evaluations"] == 2 * len(SCHEDULE)
    assert len(result["frames"]) == len(SCHEDULE)
    assert all(abs(frame["availability_balance_J"]) < ENERGY_TOL and frame["iterations"] > 0
               for frame in result["frames"])
    return result


def elastic_energy(axial, transverse):
    shear = YOUNG / (2 * (1 + POISSON))
    lame = YOUNG * POISSON / ((1 + POISSON) * (1 - 2 * POISSON))
    return 1e-3 * VOLUME * (0.5 * lame * (axial + 2 * transverse)**2 +
                             shear * (axial**2 + 2 * transverse**2))


def compare_homogeneous(job, result):
    old_stress = theta = old_axial = old_transverse = 0.
    peak_u = peak_t = peak_energy = 0.
    effective_c = CAPACITY + 1e-3 * REFERENCE * 3 * YOUNG * ALPHA**2 / (1 - 2 * POISSON)
    for i, (frame, (force, heat)) in enumerate(zip(result["frames"], SCHEDULE, strict=True), 1):
        sigma, q = STRESS * force, HEAT * heat
        dtheta = (q * DT - 1e-3 * REFERENCE * ALPHA * (sigma - old_stress)) / effective_c
        theta += dtheta
        axial = sigma / YOUNG + ALPHA * theta
        trans = -POISSON * sigma / YOUNG + ALPHA * theta
        peak_u = max(peak_u, *(abs(a - scale * coordinate)
                    for actual, point in zip(frame["displacement_mm"], job["nodes"], strict=True)
                    for a, scale, coordinate in zip(actual, (axial, trans, trans), point, strict=True)))
        peak_t = max(peak_t, *(abs(t - (REFERENCE + theta)) for t in frame["temperature_K"]))
        assert frame["time_s"] == i * DT
        energy = dict(elastic_availability_J=elastic_energy(axial, trans),
                      thermal_availability_J=CAPACITY * VOLUME * theta**2 / (2 * REFERENCE),
                      conductive_loss_J=0.,
                      backward_euler_loss_J=elastic_energy(axial - old_axial, trans - old_transverse)
                      + CAPACITY * VOLUME * dtheta**2 / (2 * REFERENCE),
                      mechanical_work_J=1e-3 * VOLUME * sigma * (axial - old_axial),
                      heat_availability_input_J=VOLUME * q * theta * DT / REFERENCE)
        peak_energy = max(peak_energy, *(abs(frame[field] - value) for field, value in energy.items()))
        old_stress, old_axial, old_transverse = sigma, axial, trans
    assert result["frames"][0]["temperature_K"][0] - REFERENCE > 0.1  # Adiabatic compression.
    assert peak_u < STATE_TOL[0] and peak_t < STATE_TOL[1] and peak_energy < ENERGY_TOL
    return peak_u, peak_t, peak_energy


def compare_cuda(native, reference):
    assert native["node_ids"] == reference["node_ids"]
    peak_u = peak_t = peak_energy = peak_reaction = 0.
    for a, b in zip(native["frames"], reference["frames"], strict=True):
        assert a["time_s"] == b["time_s"]
        peak_u = max(peak_u, *(abs(x - y)
                     for p, q in zip(a["displacement_mm"], b["displacement_mm"], strict=True)
                     for x, y in zip(p, q, strict=True)))
        peak_t = max(peak_t, *(abs(x - y) for x, y in zip(a["temperature_K"], b["temperature_K"], strict=True)))
        peak_energy = max(peak_energy, *(abs(a[k] - b[k]) for k in b if k.endswith("_J")))
        for rxn_a, rxn_b in zip(a["reactions"], b["reactions"], strict=True):
            assert (rxn_a["node"], rxn_a["component"]) == (rxn_b["node"], rxn_b["component"])
            peak_reaction = max(peak_reaction, abs(rxn_a["value"] - rxn_b["value"]))
    assert peak_u < STATE_TOL[0] and peak_t < STATE_TOL[1] and peak_energy < ENERGY_TOL
    assert peak_reaction < 1e-8
    return peak_u, peak_t, peak_energy, peak_reaction


def main(exe, backend, out):
    print(f"Coupled thermoelastic backend {backend}", flush=True)
    for name, job in jobs().items():
        if backend == "cpu":
            (out / f"{name}.job.json").write_text(json.dumps(job, indent=2) + "\n")
        result = run(exe, backend, out, name)
        if name == "homogeneous":
            u, t, e = compare_homogeneous(job, result)
            print(f"{name} analytical max errors {u:.3g} mm, {t:.3g} K, {e:.3g} J")
        else:
            max_loss = max(frame["conductive_loss_J"] for frame in result["frames"])
            assert max_loss > 1e-7
            max_balance = max(abs(frame["availability_balance_J"]) for frame in result["frames"])
            print(f"{name} max conduction loss {max_loss:.3g} J, balance {max_balance:.3g} J")
        if backend == "cuda":
            reference = json.loads((out / f"{name}.cpu.json").read_text())
            u, t, e, r = compare_cuda(result, reference)
            print(f"{name} CPU/CUDA max differences {u:.3g} mm, {t:.3g} K, {e:.3g} J, {r:.3g} N")
        print(f"Stage backends {result['stage_backend']}, tangent actions {result['tangent_actions']}, "
              f"residual evaluations {result['residual_evaluations']}")
    print(f"PASS {backend} coupled thermoelastic histories and energy")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), sys.argv[2], Path(sys.argv[3]).resolve())
