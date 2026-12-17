"""Check CPU nonlinear Tet10 equilibrium and restart against affine blocks."""

from copy import deepcopy
import json
from math import dist, log
from pathlib import Path
import sys

from check_checkpoint_identity import run, write
from check_surface_contact_restart import interrupt, read


POINTS = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [.5, 0, 0], [0, .5, 0],
          [0, 0, .5], [.5, .5, 0], [.5, 0, .5], [0, .5, .5]]
REGIONS = [(7, 1600, .25, 1.18, .012), (11, 900, .28, 1.27, -.008)]


def piola(stretch, young, poisson):
    mu = young / (2 * (1 + poisson))
    lam = 2 * mu * poisson / (1 - 2 * poisson)
    return mu * stretch + (lam * log(stretch) - mu) / stretch


def solve_stretch(target, young, poisson):
    lo, hi = .75, 1.5
    for _ in range(60):
        mid = (lo + hi) / 2
        if piola(mid, young, poisson) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def make_job():
    job = dict(schema_version=2, units="mm_N_MPa", analysis="nonlinear_neo_hookean", device="cpu",
               nodes=[], elements=[], region_materials=[], loads=[], dirichlet=[])
    for body, (region, young, poisson, stretch, shift) in enumerate(REGIONS):
        first = len(job["nodes"])
        job["nodes"].extend([x, y + 3 * body, z] for x, y, z in POINTS)
        job["elements"].append(dict(type="tet10", nodes=list(range(first, first + 10)), region=region))
        job["region_materials"].append(dict(region=region, model="neo_hookean", young_modulus=young,
                                            poisson_ratio=poisson))
        for i, (x, _, _) in enumerate(POINTS):
            for component in (0, 1, 2) if x == 0 else (1, 2):
                job["dirichlet"].append(dict(node=first + i, component=component,
                                             value=shift if component == 0 else 0))
        # For constant Piola stress, integrate the quadratic test gradients
        # over the reference tet. Only the 12 and 13 edges have nonzero free x loads.
        force = piola(stretch, young, poisson) / 6
        job["loads"].extend(dict(node=first + i, component=0, value=force) for i in (7, 8))
    job["load_steps"] = [dict(increments=n, curve=[[0, a], [1, b]])
                         for a, b, n in [(0, .25, 1), (.25, 1, 1), (1, 1, 64), (1, -.2, 4)]]
    job["solver"] = dict(relative_tolerance=1e-11, absolute_tolerance=1e-10, max_cutbacks=3,
                         adaptive=dict(min_increment=.005, max_increment=.6, growth_factor=2))
    return job


def compare_reference(result):
    assert result["status"] == "converged" and result["analysis"] == "nonlinear_neo_hookean"
    assert result["device"] == "cpu" and result["element_regions"] == [7, 11]
    ends = [row for row in result["history"] if "support_reaction_N" in row]
    assert result["accepted_increments"] == len(ends) == 70
    assert [row["step"] for row in ends] == list(range(1, 71))
    assert [ends[i]["load_factor"] for i in (0, 1, 65, 69)] == [.25, 1, 1, -.2]
    nominal = sum(piola(stretch, young, poisson) / 3 for _, young, poisson, stretch, _ in REGIONS)
    balance = max(max(dist(row["support_reaction_N"], (-nominal * row["load_factor"], 0, 0)),
                      dist(row["applied_force_N"], (nominal * row["load_factor"], 0, 0))) for row in ends)
    factor = result["load_factor"]
    displacement_error = 0.0
    for body, (_, young, poisson, target, shift) in enumerate(REGIONS):
        stretch = solve_stretch(factor * piola(target, young, poisson), young, poisson)
        for i, (x, _, _) in enumerate(POINTS):
            expected = (factor * shift + x * (stretch - 1), 0, 0)
            displacement_error = max(displacement_error, dist(result["displacement"][10 * body + i], expected))
        reaction = sum(row["value"] for row in result["reactions"]
                       if row["component"] == 0 and row["node"] // 10 == body)
        balance = max(balance, abs(reaction + factor * piola(target, young, poisson) / 3))
    assert balance < 1e-7 and displacement_error < 1e-9, (balance, displacement_error)
    return balance, displacement_error


def main(executable, directory):
    directory.mkdir(parents=True, exist_ok=True)
    job = make_job()
    source = write(directory / "two-region.job.json", job)
    result, snapshot = directory / "reference.json", directory / "reference.chk.json"
    stdout = run(executable, directory, "reference", [source, result, "--checkpoint", snapshot])
    events = [json.loads(line) for line in stdout.splitlines() if line.startswith("{")]
    assert any(event["event"] == "adaptive_subincrement" and event["step_fraction"] < 1 for event in events)
    reference = read(result)
    balance, error = compare_reference(reference)

    # A requested GMRES cap must remain a real limit. The CLI result and
    # the rejection event shown in Job Control should explain the failure.
    limited = deepcopy(job)
    limited["solver"].update(max_linear=1, max_cutbacks=0)
    limited_source = write(directory / "limited.job.json", limited)
    limited_result = directory / "limited.json"
    stdout = run(executable, directory, "limited", [limited_source, limited_result],
                 "Tet10 GMRES correction failed")
    rejection = next(row for line in stdout.splitlines() if line.startswith("{")
                     if (row := json.loads(line)).get("event") == "increment_rejected")
    assert rejection["reason"] == "linear_solve" and rejection["accepted_load_factor"] == 0
    assert rejection["message"] == read(limited_result)["error"]
    assert "linear iterations 1," in rejection["message"] and "relative residual" in rejection["message"]

    stopped, stopped_result = directory / "stopped.chk.json", directory / "stopped.json"
    partial = interrupt(executable, source, stopped_result, stopped, directory, "stopped", "increment_accepted")
    assert 2 <= partial["accepted_increments"] < 70
    saved = stopped.read_bytes()
    preflight = json.loads(run(executable, directory, "preflight", ["--check-restart", source, stopped]))
    assert preflight["status"] == "compatible" and preflight["checkpoint_id"] == partial["checkpoint_id"]
    resumed, resumed_state = directory / "resumed.json", directory / "resumed.chk.json"
    run(executable, directory, "resumed", [source, resumed, "--restart", stopped, "--checkpoint", resumed_state])
    replay = read(resumed)
    for output in (reference, replay):
        del output["wall_seconds"]
    assert replay == reference and resumed_state.read_bytes() == snapshot.read_bytes()
    assert stopped.read_bytes() == saved
    changed = deepcopy(job)
    changed["region_materials"][1]["young_modulus"] += 1
    changed_source = write(directory / "changed.job.json", changed)
    run(executable, directory, "changed", ["--check-restart", changed_source, stopped],
        "Checkpoint model hash does not match")
    changed = deepcopy(partial)
    changed["displacement"][0] += .1
    wrong = write(directory / "wrong-prescription.chk.json", changed)
    run(executable, directory, "wrong-prescription", ["--check-restart", source, wrong],
        "Checkpoint displacement does not satisfy prescribed DOFs")

    cutback = deepcopy(job)
    cutback["solver"].update(max_newton=3, max_cutbacks=8)
    cutback_source = write(directory / "cutback.job.json", cutback)
    recovered = directory / "recovered.json"
    cutback_stdout = run(executable, directory, "recovered", [cutback_source, recovered])
    events = [json.loads(line) for line in cutback_stdout.splitlines() if line.startswith("{")]
    rejected = [event for event in events if event["event"] == "increment_rejected"]
    for event in rejected:
        assert event["accepted_increments"] == event["step"] - 1
    assert rejected and any(event["step"] == 2 and event["accepted_load_factor"] == .25 for event in rejected)
    compare_reference(read(recovered))

    cutback["solver"]["max_cutbacks"] = 0
    exhausted_source = write(directory / "exhausted.job.json", cutback)
    prior = directory / "exhausted.chk.json"
    run(executable, directory, "exhausted", [exhausted_source, directory / "exhausted.json", "--checkpoint", prior],
        "Tet10 Newton iteration limit reached")
    assert read(prior)["accepted_increments"] == 1 and read(prior)["load_factor"] == .25

    # A pressure on the x=0 face and self-weight are integrated in the
    # reference geometry, then scaled along with all other applied loads.
    distributed = deepcopy(job)
    distributed.update(loads=[], body_acceleration_mm_per_s2=[0, 0, -10000],
                       boundary_faces=[dict(type="tri6", nodes=[0, 3, 2, 6, 9, 5], tag=5)],
                       surface_loads=[dict(tag=5, pressure_MPa=4.0)],
                       load_steps=[dict(increments=2, curve=[[0, 0], [1, .5]])])
    for material in distributed["region_materials"]:
        material["density_kg_per_m3"] = 3000
    source = write(directory / "distributed.job.json", distributed)
    output = directory / "distributed.json"
    run(executable, directory, "distributed", [source, output])
    response = read(output)
    assert dist(response["body_force_N"], [0, 0, -5e-6]) < 1e-14
    assert dist(response["surface_force_N"], [1, 0, 0]) < 1e-12
    assert dist(response["support_reaction_N"], [-1, 0, 5e-6]) < 1e-8

    for key, value, message in [
        ("contact", {}, "nonlinear_neo_hookean does not support contact"),
        ("body_acceleration_mm_per_s2", [0, 0, 1], "body acceleration requires density_kg_per_m3"),
        ("surface_loads", [dict(tag=99, pressure_MPa=1)], "unknown boundary face tag 99"),
    ]:
        variant = write(directory / f"unsupported-{key}.job.json", dict(job, **{key: value}))
        run(executable, directory, f"unsupported-{key}", [variant, directory / f"unsupported-{key}.json"], message)
    capabilities = json.loads(run(executable, directory, "capabilities", ["--capabilities"]))
    if not capabilities["cuda_compiled"]:
        variant = write(directory / "unsupported-device.job.json", dict(job, device="cuda"))
        run(executable, directory, "unsupported-device", [variant, directory / "unsupported-device.json"],
            "This executable was built without CUDA")
    changed = deepcopy(job)
    changed["region_materials"][0]["model"] = "orthotropic"
    variant = write(directory / "unsupported-material.job.json", changed)
    run(executable, directory, "unsupported-material", [variant, directory / "unsupported-material.json"],
        "nonlinear_neo_hookean requires neo_hookean materials")
    print("PASS CPU nonlinear Tet10 affine response and exact restart", json.dumps(
        dict(max_force_balance_error_N=balance, max_displacement_error_mm=error,
             accepted_increments=70, restarted_from=partial["accepted_increments"], recovered_rejections=len(rejected))))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
