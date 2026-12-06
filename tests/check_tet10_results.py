"""Verify v2 Tet10 stresses and node-row mapping through the solver CLI."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def run(executable, directory, name, job, error=None):
    source = directory / f"{name}.job.json"
    target = directory / f"{name}.result.json"
    source.write_text(json.dumps(job))
    process = subprocess.run([executable, source, target], capture_output=True, text=True, timeout=30)
    result = json.loads(target.read_text())
    assert result["schema_version"] == 2, result
    if error is None:
        assert process.returncode == 0 and result["status"] == "converged", result
    else:
        assert process.returncode == 2 and result["status"] == "failed" and error in result["error"], result
    return result


def prescribed(job, field):
    return [dict(node=i, component=c, value=value)
            for i, point in enumerate(job["nodes"]) for c, value in enumerate(field(*point))]


def check_mapping(job, result, ids):
    assert result["element_type"] == "tet10"
    assert result["node_ids"] == ids
    assert result["element_connectivity"] == [element["nodes"] for element in job["elements"]]
    assert result["element_regions"] == [element["region"] for element in job["elements"]]
    assert len(result["displacement"]) == len(ids) == len(result["nodal_cauchy_stress_MPa"])
    assert len(result["element_cauchy_stress_MPa"]) == len(job["elements"])
    for bc in job["dirichlet"]:
        assert result["displacement"][bc["node"]][bc["component"]] == bc["value"]


def max_error(actual, expected):
    return max(abs(v - ref) for v, ref in zip(actual, expected, strict=True))


def main(executable):
    fixture = Path(__file__).with_name("fixtures") / "curved_tet10_v2.json"
    job = json.loads(fixture.read_text())
    # Reorder global rows while retaining the Tet10 local slots and face winding.
    order = [7, 2, 9, 0, 5, 1, 8, 3, 6, 4]
    rows = {old: new for new, old in enumerate(order)}
    job["nodes"] = [job["nodes"][i] for i in order]
    for entry in job["elements"] + job["boundary_faces"]:
        entry["nodes"] = [rows[i] for i in entry["nodes"]]
    ids = [2**53 + 19, 9, 101, 4, 52, 57, 16, 33, 28, 2]
    job["node_ids"] = ids

    def affine(x, y, z):
        return (0.1 + 0.01*x + 0.02*y - 0.015*z,
                -0.2 - 0.005*x - 0.003*y + 0.035*z,
                0.3 + 0.025*x - 0.005*y + 0.008*z)

    job["dirichlet"] = prescribed(job, affine)
    tolerance = 1e-11
    with TemporaryDirectory(prefix="mfem-tet10-results-") as temp:
        directory = Path(temp)
        result = run(executable, directory, "constant-stress", job)
        check_mapping(job, result, ids)
        # Analytic Hooke-law components for the imposed gradient, E=1000 MPa and nu=0.3.
        exact = [x / 13 for x in (212.5, 82.5, 192.5, 75, 50, 150)]
        constant_error = max(max_error(s, exact) for s in
                             result["element_cauchy_stress_MPa"] + result["nodal_cauchy_stress_MPa"])
        assert constant_error <= tolerance, constant_error

        bad = dict(job, node_ids=[ids[0], *ids[:-1]])
        run(executable, directory, "duplicate-ids", bad, "node_ids must be unique")
        run(executable, directory, "short-ids", dict(job, node_ids=ids[:-1]), "one ID per node row")
        run(executable, directory, "noninteger-id", dict(job, node_ids=[1.5, *ids[1:]]),
            "nonnegative integers")

        # u_x=0.02*x² is exactly representable and gives a linear stress field in x.
        del job["node_ids"]
        job["dirichlet"] = prescribed(job, lambda x, y, z: (0.02*x*x, 0, 0))
        result = run(executable, directory, "varying-stress", job)
        check_mapping(job, result, list(range(len(ids))))

        def linear_stress(x):
            return [v * 0.04*x / 13 for v in (17500, 7500, 7500, 0, 0, 0)]

        varying_error = max(max_error(s, linear_stress(p[0])) for s, p in
                            zip(result["nodal_cauchy_stress_MPa"], job["nodes"], strict=True))
        mean_error = max_error(result["element_cauchy_stress_MPa"][0], linear_stress(0.25))
        assert max(varying_error, mean_error) <= tolerance, (varying_error, mean_error)
    print(f"PASS: constant stress max error {constant_error:.6g} MPa, "
          f"varying nodal error {varying_error:.6g} MPa, element mean error {mean_error:.6g} MPa "
          f"(tol {tolerance:g} MPa); input node IDs and reordered connectivity preserved")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
