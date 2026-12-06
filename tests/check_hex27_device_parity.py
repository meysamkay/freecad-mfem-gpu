"""Check matrix-free hex action, convergence and operator storage at matched accuracy."""

import json
import math
from pathlib import Path
import subprocess
import sys

from check_hex27_convergence import manufactured, volume_error
from check_hex8_device_parity import compare
from check_tet10_solve_parity import solve


TARGET_MM = 5e-5


def run_operator(checker, directory, backend):
    target = directory / "matrix-free.result.json"
    run = subprocess.run([checker, directory / "cpu.job.json", backend, target],
                         capture_output=True, text=True, timeout=120)
    (directory / "operator.log").write_text(run.stdout + run.stderr)
    if run.returncode:
        raise RuntimeError(run.stderr.strip() or run.stdout.strip())
    metrics = next(json.loads(line) for line in run.stdout.splitlines() if line.startswith("{"))
    assert metrics["backend"] == backend
    assert metrics["assembled_csr_bytes"] > 0 and metrics["matrix_free_packed_bytes"] > 0
    return json.loads(target.read_text()), metrics


def main(executable, checker, directory, backend):
    if backend not in ("cpu", "cuda"):
        raise ValueError("backend must be cpu or cuda")
    series, matched = {}, {}
    for kind, degree in (("hex27", 2), ("hex8", 1)):
        levels = []
        for n in (2, 4, 8):
            case = directory / f"{kind}-{n}"
            case.mkdir(parents=True, exist_ok=True)
            job, bases, slots = manufactured(degree, n)
            assembled = solve(executable, case, job, "cpu")
            actual, metrics = run_operator(checker, case, backend)
            parity = compare(job, assembled, actual, backend)
            cpu_error = volume_error(degree, n, job, bases, slots, assembled["displacement"])
            mf_error = volume_error(degree, n, job, bases, slots, actual["displacement"])
            assert math.isclose(cpu_error, mf_error, abs_tol=1e-10)
            record = dict(n=n, dofs=3 * len(job["nodes"]), assembled_rms_mm=cpu_error,
                          matrix_free_rms_mm=mf_error,
                          assembled_iterations=assembled["linear_iterations"],
                          matrix_free_iterations=actual["linear_iterations"],
                          operator=metrics, parity=parity)
            if kind not in matched and max(cpu_error, mf_error) <= TARGET_MM:
                if backend == "cuda":
                    record["cuda_cli_parity"] = compare(job, assembled, solve(executable, case, job, "cuda"),
                                                        backend)
                matched[kind] = record
            levels.append(record)
        orders = {}
        for field in ("assembled_rms_mm", "matrix_free_rms_mm"):
            orders[field] = [math.log2(a[field] / b[field])
                             for a, b in zip(levels[:-1], levels[1:], strict=True)]
            assert all(degree + 0.7 <= p <= degree + 1.3 for p in orders[field]), orders
        series[kind] = dict(levels=levels, orders=orders)
    assert set(matched) == {"hex8", "hex27"}
    report = dict(backend=backend, target_rms_mm=TARGET_MM, matched=matched, series=series)
    (directory / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"PASS Hex27 and Hex8 {backend} matrix-free parity at {TARGET_MM} mm RMS", json.dumps(matched))


if __name__ == "__main__":
    try:
        main(*(Path(arg).resolve() for arg in sys.argv[1:4]), sys.argv[4])
    except RuntimeError as error:
        print(error, file=sys.stderr)
        sys.exit(2)
