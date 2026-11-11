import sys, json, subprocess, time, statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples"))
from generate import block

out = ROOT / "results/benchmark"
out.mkdir(exist_ok=True, parents=True)
rows = []
for n in (4, 12, 24):
    job = block(n=n)
    job["solver"]["steps"] = 5
    pairs = {}
    for device in ("cpu", "cuda"):
        job["device"] = device
        path = out / f"n{n}-{device}"
        path.with_suffix(".job.json").write_text(json.dumps(job))
        times = []
        for rep in range(2):
            with path.with_suffix(f".{rep}.log").open("w") as log:
                p = subprocess.run(
                    [
                        str(ROOT / "build-cuda/mfem-solid"),
                        str(path.with_suffix(".job.json")),
                        str(path.with_suffix(".result.json")),
                    ],
                    stdout=log,
                    stderr=log,
                    timeout=180,
                )
            assert p.returncode == 0, (n, device)
            result = json.loads(path.with_suffix(".result.json").read_text())
            times.append(result["wall_seconds"])
        pairs[device] = result
        rows.append(
            dict(
                n=n,
                nodes=len(job["nodes"]),
                elements=len(job["elements"]),
                device=device,
                times_seconds=times,
                median_seconds=statistics.median(times),
            )
        )
        print(rows[-1], flush=True)
    error = max(
        abs(a - b)
        for u, v in zip(pairs["cpu"]["displacement"], pairs["cuda"]["displacement"])
        for a, b in zip(u, v)
    )
    assert error < 1e-7, error
    for row in rows[-2:]:
        row["cpu_gpu_max_difference_mm"] = error
(out / "summary.json").write_text(json.dumps(rows, indent=2))
