import json, sys, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples"))
from generate import block

out = ROOT / "results/cancellation"
out.mkdir(exist_ok=True)
j = block(n=6)
j["solver"]["steps"] = 1000
j["device"] = "cuda"
(out / "job.json").write_text(json.dumps(j))
p = subprocess.Popen(
    [
        str(ROOT / "build-cuda/mfem-solid"),
        str(out / "job.json"),
        str(out / "result.json"),
    ],
    stdout=subprocess.PIPE,
    stderr=subprocess.PIPE,
    text=True,
)
lines = []
while True:
    line = p.stdout.readline()
    lines.append(line)
    if '"iteration"' in line:
        p.terminate()
        break
    if p.poll() is not None:
        raise AssertionError("Process exited before cancellation")
stdout, stderr = p.communicate(timeout=10)
(out / "solver.log").write_text("".join(lines) + stdout + stderr)
r = json.loads((out / "result.json").read_text())
assert p.returncode == 2 and r["status"] == "cancelled", r
print("Actual CUDA solve cancelled cleanly at an iteration boundary")
