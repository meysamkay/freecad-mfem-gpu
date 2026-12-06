"""Check hybrid CPU support and explicit CUDA rejection on both build types."""

import json
from pathlib import Path
import subprocess
import sys

from check_pyramid5_cli import main as check_pyramid
from check_tet10_cli import run
from check_wedge6_cli import main as check_wedge


def main(executable, output, build):
    assert build in ("cpu", "cuda")
    output.mkdir(parents=True, exist_ok=True)
    capabilities = json.loads(subprocess.check_output([executable, "--capabilities"], text=True))
    assert capabilities["cuda_compiled"] is (build == "cuda")
    for family in ("tet10", "hex8", "hex27"):
        assert capabilities[f"{family}_cuda_compiled"] is capabilities["cuda_compiled"]
    for family in ("wedge6", "pyramid5", "mixed_linear"):
        assert capabilities[f"{family}_cpu"] is True
        assert capabilities[f"{family}_cuda_compiled"] is False
    (output / "capabilities.json").write_text(json.dumps(capabilities, indent=2) + "\n")

    wedge, pyramid = output / "wedge", output / "pyramid"
    check_wedge(executable, wedge)
    check_pyramid(executable, pyramid)
    blocked = {}
    for directory, name in ((wedge, "wedge"), (wedge, "mixed"),
                            (pyramid, "warped"), (pyramid, "mixed")):
        job = json.loads((directory / f"{name}.job.json").read_text())
        rejected = run(executable, directory, f"{name}-unsupported-cuda", dict(job, device="cuda"),
                       "Wedge6, Pyramid5 and mixed linear solid jobs require the assembled CPU backend")
        blocked[f"{directory.name}/{name}"] = rejected["error"]
    (output / "rejected.json").write_text(json.dumps(blocked, indent=2) + "\n")
    print(f"PASS {build} build advertises assembled CPU support and rejects all four hybrid CUDA cases")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), sys.argv[3])
