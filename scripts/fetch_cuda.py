"""Download NVIDIA redistributables into the project; verify vendor SHA256."""

import json, urllib.request, hashlib, tarfile
from pathlib import Path

root = Path(__file__).resolve().parents[1]
j = json.load(open(root / "deps/cuda-redist.json"))
for key in (
    "cuda_nvcc",
    "cuda_cudart",
    "cuda_cccl",
    "libcusparse",
    "libcublas",
    "libnvjitlink",
):
    spec = j[key]["linux-x86_64"]
    archive = root / "deps" / Path(spec["relative_path"]).name
    if not archive.exists():
        urllib.request.urlretrieve(
            "https://developer.download.nvidia.com/compute/cuda/redist/"
            + spec["relative_path"],
            archive,
        )
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == spec["sha256"]
    with tarfile.open(archive) as t:
        for m in t.getmembers():
            m.name = "/".join(m.name.split("/")[1:])
            if m.name:
                t.extract(m, root / "deps/cuda", filter="data")
    print(key, "verified and extracted", flush=True)
