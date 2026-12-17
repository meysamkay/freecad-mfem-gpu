#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
    echo "Usage: bash scripts/package_binary.sh OUTPUT_DIR CPU_BUILD [SM86_CUDA_BUILD]" >&2
    exit 2
fi
root=$(cd "$(dirname "$0")/.." && pwd)
version=0.1.0
variant=cpu
if [[ $# == 3 ]]; then
    variant=cuda
    if ! grep -qx 'CMAKE_CUDA_ARCHITECTURES:[^=]*=86' "$3/CMakeCache.txt"; then
        echo "The CUDA package requires an SM86 build." >&2
        exit 2
    fi
fi
mkdir -p "$1"
output=$(cd "$1" && pwd)
destination="$output/MFEM-Solid-$version-$variant"
if [[ -e $destination || -L $destination ]]; then
    echo "Package already exists at $destination." >&2
    exit 2
fi
stage=$(mktemp -d "$output/.MFEM-Solid-stage-XXXXXX")
cmake --install "$2" --prefix "$stage/runtime/cpu"
if [[ $variant == cuda ]]; then
    cmake --install "$3" --prefix "$stage/runtime/cuda"
    runtime="$stage/runtime/cuda/lib"
    mkdir -p "$runtime"
    # A CUDA driver comes from the host. Bundle only the toolkit/compiler
    # SONAMEs used by the installed executables, including transitive imports.
    for soname in libcudart.so.12 libcublas.so.12 libcublasLt.so.12 libcusparse.so.12 libnvJitLink.so.12; do
        cp -L --reflink=auto "$root/deps/cuda/lib/$soname" "$runtime/$soname"
    done
    for soname in libstdc++.so.6 libgcc_s.so.1; do
        cp -L --reflink=auto "$root/deps/compiler/lib/$soname" "$runtime/$soname"
    done
fi
mkdir "$stage/mfem_freecad" "$stage/examples"
cp "$root"/addon/Init{,Gui}.py "$root/LICENSE" "$stage/"
cp "$root"/addon/mfem_freecad/*.{py,svg} "$stage/mfem_freecad/"
cp "$root"/examples/*.json "$root/examples/NativeCantilever.FCStd" "$root/examples/NativeContact.FCStd" "$stage/examples/"

python3 - "$stage" "$version" "$variant" <<'PY'
import json
import subprocess
import sys
from pathlib import Path

stage, version, variant = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
manifest = {"schema_version": 1, "version": version, "backends": ["cpu"]}
if variant == "cuda":
    manifest.update(backends=["cpu", "cuda"], cuda_architecture=86)
for mode in manifest["backends"]:
    solver = stage / "runtime" / mode / "bin" / "mfem-solid"
    caps = json.loads(subprocess.check_output([solver, "--capabilities"], text=True))
    if (caps.get("schema_version") != 1 or caps.get("cpu") is not True
            or caps.get("cuda_compiled") is not (mode == "cuda")
            or "cuda_device_architectures" not in caps):
        sys.exit(f"Unexpected capability report from {solver}")
    if "mfem_version" in manifest and manifest["mfem_version"] != caps["mfem_version"]:
        sys.exit("CPU and CUDA builds differ in their MFEM version")
    manifest["mfem_version"] = caps["mfem_version"]
(stage / "mfem-package.json").write_text(json.dumps(manifest, indent=2) + "\n")
PY

mv -T --no-clobber "$stage" "$destination"
if [[ -d $stage ]]; then
    echo "Could not move $stage to $destination." >&2
    exit 2
fi
printf '%s\n' "$destination"
