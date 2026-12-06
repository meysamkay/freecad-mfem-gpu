#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail

if [[ $# != 2 ]]; then
  printf 'Usage: bash scripts/build_hip_baseline.sh ROCM_ROOT OUTPUT_DIRECTORY\n' >&2
  exit 2
fi
repo=$(cd "$(dirname "$0")/.." && pwd)
rocm=$(realpath -m -- "$1")
output=$(realpath -m -- "$2")
mfem_pin=a01719101027383954b69af1777dc828bf795d62
arch=gfx1100

if [[ ! -x "$rocm/bin/hipcc" || ! -r "$rocm/.info/version" ]]; then
  printf 'ROCm 7.2.0 hipcc and .info/version are required under %s\n' "$rocm" >&2
  exit 2
fi
version=$(<"$rocm/.info/version")
if [[ "$version" != 7.2.0 && "$version" != 7.2.0-* ]]; then
  printf 'Expected ROCm 7.2.0, found %s\n' "$version" >&2
  exit 2
fi
if [[ $(git -C "$repo/deps/mfem" rev-parse HEAD) != "$mfem_pin" ]] ||
   [[ -n $(git -C "$repo/deps/mfem" status --porcelain) ]]; then
  printf 'Expected a clean MFEM checkout at %s\n' "$mfem_pin" >&2
  exit 2
fi

mkdir -p "$output"
export ROCM_PATH="$rocm"
flags=( -DCMAKE_BUILD_TYPE=Release "-DCMAKE_CXX_COMPILER=$rocm/bin/hipcc"
        "-DCMAKE_PREFIX_PATH=$rocm" "-DCMAKE_CXX_FLAGS=--offload-arch=$arch" )
{
  printf 'MFEM %s, ROCm %s, target %s\n' "$mfem_pin" "$version" "$arch"
  "$rocm/bin/hipcc" --version
} > "$output/toolchain.log"
cmake -S "$repo/deps/mfem" -B "$output/mfem" "${flags[@]}" \
  -DCMAKE_CXX_STANDARD=17 -DMFEM_USE_HIP=ON -DMFEM_USE_CUDA=OFF "-DHIP_ARCH=$arch" \
  -DMFEM_USE_MPI=OFF -DMFEM_USE_METIS=OFF -DMFEM_ENABLE_EXAMPLES=OFF \
  -DMFEM_ENABLE_MINIAPPS=OFF -DMFEM_ENABLE_TESTING=OFF
cmake --build "$output/mfem" --parallel 4
cmake -S "$repo" -B "$output/solver" "${flags[@]}" "-DMFEM_DIR=$output/mfem" -DMFG_CUDA=OFF
cmake --build "$output/solver" --target mfem-solid --parallel 2
