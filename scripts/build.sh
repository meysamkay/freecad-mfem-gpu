#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mode=${1:-cpu}
extra=()
if [[ $mode == cuda ]]; then
 export PATH="$PWD/deps/cuda/bin:$PATH"
 compiler="$PWD/deps/compiler/bin/x86_64-conda-linux-gnu-g++"
 extra=(-DMFEM_USE_CUDA=YES -DCMAKE_CUDA_COMPILER="$PWD/deps/cuda/bin/nvcc" -DCMAKE_CUDA_HOST_COMPILER="$compiler" -DCMAKE_CUDA_ARCHITECTURES=86 -DCUDAToolkit_ROOT="$PWD/deps/cuda")
else
 compiler=g++
fi
cmake -S deps/mfem -B "deps/mfem-build-$mode" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$compiler" -DCMAKE_CXX_STANDARD=17 -DMFEM_USE_MPI=OFF -DMFEM_USE_METIS=OFF -DMFEM_ENABLE_EXAMPLES=OFF -DMFEM_ENABLE_MINIAPPS=OFF -DMFEM_ENABLE_TESTING=OFF "${extra[@]}"
cmake --build "deps/mfem-build-$mode" -j 6
cmake -S . -B "build-$mode" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$compiler" -DMFEM_DIR="$PWD/deps/mfem-build-$mode" -DMFG_CUDA=$([[ $mode == cuda ]] && echo ON || echo OFF) "${extra[@]}"
cmake --build "build-$mode" -j 4
