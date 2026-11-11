#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p deps/include/nlohmann
if [[ ! -d deps/mfem ]]; then
 git clone --depth 1 --branch v4.8 https://github.com/mfem/mfem.git deps/mfem
fi
[[ $(git -C deps/mfem rev-parse HEAD) == a01719101027383954b69af1777dc828bf795d62 ]] || { echo 'Unexpected MFEM commit'; exit 1; }
if [[ ! -f deps/include/nlohmann/json.hpp ]]; then
 curl -fLsS https://raw.githubusercontent.com/nlohmann/json/v3.12.0/single_include/nlohmann/json.hpp -o deps/include/nlohmann/json.hpp
fi
sha256sum -c scripts/json.sha256
if [[ ${1:-cpu} == cuda ]]; then
 curl -fLsS https://developer.download.nvidia.com/compute/cuda/redist/redistrib_12.8.1.json -o deps/cuda-redist.json
 python scripts/fetch_cuda.py
 [[ -e deps/cuda/lib64 ]] || ln -s lib deps/cuda/lib64
 if [[ ! -x deps/compiler/bin/x86_64-conda-linux-gnu-g++ ]]; then
  curl -fLsS https://micro.mamba.pm/api/micromamba/linux-64/latest -o deps/micromamba.tar.bz2
  tar -xjf deps/micromamba.tar.bz2 -C deps bin/micromamba
  deps/bin/micromamba create -y -r "$PWD/deps/mamba" -p "$PWD/deps/compiler" -f scripts/compiler-linux-64.lock
 fi
fi
bash scripts/build.sh "${1:-cpu}"
