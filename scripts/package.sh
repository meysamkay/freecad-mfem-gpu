#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p dist
tar --exclude='__pycache__' --exclude='*.pyc' -czf dist/freecad-mfem-solid-0.1.0-source.tar.gz \
 CMakeLists.txt LICENSE README.md STATUS.md PLAN.md PROJECT_BRIEF.md LaunchMFEM.FCMacro \
 .clang-format .gitignore addon solver scripts examples tests docs
