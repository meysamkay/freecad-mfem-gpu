#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mode=${1:-cpu}
if [[ $mode == cuda ]]; then
 python tests/validate.py build-cuda/mfem-solid cpu cuda
 python tests/cancellation.py
else
 python tests/validate.py build-cpu/mfem-solid cpu
fi
python -m compileall -q addon examples tests
if [[ -d /usr/lib/freecad/lib ]]; then
 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/freecad_workflow.py
 PYTHONPATH=/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem python tests/face_export.py
fi
