#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Exercise FreeCAD's document and task-panel APIs without opening a desktop.
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/addon:$PWD/tests:/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem${PYTHONPATH:+:$PYTHONPATH}"
export QT_QPA_PLATFORM=offscreen
if [[ -x ../.tools/gmsh/bin/gmsh ]]; then
    export PATH="$PATH:$PWD/../.tools/gmsh/bin"
fi
mkdir -p results
out=$(mktemp -d "$PWD/results/fem-models-XXXXXX")
echo "Model and panel checks in $out"
solver="$PWD/build-cpu/mfem-solid"
mkdir "$out/hex-order" "$out/increments" "$out/lifecycle"

python tests/check_native_workflow.py "$@"
python tests/check_native_contact.py "$@"
python tests/check_force_contact.py "$@"
python tests/check_tet10_curved_contact_cli.py "$solver" "$out/curved"
python tests/check_contact_interfaces.py "$solver" "$out/interfaces" cpu
if [[ " $* " == *" cuda "* ]]; then
    python tests/check_contact_interfaces.py "$PWD/build-cuda/mfem-solid" "$out/interfaces-cuda" cuda
fi
python tests/check_tet10_nonlinear_cli.py "$solver" "$out/nonlinear"
python tests/check_tet10_freecad_controls.py "$solver" "$out/materials"
python tests/check_gmsh_tet10_export.py "$solver" "$out/gmsh" gmsh
if [[ ${MFEM_TEST_NETGEN:-0} == 1 ]]; then
    python tests/check_gmsh_tet10_export.py "$solver" "$out/netgen" netgen
fi
python tests/check_hex8_freecad_export.py "$out/hex8"
python tests/check_hybrid_freecad.py "$solver" "$out/hybrid"
python tests/check_freecad_general_contact.py "$out/pairs"
python tests/check_freecad_hex_order_preflight.py "$out/hex-order"
python tests/check_nonlinear_controls_panel.py "$out/increments"
python - "$out" "$solver" <<'PY'
import sys
from pathlib import Path

import FreeCAD
from PySide import QtWidgets
from check_model_preflight import check as preflight
from check_solver_panel_lifecycle import check as lifecycle

out, solver = map(Path, sys.argv[1:])
app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
preflight(out / "model", gui=True)
lifecycle(solver, out / "lifecycle")
PY
