#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Start FreeCAD with a separate profile. No imports or manual registration
# in the test can substitute for discovering the installed add-on at startup.
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -z ${MFEM_GMSH:-} && -x ../.tools/gmsh/bin/gmsh ]]; then
    export MFEM_GMSH
    MFEM_GMSH=$(realpath ../.tools/gmsh/bin/gmsh)
fi
mkdir -p results
export MFEM_TEST_OUT
MFEM_TEST_OUT=$(mktemp -d "$PWD/results/fem-workbench-XXXXXX")
echo "FreeCAD test files in $MFEM_TEST_OUT"
export XDG_DATA_HOME="$MFEM_TEST_OUT/data" XDG_CONFIG_HOME="$MFEM_TEST_OUT/config"
export XDG_CACHE_HOME="$MFEM_TEST_OUT/cache"
export QT_STYLE_OVERRIDE=Fusion LIBGL_ALWAYS_SOFTWARE=1 QT_QPA_PLATFORM=xcb
export PYTHONDONTWRITEBYTECODE=1
unset QT_QPA_PLATFORMTHEME QT_IM_MODULE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
mod="$XDG_DATA_HOME/FreeCAD/v1-1/Mod"
mkdir -p "$mod"
ln -s "$(realpath "${1:-addon}")" "$mod/MFEM"
if [[ -n ${1:-} ]]; then
    export MFEM_TEST_EXAMPLE="$mod/MFEM/examples/NativeCantilever.FCStd"
    export MFEM_TEST_CONTACT_EXAMPLE="$mod/MFEM/examples/NativeContact.FCStd"
else
    export MFEM_TEST_EXAMPLE="$PWD/examples/NativeCantilever.FCStd"
    export MFEM_TEST_CONTACT_EXAMPLE="$PWD/examples/NativeContact.FCStd"
fi
test -f "$MFEM_TEST_EXAMPLE"
test -f "$MFEM_TEST_CONTACT_EXAMPLE"
timeout 120s freecad --user-cfg "$MFEM_TEST_OUT/user.cfg" --system-cfg "$MFEM_TEST_OUT/system.cfg" \
    "$PWD/tests/native_registration.FCMacro" > "$MFEM_TEST_OUT/gui.log" 2>&1 || {
    cat "$MFEM_TEST_OUT/registration-report.txt" 2>/dev/null || true
    tail -80 "$MFEM_TEST_OUT/gui.log"
    exit 1
}
cat "$MFEM_TEST_OUT/registration-report.txt"
grep -q '^PASS' "$MFEM_TEST_OUT/registration-report.txt"
if command -v ccx >/dev/null && [[ -d /usr/lib/freecad/Mod/Fem ]]; then
    PYTHONPATH="$mod/MFEM:/usr/lib/freecad/lib:/usr/lib/freecad/Mod/Fem" \
        python tests/check_native_ccx.py "$MFEM_TEST_OUT"
fi
