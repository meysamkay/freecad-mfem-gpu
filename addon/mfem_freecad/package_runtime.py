# SPDX-License-Identifier: MIT
"""Resolve versioned local packages without depending on a source checkout."""
import json
from pathlib import Path
import subprocess


MODULE_ROOT = Path(__file__).resolve().parents[1]
MANIFEST = MODULE_ROOT / "mfem-package.json"
PROJECT = MODULE_ROOT if MANIFEST.is_file() else MODULE_ROOT.parent


def packaged_executable(program, backend):
    return PROJECT / "runtime" / backend / "bin" / program


def default_executable(program, backend):
    if MANIFEST.is_file():
        return packaged_executable(program, backend)
    return PROJECT / f"build-{backend}" / program


def solid_executable(backend, override=""):
    """Preserve explicit paths and probe only automatic package selections."""
    if override:
        return Path(override).expanduser()
    if not MANIFEST.is_file():
        return default_executable("mfem-solid", backend)
    manifest = json.loads(MANIFEST.read_text())
    if manifest.get("schema_version") != 1 or backend not in ("cpu", "cuda"):
        raise ValueError("Unsupported MFEM package manifest or compute device.")
    if backend not in manifest["backends"]:
        raise ValueError(f"MFEM package {manifest['version']} has no {backend.upper()} runtime.")
    executable = packaged_executable("mfem-solid", backend)
    try:
        probe = subprocess.run(
            [str(executable), "--capabilities"], check=True, capture_output=True, text=True, timeout=5
        )
        caps = json.loads(probe.stdout)
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        detail = getattr(error, "stderr", None) or str(error)
        raise ValueError(f"Cannot detect MFEM capabilities at {executable}: {detail.strip()}") from error
    if caps.get("schema_version") != 1 or caps.get("cpu") is not True:
        raise ValueError("Unsupported MFEM solver capabilities.")
    if caps.get("cuda_compiled") is not (backend == "cuda"):
        raise ValueError(f"MFEM package contains the wrong solver binary at {executable}.")
    if backend == "cuda":
        sm = manifest["cuda_architecture"]
        if sm not in caps.get("cuda_device_architectures", []):
            status = caps.get("cuda_discovery", "unknown")
            raise ValueError(f"MFEM CUDA requires a visible SM{sm} device (CUDA discovery: {status}).")
    return executable
