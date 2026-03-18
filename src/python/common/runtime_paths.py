# common/runtime_paths.py

from __future__ import annotations
import os
import sys
from pathlib import Path
import shutil

# Capture the cwd at import time (i.e., where the process was launched from)
_ORIG_CWD = Path.cwd()

# PyInstaller-style frozen apps set sys.frozen
def is_frozen() -> bool:
    return bool(getattr(sys, "frozen", False))

# PyInstaller one-file/one-dir apps expose bundled assets under sys._MEIPASS.
def bundle_dir() -> Path | None:
    meipass = getattr(sys, "_MEIPASS", None)
    if not meipass:
        return None
    return Path(meipass).resolve()

# Directory of the running executable (frozen) or python interpreter.
# NOTE: In dev/venv/pixi, sys.executable points to the env python.
def exe_dir() -> Path:
    return Path(sys.executable).resolve().parent

# The project working directory:
#   - Frozen: folder containing the .exe
#   - Dev: the folder you launched from (original cwd)
def desired_cwd() -> Path:
    if is_frozen():
        return exe_dir()
    return _ORIG_CWD

# chdir into desired_cwd(). Call this once at program start.
def ensure_cwd() -> Path:
    d = desired_cwd()
    os.chdir(d)
    return d

# Root directory for all temporary run-specific data.
# Example: <exe_dir>/temp
def temp_root() -> Path:
    base = exe_dir() if is_frozen() else desired_cwd()
    d = base / "temp"
    d.mkdir(parents=True, exist_ok=True)
    return d

# todo: if this can be modified by idragra_parameters.txt, read it
def input_dir() -> Path:
    return desired_cwd() / "input"

# todo: if this can be modified by idragra_parameters.txt, read it
def modflow_params_path() -> Path:
    return input_dir() / "modflow_parameters.txt"

# Directory for coupling files (static_info.json, perc_*.bin, wt_*.bin, etc.).
def coupling_dir() -> Path:
    d = temp_root() / "coupling"
    d.mkdir(parents=True, exist_ok=True)
    return d

# Directory for MF6 input/output files (mfsim.nam, *.dis, *.hds, *.cbc, etc.).
def mf6_model_dir() -> Path:
    d = temp_root() / "mf6_model"
    d.mkdir(parents=True, exist_ok=True)
    return d

#
def reset_temp_root() -> Path:
    root = temp_root()
    if root.exists():
        try:
            shutil.rmtree(root)
        except Exception as e:
            # best-effort cleanup; don't hard fail the whole run
            print(f"[PARENT] Could not fully remove temp directory {root}: {e}")
    root.mkdir(parents=True, exist_ok=True)
    return root
