# idragra_app/common/tempdirs.py
from pathlib import Path
import sys

def exe_dir() -> Path:
    """Directory where the running EXE / python interpreter lives."""
    return Path(sys.executable).resolve().parent

def temp_root() -> Path:
    """
    Root directory for all temporary run-specific data.
    Example: <exe_dir>/temp
    """
    d = exe_dir() / "temp"
    d.mkdir(exist_ok=True)
    return d

def coupling_dir() -> Path:
    """
    Directory for coupling files (static_info.json, perc_*.bin, wt_*.bin, etc.).
    """
    d = temp_root() / "coupling"
    d.mkdir(parents=True, exist_ok=True)
    return d

def mf6_model_dir() -> Path:
    """
    Directory for MF6 input/output files (mfsim.nam, *.dis, *.hds, *.cbc, etc.).
    """
    d = temp_root() / "mf6_model"
    d.mkdir(parents=True, exist_ok=True)
    return d