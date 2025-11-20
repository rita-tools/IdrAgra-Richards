from pathlib import Path
import sys

def exe_dir() -> Path:
    """
    Directory where the running EXE / python interpreter lives.
    Works both frozen and unfrozen.
    """
    return Path(sys.executable).resolve().parent

def coupling_dir() -> Path:
    """
    Directory used to exchange data between workers (IdrAgra, MODFLOW, etc.).
    """
    d = exe_dir() / "coupling"
    d.mkdir(exist_ok=True)
    return d

def static_info_path() -> Path:
    return coupling_dir() / "static_info.json"

def perc_path(day: int) -> Path:
    return coupling_dir() / f"perc_d{day:05d}.bin"

def perc_ready_path(day: int) -> Path:
    return coupling_dir() / f"perc_d{day:05d}.ready"

# For future two-way coupling:
def wt_path(day: int) -> Path:
    return coupling_dir() / f"wt_d{day:05d}.bin"

def wt_ready_path(day: int) -> Path:
    return coupling_dir() / f"wt_d{day:05d}.ready"