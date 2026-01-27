# common/coupling.py

from pathlib import Path
from common.runtime_paths import coupling_dir


# Idragra writes static simulation info here:
def static_info_path() -> Path:
    return coupling_dir() / "static_info.json"


# Idragra writes percolation here:
def perc_path(day: int) -> Path:
    return coupling_dir() / f"{day:05d}_perc.bin"

def perc_ready_path(day: int) -> Path:
    return coupling_dir() / f"{day:05d}_perc.ready"


# Modflow writes water table heads here:
def wt_path(day: int) -> Path:
    return coupling_dir() / f"{day:05d}_wt.bin"

def wt_ready_path(day: int) -> Path:
    return coupling_dir() / f"{day:05d}_wt.ready"