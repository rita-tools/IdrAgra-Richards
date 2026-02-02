# common/mf6_params_reader.py

from __future__ import annotations
from common.runtime_paths import modflow_params_path
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Optional

@dataclass(frozen=True)
class ModflowParams:
    # Geometry / grid
    delr: float = 100.0
    delc: float = 100.0
    top_elev: float = 10.0
    botm_elev: float = 0.0

    # IC
    strt_head: float = 5.0

    # NPF
    icelltype: int = 1
    k_horiz: float = 10.0

    # STO
    ss: float = 1e-5
    sy: float = 0.1

    # Boundaries
    enable_ghb: bool = True
    ghb_head: float = 5.0
    ghb_cond: float = 200.0

    enable_drn: bool = True
    drn_cond: float = 1000.0

    # Debug
    debug_print_exchange: bool = False


def _coerce_value(raw: str) -> Any:
    """
    Convert text to bool/int/float/str.

    - T/F (case-insensitive) -> bool
    - int -> int
    - float/scientific -> float
    - otherwise -> stripped string
    """
    s = raw.strip()
    if not s:
        return ""

    u = s.upper()
    if u == "T":
        return True
    if u == "F":
        return False

    # int?
    if s.isdigit() or (s.startswith("-") and s[1:].isdigit()):
        try:
            return int(s)
        except ValueError:
            pass

    # float?
    try:
        return float(s)
    except ValueError:
        return s


def _parse_kv_file(path: Path) -> Dict[str, Any]:
    """
    Parses 'key = value' lines, supports comments starting with '#'
    and inline comments after '#'.
    """
    data: Dict[str, Any] = {}

    lines = path.read_text(encoding="utf-8").splitlines()
    for ln, line in enumerate(lines, start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue

        # Strip inline comment
        if "#" in stripped:
            stripped = stripped.split("#", 1)[0].strip()
            if not stripped:
                continue

        if "=" not in stripped:
            raise ValueError(f"{path}: line {ln}: expected 'key = value'")

        key, val = stripped.split("=", 1)
        key = key.strip()
        val = val.strip()

        if not key:
            raise ValueError(f"{path}: line {ln}: empty key")

        data[key] = _coerce_value(val)

    return data


def load_modflow_params(path: Optional[Path] = None) -> ModflowParams:
    """
    Load + validate modflow parameters.

    Behavior:
      - defaults come from ModflowParams
      - any key present in the txt overrides the default
    """
    path = path or modflow_params_path()
    if not path.exists():
        raise FileNotFoundError(f"Missing MODFLOW parameters file: {path}")

    raw = _parse_kv_file(path)

    p = ModflowParams(
        delr=float(raw.get("delr", ModflowParams.delr)),
        delc=float(raw.get("delc", ModflowParams.delc)),
        top_elev=float(raw.get("top_elev", ModflowParams.top_elev)),
        botm_elev=float(raw.get("botm_elev", ModflowParams.botm_elev)),
        strt_head=float(raw.get("strt_head", ModflowParams.strt_head)),
        icelltype=int(raw.get("icelltype", ModflowParams.icelltype)),
        k_horiz=float(raw.get("k_horiz", ModflowParams.k_horiz)),
        ss=float(raw.get("ss", ModflowParams.ss)),
        sy=float(raw.get("sy", ModflowParams.sy)),
        enable_ghb=bool(raw.get("enable_ghb", ModflowParams.enable_ghb)),
        ghb_head=float(raw.get("ghb_head", ModflowParams.ghb_head)),
        ghb_cond=float(raw.get("ghb_cond", ModflowParams.ghb_cond)),
        enable_drn=bool(raw.get("enable_drn", ModflowParams.enable_drn)),
        drn_cond=float(raw.get("drn_cond", ModflowParams.drn_cond)),
        debug_print_exchange=bool(raw.get("print_exchanges", ModflowParams.debug_print_exchange)),
    )

    _validate_modflow_params(p, path)
    return p


def _validate_modflow_params(p: ModflowParams, path: Path) -> None:
    if p.delr <= 0 or p.delc <= 0:
        raise ValueError(f"{path}: delr and delc must be > 0")
    if p.top_elev <= p.botm_elev:
        raise ValueError(f"{path}: top_elev must be > botm_elev (got {p.top_elev} <= {p.botm_elev})")
    if p.k_horiz < 0:
        raise ValueError(f"{path}: k_horiz must be >= 0")
    if not (0.0 <= p.sy <= 1.0):
        raise ValueError(f"{path}: sy must be between 0 and 1 (got {p.sy})")
    if p.ss < 0:
        raise ValueError(f"{path}: ss must be >= 0 (got {p.ss})")
    if p.ghb_cond < 0 or p.drn_cond < 0:
        raise ValueError(f"{path}: conductances must be >= 0")
    if p.icelltype not in (0, 1):
        raise ValueError(f"{path}: icelltype should be 0 (confined) or 1 (convertible); got {p.icelltype}")