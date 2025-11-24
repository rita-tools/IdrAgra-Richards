import time, json, array
from pathlib import Path

import numpy as np
from pymf6.mf6 import MF6
import pymf6, sys

from common.logger import get_fortran_logger, ensure_fortran_argv_registered
from common.coupling import (
    static_info_path,
    perc_path,
    perc_ready_path,
    wt_path,
    wt_ready_path,
)
from common.mf6_builder import MF6_READY_FLAG
from common.tempdirs import mf6_model_dir

loge, logw, logi = get_fortran_logger()
ensure_fortran_argv_registered()

# ---------- helpers to talk to IdrAgra ----------

def _wait_for_static_info():
    sip = static_info_path()
    logi(f"waiting for static info at {sip}")
    while not sip.exists():
        time.sleep(0.1)
    info = json.loads(sip.read_text(encoding="utf-8"))
    logi(f"loaded static info: {info}")
    return info

#Block until percolation for `day` is ready; return array (n_cells,) mm/day.
def _read_perc_for_day(day: int, n_cells: int) -> np.ndarray:
    elapsed = 0
    while not perc_ready_path(day).exists():
        time.sleep(0.001)
        elapsed += 0.001
        if elapsed == 5:
            logi(f"Waiting for IdrAgra to pass percolation (recharge) amount for day {day}")

    arr = array.array("d")
    with perc_path(day).open("rb") as f:
        arr.fromfile(f, n_cells)
    if len(arr) != n_cells:
        loge(f"perc file for day {day} has {len(arr)} cells, expected {n_cells}")
    return np.frombuffer(arr, dtype=float).copy()  # mm/day

# Write 1D head field for day `day` back to IdrAgra.
def _write_heads_for_day(day: int, heads_1d: np.ndarray):
    w = wt_path(day)
    w_ready = wt_ready_path(day)
    heads_1d = np.asarray(heads_1d, dtype=float)

    with w.open("wb") as f:
        arr = array.array("d", heads_1d.ravel())
        arr.tofile(f)
    w_ready.touch()

def format_array_for_log(arr, *, max_elems: int = 6, precision: int = 4) -> str:
    arr = np.asarray(arr, dtype=float) * 1000

    if arr.size > max_elems:
        shown = arr[:max_elems]
        suffix = "..."
    else:
        shown = arr
        suffix = ""

    s = np.array2string(
        shown,
        precision=precision,
        separator=", ",
        suppress_small=True,  # True avoids tiny sci-notation
    )
    return f"{s}{suffix}"

# ---------- pymf6 / MF6 setup ----------

def _init_mf6():
    sim_path = mf6_model_dir()
    nam = sim_path / "mfsim.nam"
    ready = sim_path / MF6_READY_FLAG

    logi(f"MODFLOW(pymf6): waiting for MF6 ready flag at {ready}")
    while not ready.exists():
        time.sleep(0.1)

    logi(f"MODFLOW(pymf6): loading MF6 sim from {sim_path}")
    mf6 = MF6(sim_path=str(sim_path), advance_first_step=False)

    flow_models = mf6.models["gwf6"]
    if len(flow_models) != 1:
        raise RuntimeError(f"Expected 1 GWF model, found {list(flow_models.keys())}")
    modelname = next(iter(flow_models.keys()))
    gwf = flow_models[modelname]

    logi(f"MODFLOW(pymf6): attached to GWF model {modelname}")

    loop = mf6.model_loop()
    return mf6, gwf, loop


# ---------- coupling logic ----------

def _update_recharge_for_day(day: int, rch_bc, perc_mm: np.ndarray):
    """
    Map IdrAgra's 1D percolation array into the MF6 recharge BC.

    Assumptions (match mf6_builder.build_simple_mf6_model):
      - 1 layer, 1 row, ncol = n_cells
      - RCH has one node per column in model order.
    """
    rech_m_per_day = np.asarray(perc_mm, dtype=float) / 1000.0  # mm/day -> m/day

    if not hasattr(rch_bc, "recharge"):
        raise RuntimeError(
            f"RCH mutable BC has no '.recharge' attribute. "
            f"Available attrs: {[a for a in dir(rch_bc) if not a.startswith('_')]}"
        )

    recharge = rch_bc.recharge

    # Case 1: one value per node (single stress period or broadcast)
    if recharge.ndim == 1:

        if recharge.size != rech_m_per_day.size:
            loge(f"Recharge BC has {recharge.size} nodes, IdrAgra has {rech_m_per_day.size} cells; mapping needed.")

        recharge[:] = rech_m_per_day

    # Case 2: [nper, nbound] style array
    elif recharge.ndim == 2:
        nper, nbound = recharge.shape
        if nbound != rech_m_per_day.size:
            raise RuntimeError(
                f"Recharge BC has {nbound} nodes, "
                f"IdrAgra has {rech_m_per_day.size} cells; mapping needed."
            )
        if day >= nper:
            raise RuntimeError(
                f"day={day} is out of range for recharge array with nper={nper}"
            )
        recharge[day, :] = rech_m_per_day

    else:
        raise RuntimeError(
            f"Unsupported recharge ndim={recharge.ndim}, shape={recharge.shape}"
        )

    vals_str = format_array_for_log(rech_m_per_day, max_elems=6, precision=4)
    logi(f"           Received recharge (mm): {vals_str} for day {day}")

# ---------- main entry point ----------

def main():
    logi("Process starting...")

    info = _wait_for_static_info()
    n_cells = int(info["tot_cells"])
    total_days = int(info["total_days"])

    mf6, gwf, loop = _init_mf6()

    rch_bc = None
    day = -1               # our own 0-based coupling index

    for step in loop:
        state_name = getattr(step.state, "name", str(step.state))
        kper = int(gwf.kper)

        if state_name == "stress_period_start":
            day += 1

            # On the first day
            if rch_bc is None:
                try:
                    rch_bc = gwf.packages.rch_0.as_mutable_bc()
                    logi("Acquired mutable RCH boundary condition")
                    heads_3d = gwf.X
                    heads_1d = np.asarray(heads_3d, dtype=float).ravel()
                    _write_heads_for_day(0, heads_1d)
                    logi("Wrote initial heads for day 0 right after acquiring RCH")
                except Exception as e:
                    raise RuntimeError(
                        "MODFLOW(pymf6): Could not get mutable RCH boundary condition; "
                        "inspect gwf.packages and adjust the package name."
                    ) from e

            if 0 <= day < total_days:
                perc_mm = _read_perc_for_day(day, n_cells)
                _update_recharge_for_day(day, rch_bc, perc_mm)

        elif state_name == "stress_period_end":
            if 0 <= day < total_days:
                try:
                    heads_3d = gwf.X
                    heads_1d = np.asarray(heads_3d, dtype=float).ravel()
                    _write_heads_for_day(day, heads_1d)
                except Exception as e:
                    logw(f"could not fetch/write heads for day {day}: {e}")

    logi("simulation loop finished.")
    return 0