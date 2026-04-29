# roles/modflow.py

import time, json, array
import numpy as np
from pymf6.mf6 import MF6
from common.utils import format_array_for_log
from common.logger import get_fortran_logger, ensure_fortran_argv_registered
from common.coupling import static_info_path, perc_path, perc_ready_path, wt_path, wt_ready_path
from common.mf6_builder import MF6_READY_FLAG
from common.mf6_params_reader import load_modflow_params
from common.runtime_paths import mf6_model_dir, ensure_cwd

loge, logw, logi = get_fortran_logger()
ensure_fortran_argv_registered()

# ---------- helpers to talk to IdrAgra ----------

def _wait_for_static_info():
    sip = static_info_path()
    logi(f"waiting for static info at {sip}")
    while True:
        if sip.exists():
            try:
                return json.loads(sip.read_text(encoding="utf-8"))
            except json.JSONDecodeError: # file exists but is not ready yet (partial write)
                time.sleep(0.1)
                continue
        time.sleep(0.1)

#Block until percolation for `day` is ready; return array (n_cells,) mm/day.
def _read_perc_for_day(day: int, n_cells: int) -> np.ndarray:
    elapsed = 0
    while not perc_ready_path(day).exists():
        time.sleep(0.001)
        elapsed += 0.001
        if elapsed >= 5.0: # todo: consider using a dynamic value depending on tot_cells
            logi(f"Waiting for IdrAgra to pass percolation (recharge) amount for day {day}...")
            elapsed = 0.0

    arr = array.array("d")
    with perc_path(day).open("rb") as f:
        arr.fromfile(f, n_cells)
    if len(arr) != n_cells:
        loge(f"perc file for day {day} has {len(arr)} cells, expected {n_cells}")
    return np.frombuffer(arr, dtype=float).copy()  # mm/day

# Write 1D head field for day `day` back to IdrAgra.
def _write_wtablez_for_day(day: int, heads_1d: np.ndarray):
    w = wt_path(day)
    w_ready = wt_ready_path(day)
    heads_1d = np.asarray(heads_1d, dtype=float)

    with w.open("wb") as f:
        arr = array.array("d", heads_1d.ravel())
        arr.tofile(f)
    w_ready.touch()

# ---------- debug prints ----------
def _log_exchange(
    debug_xchg: bool,
    day: int,
    *,
    recharge_mm: np.ndarray | None = None,
    wtable_z_m: np.ndarray | None = None,
):
    """
    Single gate for MF6<->IdrAgra exchange logging.

    recharge_mm: IdrAgra -> MF6 (mm/day)
    wtable_z_m : MF6 -> IdrAgra (m), relative to surface:
                0 at surface, negative below ground, clamped at 0 (no ponding)
    """
    if not debug_xchg:
        return

    if recharge_mm is not None:
        r = np.asarray(recharge_mm, dtype=float)
        msg = format_array_for_log(r, max_elems=5, precision=2)
        logi(f"MF6 exchange [day={day}]: recharge received (mm/day): {msg}")

    if wtable_z_m is not None:
        z = np.asarray(wtable_z_m, dtype=float)
        msg = format_array_for_log(z, max_elems=5, precision=3)
        logi(f"MF6 exchange [day={day}]: wtable_z returned (m, >=0): {msg}")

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

# Map IdrAgra's 1D percolation array into the MF6 recharge BC.
# Assumes that we jave 1 layer, 1 row, ncol = n_cells
def _update_recharge_for_day(day: int, rch_bc, perc_mm: np.ndarray, debug_xchg: bool):
    # mm/day -> m/day
    rech_m_per_day = np.asarray(perc_mm, dtype=float) / 1000.0

    n_nodes = len(rch_bc.recharge)
    if n_nodes != rech_m_per_day.size:
        raise RuntimeError(
            f"Recharge BC has {n_nodes} nodes, IdrAgra has "
            f"{rech_m_per_day.size} cells; mapping needed."
        )

    rch_bc.recharge = rech_m_per_day

    _log_exchange(debug_xchg, day, recharge_mm=perc_mm)

def _heads_to_wtable_z(heads_1d: np.ndarray, top: float) -> np.ndarray:
    """
    Convert head elevation (m) to wtable_z relative to surface (m):
      0 at surface, positive below surface, clamped so it never goes above 0.
    """
    heads_1d = np.asarray(heads_1d, dtype=float)
    return np.maximum(top - heads_1d, 0.0)

# ---------- main entry point ----------

def main():
    ensure_cwd()
    logi("Process starting...")

    info = _wait_for_static_info()
    if "shutdown_modflow" in info:
        logi("Received info; no Modflow simulation is required. Terminating role...")
        return 0
    else:
        logi(f"Received static info: {info}")

    n_cells = int(info["tot_cells"])
    total_days = int(info["total_days"])

    params = load_modflow_params()
    debug_xchg = params.debug_print_exchange

    mf6, gwf, loop = _init_mf6()

    rch_bc = None
    day = -1

    for step in loop:
        state_name = getattr(step.state, "name", str(step.state))
        kper = int(gwf.kper)

        if state_name == "stress_period_start":
            day += 1

            # Acquire mutable RCH BC once, on the first encountered stress period.
            if rch_bc is None:
                try:
                    rch_bc = gwf.packages.rch_0.as_mutable_bc()
                    logi("Acquired mutable RCH boundary condition")

                    # NOTE: This writes the *initial condition* (before day 0 recharge is applied).
                    heads_1d = np.asarray(gwf.X, dtype=float).ravel()
                    wtable_z = _heads_to_wtable_z(heads_1d, params.top_elev)

                    _write_wtablez_for_day(0, wtable_z)
                    _log_exchange(debug_xchg, 0, wtable_z_m=wtable_z)

                    logi("Wrote initial wtable_z for day 0 right after acquiring RCH")
                except Exception as e:
                    raise RuntimeError(
                        "MODFLOW(pymf6): Could not get mutable RCH boundary condition; "
                        "inspect gwf.packages and adjust the package name."
                    ) from e

            # IMPORTANT: Apply recharge for this day (IdrAgra -> MF6)
            if 0 <= day < total_days:
                perc_mm = _read_perc_for_day(day, n_cells)
                _update_recharge_for_day(day, rch_bc, perc_mm, debug_xchg)


        elif state_name == "stress_period_end":
            if 0 <= day < total_days:
                try:
                    heads_1d = np.asarray(gwf.X, dtype=float).ravel()
                    wtable_z = _heads_to_wtable_z(heads_1d, params.top_elev)

                    _write_wtablez_for_day(day, wtable_z)
                    _log_exchange(debug_xchg, day, wtable_z_m=wtable_z)

                except Exception as e:
                    logw(f"could not fetch/convert/write wtable_z for day {day}: {e}")

    logi("simulation loop finished.")
    return 0