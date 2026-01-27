# common/mf6_builder.py

from __future__ import annotations
from pathlib import Path
from typing import Optional, Sequence
import sys
import flopy
from common.logger import get_fortran_logger, ensure_fortran_argv_registered
from common.runtime_paths import mf6_model_dir
from common.mf6_params_reader import ModflowParams, load_modflow_params

MF6_READY_FLAG = "mf6_ready.flag"

loge, logw, logi = get_fortran_logger()
ensure_fortran_argv_registered()

def _format_vector(values: Sequence[float], max_items: int = 20) -> str:
    """
    Pretty-print a vector without flooding logs.
    - If <= max_items, print all
    - Else print min/max + first/last few
    """
    n = len(values)
    if n == 0:
        return "[]"
    if n <= max_items:
        return "[" + ", ".join(f"{v:.6g}" for v in values) + "]"
    head = ", ".join(f"{v:.6g}" for v in values[:5])
    tail = ", ".join(f"{v:.6g}" for v in values[-5:])
    vmin = min(values)
    vmax = max(values)
    return f"[n={n}, min={vmin:.6g}, max={vmax:.6g}, first=[{head}], last=[{tail}]]"


def maybe_log_mf6_exchange(
    params: ModflowParams,
    day_index: int,
    recharge_m_per_day: Sequence[float],
    head_m: Sequence[float],
) -> None:
    """
    Call this from your *coupling loop* (the place where you actually send recharge to MF6
    and read heads back). The builder does not see daily recharge.

    day_index: 0-based or 1-based is fine as long as you're consistent (log only).
    recharge_m_per_day: length = ncol
    head_m: length = ncol
    """
    if not params.debug_print_exchange:
        return

    logi(f"MF6 exchange [day={day_index}]: recharge (m/day) = {_format_vector(recharge_m_per_day)}")
    logi(f"MF6 exchange [day={day_index}]: head (m)         = {_format_vector(head_m)}")


def build_simple_mf6_model(
    tot_cells: int,
    total_days: int,
    sim_name: str = "idragra_gw",
    params_path: Optional[Path] = None,
) -> Path:
    """
    Build a simple 1D MODFLOW 6 groundwater model:

    - 1 layer, 1 row, tot_cells columns
    - transient storage
    - 1 stress period per day (total_days)
    - RCH package present (values updated at runtime by IdrAgra coupling)
    """
    p = load_modflow_params(params_path)
    ws = mf6_model_dir()

    # ---------- 1) Create MF6 simulation ----------
    sim = flopy.mf6.MFSimulation(
        sim_name=sim_name,
        version="mf6",
        exe_name="mf6",
        sim_ws=str(ws),
    )

    # ---------- 2) Time discretization (TDIS) ----------
    perioddata = [(1.0, 1, 1.0)] * total_days
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=total_days, perioddata=perioddata)
    logi(f"MF6 builder: nper={total_days} (from IdrAgra total_days)")

    # ---------- 3) Solver (IMS) ----------
    flopy.mf6.ModflowIms(
        sim,
        print_option="SUMMARY",
        complexity="SIMPLE",
        outer_hclose=1e-4,
        outer_maximum=50,
        inner_hclose=1e-4,
        inner_maximum=50,
        linear_acceleration="CG",
    )

    # ---------- 4) GWF model ----------
    gwf = flopy.mf6.ModflowGwf(sim, modelname=sim_name, save_flows=True)

    # ---------- 5) DIS ----------
    nlay, nrow, ncol = 1, 1, tot_cells
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=p.delr,
        delc=p.delc,
        top=p.top_elev,
        botm=p.botm_elev,
    )

    # ---------- 6) Initial conditions ----------
    flopy.mf6.ModflowGwfic(gwf, strt=p.strt_head)

    # ---------- 7) NPF ----------
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=p.icelltype,      # convertible/unconfined
        k=p.k_horiz,
        save_specific_discharge=True,
    )

    # ---------- 8) Storage (STO) ----------
    # Keep these choices hard-coded (simple + stable):
    # - iconvert=1 convertible storage
    # - transient from period 0 onwards
    flopy.mf6.ModflowGwfsto(
        gwf,
        iconvert=1,
        ss=p.ss,
        sy=p.sy,
        transient={0: True},
    )

    # ---------- 9) Recharge (RCH) ----------
    # Always present; values will be updated day-by-day via pymf6.
    cellids = [(0, 0, j) for j in range(ncol)]
    spd0 = [(cid, 0.0) for cid in cellids]
    flopy.mf6.ModflowGwfrch(
        gwf,
        maxbound=len(spd0),
        stress_period_data={0: spd0},
        save_flows=True,
        pname="rch_0",
    )

    # ---------- 10) GHB ----------
    if p.enable_ghb and ncol >= 2:
        left_cell = (0, 0, 0)
        right_cell = (0, 0, ncol - 1)
        ghb_spd = {0: [(left_cell, p.ghb_head, p.ghb_cond), (right_cell, p.ghb_head, p.ghb_cond)]}
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb_spd, save_flows=True, pname="ghb_ends")
    elif p.enable_ghb and ncol == 1:
        # Edge case: single cell model; GHB ends concept doesn't apply well.
        logw("MF6 builder: enable_ghb=T but tot_cells=1; skipping GHB package.")

    # ---------- 11) DRN (surface drain) ----------
    if p.enable_drn:
        drain_elev = p.top_elev
        drn_spd0 = [((0, 0, j), drain_elev, p.drn_cond) for j in range(ncol)]
        flopy.mf6.ModflowGwfdrn(
            gwf,
            maxbound=len(drn_spd0),
            stress_period_data={0: drn_spd0},
            save_flows=True,
            pname="drn_surface",
        )

    # ---------- 12) Output control (hard-coded) ----------
    # You asked to drop configuration; keep a stable default:
    # save heads + budgets for all steps, print heads last.
    headfile = f"{sim_name}.hds"
    budgetfile = f"{sim_name}.cbc"
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=[headfile],
        budget_filerecord=[budgetfile],
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
        printrecord=[("HEAD", "LAST")],
    )

    # ---------- 13) Write input ----------
    logi(f"MF6 builder: writing simulation in {ws}")
    sim.write_simulation()

    # ---------- 14) Ready flag ----------
    ready_flag = ws / MF6_READY_FLAG
    try:
        ready_flag.unlink()
    except FileNotFoundError:
        pass
    ready_flag.write_text("ok", encoding="ascii")
    logi(f"MF6 builder: wrote ready flag {ready_flag}")

    return ws