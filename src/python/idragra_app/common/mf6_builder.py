from __future__ import annotations
from idragra_app.common.logger import get_fortran_logger, ensure_fortran_argv_registered
from pathlib import Path
import shutil
import sys

import flopy

MF6_READY_FLAG = "mf6_ready.flag"
MF6_OUTPUT_SUFFIXES = {".cbc", ".hds", ".lst", ".list"}  # extend if needed
loge, logw, logi = get_fortran_logger()
ensure_fortran_argv_registered()

def exe_dir() -> Path:
    """
    Directory where the running EXE / python interpreter lives.
    Duplicated here to avoid circular imports.
    """
    return Path(sys.executable).resolve().parent


def mf6_model_dir() -> Path:
    """
    Directory where the MF6 input files (mfsim.nam etc.) live.
    """
    d = exe_dir() / "mf6_model"
    d.mkdir(exist_ok=True)
    return d


def build_simple_mf6_model(
    tot_cells: int,
    total_days: int,
    overwrite: bool = True,
    sim_name: str = "idragra_gw",
) -> Path:
    """
    Build a very simple 1D MODFLOW 6 groundwater model:

    - 1 layer, 1 row, `tot_cells` columns
    - transient (storage active)
    - one stress period per day (total_days)
    - recharge package with one cell per column, initialized with 0 recharge

    Returns the workspace folder that contains mfsim.nam.
    """
    ws = mf6_model_dir()

    # Optional: remove old input so we don't accidentally keep stale grids
    if overwrite:
        for item in ws.iterdir():

            if item.is_dir():
                try:
                    shutil.rmtree(item)
                except PermissionError as e:
                    logw(f"Could not remove directory {item}: {e}; leaving it.")
            else:
                # Skip typical MF6 output files that can be locked by a running sim
                if item.suffix.lower() in MF6_OUTPUT_SUFFIXES:
                    logw(f"Leaving existing MF6 output file {item}")
                    continue
                try:
                    item.unlink()
                except PermissionError as e:
                    logw(f"Could not delete {item}: {e}; leaving it.")


    # ---------- 1) Create MF6 simulation ----------
    sim = flopy.mf6.MFSimulation(
        sim_name=sim_name,
        version="mf6",
        exe_name="mf6",      # only used if you run mf6.exe via FloPy
        sim_ws=str(ws),
    )

    # ---------- 2) Time discretization (TDIS) ----------
    # One stress period per IdrAgra day, each 1 day long, 1 time step
    perioddata = [(1.0, 1, 1.0)] * total_days  # (perlen, nstp, tsmult)

    flopy.mf6.ModflowTdis(
        sim,
        time_units="DAYS",
        nper=total_days,
        perioddata=perioddata,
    )
    logi(f"MF6 builder: nper={total_days} (from IdrAgra total_days)")

    # ---------- 3) Solver (IMS) ----------
    # Simple, robust defaults; you can tweak tolerances later.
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

    # ---------- 4) GWF model container ----------
    gwf = flopy.mf6.ModflowGwf(
        sim,
        modelname=sim_name,
        save_flows=True,
    )

    # ---------- 5) Spatial discretization (DIS) ----------
    # 1D line of cells: 1 layer, 1 row, tot_cells columns
    nlay, nrow, ncol = 1, 1, tot_cells
    delr, delc = 100.0, 100.0  # arbitrary horizontal size [m]
    top, botm = 10.0, 0.0      # top and bottom elevation [m]

    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
    )

    # ---------- 6) Initial conditions (IC) ----------
    # Start with 5 m head everywhere
    flopy.mf6.ModflowGwfic(
        gwf,
        strt=5.0,
    )

    # ---------- 7) Hydraulic properties (NPF) ----------
    # Simple homogeneous aquifer, unconfined (icelltype=1).
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=1,          # convertible (unconfined) cells
        k=10.0,               # horizontal hydraulic conductivity [m/day]
        save_specific_discharge=True,
    )

    # ---------- 8) Storage (STO) – make the model transient ----------
    # Storage controls how heads change over time. We tell MF6 that
    # *all* stress periods are transient.
    flopy.mf6.ModflowGwfsto(
        gwf,
        iconvert=1,          # convertible storage
        ss=1e-5,             # specific storage [1/m]
        sy=0.1,              # specific yield [-]
        transient={0: True}, # from period 0 onward: transient
    )

    # ---------- 9) Recharge (RCH) ----------
    # We define one recharge cell per column, with initial value 0.0.
    # Later, pymf6 will modify these values *in memory* each day.
    cellids = [(0, 0, j) for j in range(ncol)]  # (k, i, j)
    spd0 = [(cid, 0.0) for cid in cellids]      # (cellid, recharge)

    flopy.mf6.ModflowGwfrch(
        gwf,
        maxbound=len(spd0),
        stress_period_data={0: spd0},  # MF6 will reuse this structure
        save_flows=True,
        pname="rch_0",                 # this is what pymf6 will see
    )

    # ---------- 10) Output control (OC) ----------
    headfile = f"{sim_name}.hds"
    budgetfile = f"{sim_name}.cbc"
    saverecord = [("HEAD", "ALL"), ("BUDGET", "ALL")]
    printrecord = [("HEAD", "LAST")]

    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=[headfile],
        budget_filerecord=[budgetfile],
        saverecord=saverecord,
        printrecord=printrecord,
    )

    # ---------- 11) Write all MF6 input files ----------
    logi(f"MF6 builder: writing simulation in {ws}")
    sim.write_simulation()

    # ---------- 12) Writes the ready flag for the worker process ----------
    ready_flag = ws / MF6_READY_FLAG
    try:
        ready_flag.unlink()
    except FileNotFoundError:
        pass
    ready_flag.write_text("ok", encoding="ascii")
    logi(f"MF6 builder: wrote ready flag {ready_flag}")

    return ws