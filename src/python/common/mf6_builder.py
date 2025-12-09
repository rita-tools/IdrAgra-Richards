from __future__ import annotations
from common.logger import get_fortran_logger, ensure_fortran_argv_registered
from common.tempdirs import mf6_model_dir
from pathlib import Path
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


def build_simple_mf6_model(
    tot_cells: int,
    total_days: int,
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

    # ---------- 10) Lateral outflow at ends (GHB) ----------
    # Two general-head boundaries: left and right end cells.
    #
    # Reference head ~ initial water table (5 m).
    # Conductance chosen to allow decent lateral leakage; you can tune this.
    ghb_head = 5.0

    left_cell  = (0, 0, 0)
    right_cell = (0, 0, ncol - 1)

    # Very rough conductance estimate: C ≈ K * A / L
    # K = 10 m/d,
    # thickness = 10 m, vertical extent = 100 m, A ≈ 10 * 100 = 1000 m²,
    # L ≈ 50 m (distance between cell center and boundary) 
    # → C ≈ 200 m²/d
    ghb_cond = 200.0

    ghb_spd = {
        0: [
            (left_cell,  ghb_head, ghb_cond),
            (right_cell, ghb_head, ghb_cond),
        ]
    }

    flopy.mf6.ModflowGwfghb(
        gwf,
        stress_period_data=ghb_spd,
        save_flows=True,
        pname="ghb_ends",
    )

    # ---------- 11) Surface drain to remove excess head (DRN) ----------
    # One drain per column, at the soil surface (top). Drains only when
    # head > drain_elev, with flux = cond * (h - drain_elev).
    drain_elev = top    # Drains whenever head > top (i.e. water above soil surface)
    drain_cond = 1000.0      # strong drainage to clamp heads near surface

    drn_spd0 = [
        ((0, 0, j), drain_elev, drain_cond)
        for j in range(ncol)
    ]

    flopy.mf6.ModflowGwfdrn(
        gwf,
        maxbound=len(drn_spd0),
        stress_period_data={0: drn_spd0},
        save_flows=True,
        pname="drn_surface",
    )

    # ---------- 12) Output control (OC) ----------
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

    # ---------- 13) Write all MF6 input files ----------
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