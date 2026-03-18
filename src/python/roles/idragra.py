# roles/idragra.py

import os, sys, time, json, array
from cffi import FFI
from pathlib import Path
import csv

from common.runtime_paths import ensure_cwd, desired_cwd, exe_dir, is_frozen, bundle_dir
from common.logger import get_fortran_logger, ensure_fortran_argv_registered
from common.coupling import static_info_path, perc_path, perc_ready_path, wt_path, wt_ready_path
from common.mf6_builder import build_simple_mf6_model
from common.mf6_params_reader import load_modflow_params

_CFFI_ARGV_KEEPALIVE = None  # holds (argv_bufs, c_argv) so GC won't free them

# ---------- paths & environment ----------

def _dll_candidates() -> list[Path]:
    """
    Search order:
      1) explicit override via env var
      2) frozen/exe-adjacent
      3) project working dir (dev)
      4) a couple legacy fallbacks
    """
    env = os.environ.get("IDRAGRA_DLL")
    cands: list[Path] = []
    if env:
        cands.append(Path(env))

    bundled = bundle_dir()
    if bundled is not None:
        cands.append(bundled / "idragra.dll")

    # Where the "app" lives (exe folder when frozen, launch cwd when dev)
    app_root = desired_cwd()

    cands += [
        exe_dir() / "idragra.dll",                 # next to exe / python interpreter
        app_root / "idragra.dll",                  # directly in desired cwd
        app_root / "IdrAgra_v3" / "idragra.dll",   # dev layout you showed
    ]

    # Your hardcoded debug path can still live behind an env var if you want:
    dbg = os.environ.get("IDRAGRA_DLL_DEBUG_PATH")
    if dbg:
        cands.insert(1, Path(dbg))

    return cands

def dll_path() -> Path:
    candidates = _dll_candidates()
    for p in candidates:
        if p.exists():
            return p
    raise FileNotFoundError("idragra.dll not found in: " + " | ".join(map(str, candidates)))

def try_add_search_dirs():
    # Only relevant on Windows where dependent DLL search paths can bite.
    if hasattr(os, "add_dll_directory"):
        bundled = bundle_dir()
        if bundled is not None and bundled.exists():
            os.add_dll_directory(str(bundled))

        # Always add exe_dir (frozen: exe folder; dev: env python folder)
        os.add_dll_directory(str(exe_dir()))

        # Also add desired_cwd (dev: where you launched from; frozen: same as exe_dir anyway)
        os.add_dll_directory(str(desired_cwd()))

        # Keep your msys fallback
        msys_bin = Path(r"C:\msys64\mingw64\bin")
        if msys_bin.exists():
            os.add_dll_directory(str(msys_bin))


# ---------- cffi setup ----------

# todo: eventually move protos to a dedicated .h file
_FALLBACK_PROTOS = r"""
void initialize_sim(const char* sim_root);
void get_sim_info(int* sim_length_days, int* warmup_days, int* tot_cells, _Bool* needs_modflow_sim);
void start_loop(int* doy, int* year);
void run_one_day(int* doy, int* year, int tot_cells, double* wtable_modflow);
void finalize_sim(void);
const char* last_error(void);

void get_results(int tot_cells,
                 const int* mask,
                 double* h_irr,
                 double* h_perc,
                 double* h_t,
                 double* h_e,
                 double* h_capr);


/* Optional libgfortran symbols (toolchain dependent) */
void _gfortran_set_args(int, char**);
void __gfortran_set_args(int, char**);
"""

_LOGGER_PROTOS = r"""
void log_emit_c(int level,
                const char* msg,  int msg_len,
                const char* date, int date_len,
                int cell, int lyr_n, int hour);
"""

# Search in both exe_dir and desired_cwd, because in dev exe_dir is pixi/venv python dir.
def load_header_text() -> str:
    roots = [exe_dir(), desired_cwd()]
    candidates: list[Path] = []
    for r in roots:
        candidates += [
            r / "idragra.h",
            r / "include" / "idragra.h",
            r / "IdrAgra_v3" / "idragra.h",
            r / "IdrAgra_v3" / "include" / "idragra.h",
        ]

    for p in candidates:
        if p.exists():
            txt = p.read_text(encoding="utf-8")
            txt += "\n" + _LOGGER_PROTOS
            return txt

    print("WARNING: idragra.h not found; using fallback prototypes. %PS: this is the intended way for now!",) # todo: to be able to use logw() here, consider creating simple python only logi/logw/loge that are then upgraded after cffi load to call fortran logger
                                                                                                              # alternatively, consider loading the cffi earlier, i.e. in the parent.py
    return _FALLBACK_PROTOS + "\n" + _LOGGER_PROTOS

def build_ffi_and_open() -> tuple[FFI, any]:
    hdr = load_header_text()
    ffi = FFI()
    ffi.cdef(hdr)

    so = dll_path()
    try_add_search_dirs()
    lib = ffi.dlopen(str(so))
    return ffi, lib

# ---------- command line arguments ----------

# Removes "--as-worker" and role flags from the list of command line arguments and makes sure Fortran runtime can access it
def set_gfortran_argv_if_available(ffi, lib) -> None:
    program_name = sys.argv[0]
    rest = []
    skip_next = False
    for a in sys.argv[1:]:
        if skip_next:
            skip_next = False
            continue
        if a in ("--as-worker",):
            continue
        if a == "--role":
            skip_next = True
            continue
        rest.append(a)
    args = [program_name, *rest]
    argv_bufs = [ffi.new("char[]", a.encode("utf-8")) for a in args]
    c_argv    = ffi.new("char*[]", argv_bufs)
    argc      = len(argv_bufs)
    for sym in ("_gfortran_set_args", "__gfortran_set_args"):
        func = getattr(lib, sym, None)
        if func is not None:
            func(argc, c_argv)
            global _CFFI_ARGV_KEEPALIVE
            _CFFI_ARGV_KEEPALIVE = (argv_bufs, c_argv)
            break


# ---------- python→fortran logger helpers ----------

INT_SENTINEL = -2147483648  # INT_MIN for 32-bit c_int

def _ptr_and_len(ffi: FFI, s: str | None):
    if not s:
        return ffi.NULL, 0, None
    b = s.encode("utf-8", errors="replace")
    buf = ffi.new("char[]", b)
    return buf, len(b), buf

def make_log_functions(ffi: FFI, lib):
    def flog(level: int, msg: str,
             date: str | None = None,
             cell: int | None = None,
             lyr_n: int | None = None,
             hour: int | None = None) -> None:
        p_msg, n_msg, keep1 = _ptr_and_len(ffi, msg)
        p_date, n_date, keep2 = _ptr_and_len(ffi, date)
        _ = (keep1, keep2)
        lib.log_emit_c(
            int(level),
            p_msg, int(n_msg),
            p_date, int(n_date),
            int(cell if cell is not None else INT_SENTINEL),
            int(lyr_n if lyr_n is not None else INT_SENTINEL),
            int(hour if hour is not None else INT_SENTINEL),
        )
    def loge(msg: str, **kw): flog(0, msg, **kw)
    def logw(msg: str, **kw): flog(1, msg, **kw)
    def logi(msg: str, **kw): flog(2, msg, **kw)
    return loge, logw, logi


# ---------- local helpers ----------

# Converts year and doy to "YYYY-MM-DD" string
def get_date_string(year: int, in_doy: int) -> str:
    doy = int(in_doy)
    y = int(year)
    is_leap = (y % 4 == 0) and ((y % 100 != 0) or (y % 400 == 0))
    dim = [31, 29 if is_leap else 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    m = 1
    while m <= 12 and doy > dim[m - 1]:
        doy -= dim[m - 1]
        m += 1
    d = doy if doy > 0 else 1
    return f"{y:04d}-{m:02d}-{d:02d}"

# Waits for the Modflow process to pass data; prints a message if this is taking a while
def _read_heads_for_day(day: int, n_cells: int, logi, logw, loge, date) -> list[float]:
    ready = wt_ready_path(day)
    wt_file = wt_path(day)

    elapsed = 0
    while not ready.exists():
        time.sleep(0.001)
        elapsed += 0.001
        if elapsed >= 5.0:
            logi(f"Waiting for MODFLOW to pass groundwater heads for day {day}...", date=date)
            elapsed = 0.0

    arr = array.array("d")
    with wt_file.open("rb") as f:
        arr.fromfile(f, n_cells)

    if len(arr) != n_cells: #todo: eventually remove after testing
        loge(f"wt file for day {day} has {len(arr)} cells, expected {n_cells}")

    heads = [float(x) for x in arr]
    return heads

# -------------todo: move to dedicated output module ---------------

def print_wt_output(cell: int, doy: int, wtable_z: float, h_perc: float, h_capr: float) -> None:
    """
    Append one row to a per-cell CSV:
      Output/wt_cell_XXXXX.csv

    Args:
      cell: 0-based cell index (Python)
      doy:  day-of-year (int)
      wtable_z: water table depth (or head/depth you pass)
      h_perc: percolation for this cell (same units as your model output)
      h_capr: capillary rise for this cell
    """
    out_dir = Path("Output")
    out_dir.mkdir(parents=True, exist_ok=True)

    # Write filenames as 1-based for readability
    p = out_dir / f"wt_cell_{cell+1:05d}.csv"
    is_new = not p.exists()

    with p.open("a", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter=";")
        if is_new:
            w.writerow(["doy", "wtable_z", "h_perc", "h_capr"])
        w.writerow([int(doy), float(wtable_z), float(h_perc), float(h_capr)])


# ---------- main loop ----------
def main():
    start_time = time.time()

    # Sets process cwd to desired_cwd() and returns it.
    sim_root = ensure_cwd()

    # While debugging, gives the user time to attach the debugger to the process.
    # Note that setting breakpoints before this point might mess with the attach procedure.
    if os.environ.get("IDRAGRA_DBG_WAIT"):
        print(f"IDRAGRA PID: {os.getpid()}", flush=True)
        time.sleep(int(os.environ["IDRAGRA_DBG_WAIT"]))

    ffi, idragra = build_ffi_and_open()
    set_gfortran_argv_if_available(ffi, idragra)
    ensure_fortran_argv_registered(ffi=ffi, lib=idragra)

    loge, logw, logi = get_fortran_logger(lib=idragra, ffi=ffi)
    logi("idragra.py is now using the mod_logger.f90 logging subroutines.")

    logi("Calling mod_interop_init.f90 from idragra.py...")

    # os.fspath() keeps Path/str handling clean.
    sim_root_c = ffi.new("char[]", os.fsencode(os.fspath(sim_root)))
    idragra.initialize_sim(sim_root_c)

    # Retrieves some static information about the simulation
    # (passed as pointers [_ptr], then converted as plain values)
    # todo: eventually clean this main up, by having each function being a line only (calling an helper?)
    print("")
    logi("Retrieving simulation info [fortran --> python]...")
    sim_length_ptr        = ffi.new("int*")
    warmup_days_ptr       = ffi.new("int*")
    tot_cells_ptr         = ffi.new("int*")
    needs_modflow_sim_ptr = ffi.new("_Bool*")
    idragra.get_sim_info(sim_length_ptr, warmup_days_ptr, tot_cells_ptr, needs_modflow_sim_ptr)
    sim_length        = int(sim_length_ptr[0])
    warmup_days       = int(warmup_days_ptr[0])
    tot_cells         = int(tot_cells_ptr[0])
    needs_modflow_sim = bool(needs_modflow_sim_ptr[0])
    logi("Simulation info retrieved!")
    print("")

    total_days = sim_length + warmup_days

    # Sets up Modflow simulation if needed
    if needs_modflow_sim:
        mf6_ws = build_simple_mf6_model(tot_cells, total_days)
        logi(f"Built MF6 model in {mf6_ws}")
        static_info = {
            "tot_cells": tot_cells,
            "sim_length_days": sim_length,
            "warmup_days": warmup_days,
            "total_days": total_days,
        }
        mf6p = load_modflow_params()
        wtable0 = max(mf6p.top_elev - mf6p.strt_head, 0.0) # water table's depth below soil surface (positive)
        wtable_z = [wtable0] * tot_cells
    else:
        static_info = {"shutdown_modflow": True}
    sip = static_info_path()
    sip.write_text(json.dumps(static_info), encoding="utf-8")


    # todo: can this be merged with get_sim_info?
    doy_ptr  = ffi.new("int*")
    year_ptr = ffi.new("int*")
    idragra.start_loop(doy_ptr, year_ptr)
    doy = int(doy_ptr[0])
    year = int(year_ptr[0])


    # Main simulation loop
    for day in range(total_days):

        date = get_date_string(year, doy)

        # Runs IdrAgra for today (cells from 1 to tot_cells, in order)
        # (also sets doy and year to tomorrow's values)
        if needs_modflow_sim:
            wtable_z_ptr = ffi.new("double[]", wtable_z)
            idragra.run_one_day(doy_ptr, year_ptr, tot_cells, wtable_z_ptr)
        else:
            idragra.run_one_day(doy_ptr, year_ptr, tot_cells, ffi.NULL)

        doy = int(doy_ptr[0])
        year = int(year_ptr[0])

        # Receives some outputs from the fortran part
        mask   = ffi.NULL
        h_irr  = ffi.NULL
        h_perc = ffi.new(f"double[{tot_cells}]")
        h_t    = ffi.NULL
        h_e    = ffi.NULL
        h_capr = ffi.new(f"double[{tot_cells}]")
        idragra.get_results(tot_cells, mask, h_irr, h_perc, h_t, h_e, h_capr)

        # Sends percolation to MODFLOW and receives groundwater heads back
        if needs_modflow_sim:
            perc_today = [float(h_perc[c]) for c in range(tot_cells)]
            capr_today = [float(h_capr[c]) for c in range(tot_cells)]
            net_recharge = [p - cr for p, cr in zip(perc_today, capr_today)]

            p = perc_path(day)
            with p.open("wb") as f:
                arr = array.array("d", net_recharge) # 'd' = C double
                arr.tofile(f)
            perc_ready_path(day).touch()

            wtable_z = _read_heads_for_day(day, tot_cells, logi, logw, loge, date)

            c = 3
            print_wt_output(c, doy, wtable_z[c], float(h_perc[c]), float(h_capr[c]))

    logi("Reached the end of the simulation period")
    idragra.finalize_sim()

    elapsed = time.time() - start_time
    logi(f"It took {elapsed} seconds (includes pauses).")
    logi(f"i.e. {float(elapsed) * 1000.0 / (float(tot_cells) * (float(total_days)/365.25))} ms per cell per year.")
    return 0
