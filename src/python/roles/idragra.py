# src/python/roles/idragra.py
import os, sys, time, json, array
from cffi import FFI
from pathlib import Path
from common.utils import format_array_for_log
from common.logger import get_fortran_logger, ensure_fortran_argv_registered
from common.coupling import static_info_path, perc_path, perc_ready_path, wt_path, wt_ready_path
from common.mf6_builder import build_simple_mf6_model


_CFFI_ARGV_KEEPALIVE = None  # holds (argv_bufs, c_argv) so GC won't free them

# ---------- paths & environment ----------

def exe_dir() -> Path:
    return Path(sys.executable).resolve().parent

def dll_path() -> Path:
    candidates = [
        Path("C:/msys64/home/Soffi/IdrAgra_v3/idragra.dll"),  # hardcoded full path for debugging
        exe_dir() / "idragra.dll",          # next to the .exe
        Path.cwd() / "IdrAgra_v3" / "idragra.dll",         # current working dir
        Path(sys.executable).parent / "idragra.dll",  # when frozen
    ]
    for p in candidates:
        if p.exists():
            return p
    raise FileNotFoundError("idragra.dll not found in: " + " | ".join(map(str, candidates)))

def sim_root_path_bytes() -> bytes:
    root = exe_dir()
    return str(root).encode("utf-8")

def try_add_search_dirs():
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(exe_dir()))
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
                 double* h_e);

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

def load_header_text() -> str:
    candidates = [
        exe_dir() / "idragra.h",
        exe_dir() / "include" / "idragra.h"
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
    if not so.exists():
        raise FileNotFoundError(f"idragra.dll not found at {so}")
    try_add_search_dirs()
    lib = ffi.dlopen(str(so))
    return ffi, lib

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
        if elapsed == 5:
            logi(f"Waiting for MODFLOW to pass groundwater heads for day {day}...", date=date)

    arr = array.array("d")
    with wt_file.open("rb") as f:
        arr.fromfile(f, n_cells)

    if len(arr) != n_cells: #todo: eventually remove after testing
        loge(f"wt file for day {day} has {len(arr)} cells, expected {n_cells}")

    heads = [float(x) for x in arr]
    return heads

# ---------- main loop ----------
def main():
    start_time = time.time()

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
    idragra.initialize_sim(sim_root_path_bytes())

    # Retrieves some static information about the simulation
    # (passed as pointers [_ptr], then converted as plain values)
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

    mf_heads = [0.0] * tot_cells # todo: replace with actual modflow starting condition

    # Main simulation loop
    for day in range(total_days):

        date = get_date_string(year, doy)

        # Runs IdrAgra for today (cells from 1 to tot_cells, in order)
        # (also sets doy and year to tomorrow's values)
        if needs_modflow_sim:
            heads_ptr = ffi.new("double[]", mf_heads)
            idragra.run_one_day(doy_ptr, year_ptr, tot_cells, heads_ptr)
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
        idragra.get_results(tot_cells, mask, h_irr, h_perc, h_t, h_e)

        # Sends percolation to MODFLOW and receives groundwater heads back
        if needs_modflow_sim:
            perc_today = [float(h_perc[c]) for c in range(tot_cells)]
            p = perc_path(day)
            with p.open("wb") as f:
                arr = array.array("d", perc_today)  # 'd' = C double
                arr.tofile(f)
            perc_ready_path(day).touch()

            mf_heads = _read_heads_for_day(day, tot_cells, logi, logw, loge, date)
#            heads_arr = ffi.new("double[]", mf_heads)
#            idragra.set_wt_heads(tot_cells, heads_arr)
            
            vals = format_array_for_log(mf_heads, max_elems=5, precision=2)
            logi(f"Received water table heads (m): [{vals}] for day {day}", date=date)

    logi("Reached the end of the simulation period")
    idragra.finalize_sim()

    elapsed = time.time() - start_time
    logi(f"It took {elapsed} seconds (includes pauses).")
    logi(f"i.e. {float(elapsed) * 1000.0 / (float(tot_cells) * (float(total_days)/365.25))} ms per cell per year.")
    return 0