# src/python/idragra_app/roles/idragra.py
from pathlib import Path
import os, sys, time
from cffi import FFI
from idragra_app.common.fortran_log import get_fortran_logger

_CFFI_ARGV_KEEPALIVE = None  # holds (argv_bufs, c_argv) so GC won't free them

loge, logw, logi = get_fortran_logger()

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

_FALLBACK_PROTOS = r"""
void initialize_sim(const char* sim_root);
void get_sim_info(int* sim_length_days, int* warmup_days, int* tot_cells);
void start_loop(int* doy, int* year);
void run_one_day(int* doy, int* year);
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
    print("WARNING: idragra.h not found; using fallback prototypes.", flush=True)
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

# Removes "--as-worker" and role flags from argv and makes sure Fortran runtime can access it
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

# ---------- local date helper ----------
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

# ---------- main loop ----------
def main():
    start_time = time.time()

    if os.environ.get("IDRAGRA_DBG_WAIT"):
        print(f"IDRAGRA PID: {os.getpid()}", flush=True)
        time.sleep(int(os.environ["IDRAGRA_DBG_WAIT"]))

    ffi, idragra = build_ffi_and_open()
    set_gfortran_argv_if_available(ffi, idragra)
    loge, logw, logi = make_log_functions(ffi, idragra)
    logi("IDRAGRA: starting...")

    idragra.initialize_sim(sim_root_path_bytes())

    sim_length  = ffi.new("int*")
    warmup_days = ffi.new("int*")
    tot_cells   = ffi.new("int*")
    idragra.get_sim_info(sim_length, warmup_days, tot_cells)

    doy  = ffi.new("int*")
    year = ffi.new("int*")
    idragra.start_loop(doy, year)

    n = int(tot_cells[0])
    percolation_sum = [0.0] * n

    total_days = int(sim_length[0] + warmup_days[0])
    for d in range(total_days):
        if d % 10 == 0 and n >= 6:
            date = get_date_string(int(year[0]), int(doy[0]))
            logi(f"Percolation in the last 10 days: {percolation_sum[5]} mm", date=date, cell=6)
            percolation_sum[5] = 0.0

        idragra.run_one_day(doy, year)

        mask   = ffi.NULL
        h_irr  = ffi.NULL
        h_perc = ffi.new(f"double[{n}]")
        h_t    = ffi.NULL
        h_e    = ffi.NULL

        idragra.get_results(n, mask, h_irr, h_perc, h_t, h_e)
        for c in range(n):
            percolation_sum[c] += float(h_perc[c])

    logi("Reached the end of the simulation period")
    idragra.finalize_sim()

    elapsed = time.time() - start_time
    logi(f"It took {elapsed} seconds (includes pauses).")
    n_safe = n if n > 0 else 1
    logi(f"i.e. {float(elapsed) * 1000.0 / float(n_safe)} ms per cell per year.")
    return 0
