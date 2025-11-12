# worker.py
from pathlib import Path
import os, sys, time
from cffi import FFI
import netCDF4

_CFFI_ARGV_KEEPALIVE = None  # holds (argv_bufs, c_argv) so GC won't free them

# ---------- paths & environment ----------

def exe_dir() -> Path:
    return Path(sys.executable).resolve().parent

def dll_path() -> Path:
    candidates = [
        #here / "idragra.dll",               # next to worker.py
        #here.parent / "idragra.dll",        # project root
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
    # repo root in both modes
    root = exe_dir()
    return str(root).encode("utf-8")

def try_add_search_dirs():
    # Make Windows load sibling MinGW deps if any
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(exe_dir()))
        # optional: MSYS2 runtime as a fallback (if you ship dynamic libgfortran/etc.)
        msys_bin = Path(r"C:\msys64\mingw64\bin")
        if msys_bin.exists():
            os.add_dll_directory(str(msys_bin))

# ---------- cffi setup ----------

# Minimal prototypes (kept here as a fallback if header is missing)
# todo: eventually build the .h file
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

# Add logger prototype(s) so Python can log through Fortran
_LOGGER_PROTOS = r"""
void log_emit_c(int level,
                const char* msg,  int msg_len,
                const char* date, int date_len,
                int cell, int lyr_n, int hour);
"""

def load_header_text() -> str:
    # Prefer a real header (single source of truth).
    # In ABI mode cffi can’t #include; we just read the file contents.
    candidates = [
        exe_dir() / "idragra.h",                 # next to EXE
        exe_dir() / "include" / "idragra.h" # repo include/
    ]
    for p in candidates:
        if p.exists():
            txt = p.read_text(encoding="utf-8")
            # cffi in ABI mode tolerates plain prototypes. If your header contains
            # macros/typedefs you can keep them simple or paste only the prototypes here.
            txt += "\n" + _LOGGER_PROTOS  # ensure logger entry is declared
            return txt
    print("WARNING: idragra.h not found; using fallback prototypes.", flush=True)
    return _FALLBACK_PROTOS + "\n" + _LOGGER_PROTOS  # safe fallback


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

# Removes "--as-worker" from the command-line arguments list and makes sure Fortran runtime can access it
def set_gfortran_argv_if_available(ffi, lib) -> None:
    program_name = sys.argv[0]
    rest_of_args = [a for a in sys.argv[1:] if a != "--as-worker"]

    args = [program_name, *rest_of_args]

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
    return buf, len(b), buf  # return buf to keep it alive

def make_log_functions(ffi: FFI, lib):
    def flog(level: int, msg: str,
             date: str | None = None,
             cell: int | None = None,
             lyr_n: int | None = None,
             hour: int | None = None) -> None:
        p_msg, n_msg, keep1 = _ptr_and_len(ffi, msg)
        p_date, n_date, keep2 = _ptr_and_len(ffi, date)
        # keep buffers alive in this scope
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

# ---------- local date helper mirroring Fortran get_date_string ----------

def get_date_string(year: int, in_doy: int) -> str:
    """
    Return ISO date 'YYYY-MM-DD' given Gregorian year and day-of-year (1-based),
    mirroring the Fortran get_date_string implementation (including leap years).
    """
    doy = int(in_doy)
    y = int(year)
    # leap year: divisible by 4, except centuries not divisible by 400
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
    # print("WORKER: starting...", flush=True)

    # During debugging, wait before starting to allow attaching a debugger (and print PID to help finding the process)
    if os.environ.get("IDRAGRA_DBG_WAIT"):
        print(f"WORKER PID: {os.getpid()}", flush=True)
        time.sleep(int(os.environ["IDRAGRA_DBG_WAIT"]))

    ffi, idragra = build_ffi_and_open()

    set_gfortran_argv_if_available(ffi, idragra)

    loge, logw, logi = make_log_functions(ffi, idragra)

    logi("WORKER: starting...")

    # initialize the simulation
    idragra.initialize_sim(sim_root_path_bytes())

    # query sizes
    sim_length  = ffi.new("int*")
    warmup_days = ffi.new("int*")
    tot_cells   = ffi.new("int*")
    idragra.get_sim_info(sim_length, warmup_days, tot_cells)

    doy  = ffi.new("int*")
    year = ffi.new("int*")
    idragra.start_loop(doy, year)

    cells = int(tot_cells[0])

    # running sum (Python side)
    percolation_sum = [0.0] * cells

    total_days = int(sim_length[0] + warmup_days[0])
    for d in range(total_days):

        # every 10 days: report and reset the running sums
        if d % 10 == 0 and cells >= 6:
            date = get_date_string(int(year[0]), int(doy[0]))
            logi(f"Percolation in the last 10 days: {percolation_sum[5]} mm", date=date, cell=6)
            percolation_sum[5] = 0.0

        idragra.run_one_day(doy, year)

        # Prepare output buffers (NULL means "skip" for that output)
        mask   = ffi.NULL                         # or: ffi.new(f"int[{n}]", [1]*n)
        h_irr  = ffi.NULL
        h_perc = ffi.new(f"double[{cells}]")
        h_t    = ffi.NULL
        h_e    = ffi.NULL

        idragra.get_results(cells, mask, h_irr, h_perc, h_t, h_e)

        # Accumulate percolation into the 10-day running sum
        # (copy from the C buffer into Python floats)
        for c in range(cells):
            percolation_sum[c] += float(h_perc[c])

    logi("Reached the end of the simulation period")
    idragra.finalize_sim()

    elapsed = time.time() - start_time
    logi(f"It took {elapsed} seconds (includes pauses).")
    # avoid division by zero
    n_safe = cells if cells > 0 else 1
    # print("i.e.", float(elapsed) * 1000.0 / float(n_safe), "ms per cell per year.", flush=True)
    logi(f"i.e. {float(elapsed) * 1000.0 / float(n_safe)} ms per cell per year.")
    return 0


if __name__ == "__main__":
    sys.exit(main() or 0)