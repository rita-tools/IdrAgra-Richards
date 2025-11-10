# worker.py
from pathlib import Path
import os, sys, time
from cffi import FFI

_CFFI_ARGV_KEEPALIVE = None  # holds (argv_bufs, c_argv) so GC won't free them

# ---------- paths & environment ----------

def exe_dir() -> Path:
    return Path(sys.executable).resolve().parent

def dll_path() -> Path:
    base = exe_dir()
    return base / "idragra.dll"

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
            return txt
    print("WARNING: idragra.h not found; using fallback prototypes.", flush=True)
    return _FALLBACK_PROTOS  # safe fallback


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

# ---------- main loop ----------

def main():
    start_time = time.time()
    print("WORKER: starting...", flush=True)

    ffi, idragra = build_ffi_and_open()
    set_gfortran_argv_if_available(ffi, idragra)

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

    n = int(tot_cells[0])

    # running sum (Python side)
    percolation_sum = [0.0] * n

    total_days = int(sim_length[0] + warmup_days[0])
    for d in range(total_days):

        # every 10 days: report and reset the running sums
        if d % 10 == 0 and d > 0:
            print("day of simulation:", d, flush=True)
            # print only for cell 6 (index 5) as in your test
            if 5 < n:
                print(f"Percolation in the last 10 days (cell 6): {percolation_sum[5]} mm", flush=True)
                percolation_sum[5] = 0.0

        idragra.run_one_day(doy, year)

        # Prepare output buffers (NULL means "skip" for that output)
        mask   = ffi.NULL                         # or: ffi.new(f"int[{n}]", [1]*n)
        h_irr  = ffi.NULL
        h_perc = ffi.new(f"double[{n}]")
        h_t    = ffi.NULL
        h_e    = ffi.NULL

        idragra.get_results(n, mask, h_irr, h_perc, h_t, h_e)

        # Accumulate percolation into the 10-day running sum
        # (copy from the C buffer into Python floats)
        for c in range(n):
            percolation_sum[c] += float(h_perc[c])

    print("Reached the end of the simulation period", flush=True)
    idragra.finalize_sim()

    elapsed = time.time() - start_time
    print()
    print("It took", elapsed, "seconds (includes pauses).", flush=True)
    # avoid division by zero
    n_safe = n if n > 0 else 1
    print("i.e.", float(elapsed) * 1000.0 / float(n_safe), "ms per cell per year.", flush=True)
    return 0

if __name__ == "__main__":
    sys.exit(main() or 0)