from pathlib import Path
import os, ctypes as ct, sys, time

def is_frozen():
    return getattr(sys, "frozen", False)

def project_root() -> Path:
    # src/python/idragra_app/worker.py -> parents[3] = repo root
    return Path(__file__).resolve().parents[3]

def dll_dir() -> Path:
    return Path(sys.executable).parent if is_frozen() else project_root() / "release"

def sim_root_path() -> bytes:
    # repo root in both modes
    root = Path(sys.executable).parent.parent if is_frozen() else project_root()
    return str(root).encode("utf-8")

# Allows passing command line arguments to Fortran code
def set_gfortran_argv(idragra):
    # Build argc/argv for libgfortran
    argv_bytes = [s.encode("utf-8") for s in sys.argv]
    argc = ct.c_int(len(argv_bytes))
    argv = (ct.c_char_p * len(argv_bytes))(*argv_bytes)

    # Try both common symbol names (toolchain-dependent)
    for name in ("_gfortran_set_args", "__gfortran_set_args"):
        try:
            setter = getattr(idragra, name)
            setter.argtypes = (ct.c_int, ct.POINTER(ct.c_char_p))
            setter.restype = None
            setter(argc, argv)
            # keeps `argv` alive until after Fortran init
            idragra.__argv_keepalive = argv
            return
        except AttributeError:
            pass
    raise RuntimeError("Could not find _gfortran_set_args / __gfortran_set_args in the DLL")

def load_idragra():
    d = dll_dir()
    p = d / "idragra.dll"
    if not p.exists():
        raise FileNotFoundError(f"idragra.dll not found at {p}")

    # Always add the release dir so sibling deps (if any) are visible
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(d))

    try:
        return ct.CDLL(str(p))
    except OSError as e1:
        # Debug fallback: also try MSYS2 runtime dir, then retry
        msys_bin = Path(r"C:\msys64\mingw64\bin")
        if msys_bin.exists() and hasattr(os, "add_dll_directory"):
            os.add_dll_directory(str(msys_bin))
            try:
                return ct.CDLL(str(p))
            except OSError as e2:
                raise RuntimeError(
                    f"Failed to load {p}\n"
                    f"First error: {e1}\n"
                    f"Retry after adding {msys_bin}: {e2}"
                )
        raise RuntimeError(f"Failed to load {p}: {e1}")

def main():
    start_time = time.time()
    print("WORKER: starting...", flush=True)

    idragra = load_idragra()

    # Make command line arguments visible to the fortran code
    set_gfortran_argv(idragra)

    # --- ctypes signatures  ---
    idragra.initialize_sim.argtypes = [ct.c_char_p]
    idragra.initialize_sim.restype  = None

    idragra.get_sim_info.argtypes = [ct.POINTER(ct.c_int), ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
    idragra.get_sim_info.restype  = None

    idragra.start_loop.argtypes = [ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
    idragra.start_loop.restype  = None

    idragra.run_one_day.argtypes = [ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
    idragra.run_one_day.restype  = None

    idragra.get_results.argtypes = [ct.c_int,                ct.POINTER(ct.c_int),    ct.POINTER(ct.c_double),
                                    ct.POINTER(ct.c_double), ct.POINTER(ct.c_double), ct.POINTER(ct.c_double)]
    idragra.get_results.restype  = None
    # ------------------------------------------

    # Choose a sim_path (repo root by default; change if your Fortran expects elsewhere)
    sim_path = sim_root_path()
    idragra.initialize_sim(sim_path)

    sim_length  = ct.c_int()
    warmup_days = ct.c_int()
    tot_cells   = ct.c_int()
    idragra.get_sim_info(ct.byref(sim_length), ct.byref(warmup_days), ct.byref(tot_cells))

    doy  = ct.c_int()
    year = ct.c_int()
    idragra.start_loop(ct.byref(doy), ct.byref(year))

    n = tot_cells.value
    percolation_sum = (ct.c_double * n)()  # zero-initialized array of length n

    for d in range(sim_length.value + warmup_days.value):

        # every 10 days: report and reset the running sums
        if d % 10 == 0 and d > 0:
            print("day of simulation:", d, flush=True)
            for cell in range(n):
                if cell == 5: # only print for cell 6 for testing
                    print(f"Percolation in the last 10 days (cell {cell+1}): {percolation_sum[cell]} mm", flush=True)
                    percolation_sum[cell] = 0.0

        idragra.run_one_day(ct.byref(doy), ct.byref(year))

        # Prepare output buffers (None means "skip" for that output)
        h_irr  = None
        h_perc = (ct.c_double * n)()
        h_t    = None
        h_e    = None
        mask   = None  # or (ct.c_int * n)(*([1]*n)) to restrict cells

        # Fill h_perc (per-cell percolation for this day)
        idragra.get_results(n, mask, h_irr, h_perc, h_t, h_e)

        # Accumulate percolation into the 10-day running sum
        for c in range(n):
            percolation_sum[c] += h_perc[c]


    print("Reached the end of the simulation period", flush=True)
    idragra.finalize_sim()

    elapsed = time.time() - start_time
    print()
    print("It took", elapsed, "seconds (includes pauses).", flush=True)
    print("i.e.", float(elapsed) * 1000.0 / float(tot_cells.value), "ms per cell per year.", flush=True)
    return 0

if __name__ == "__main__":
    sys.exit(main() or 0)