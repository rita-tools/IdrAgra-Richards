from pathlib import Path
import os, ctypes as ct, time, sys

start_time = time.time()
print("WORKER: starting...", flush=True)

HERE = Path(__file__).resolve().parent
DLL_DIR = (HERE / ".." / ".." / "release").resolve()

# Optional: ensure MinGW DLL path is visible
if hasattr(os, "add_dll_directory") and os.path.isdir(r"C:\msys64\mingw64\bin"):
    os.add_dll_directory(r"C:\msys64\mingw64\bin")

# Load DLL
idragra = ct.CDLL(str(DLL_DIR / "idragra.dll"))

# --- ctypes signatures (same as before) ---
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

sim_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..")).encode("utf-8")

idragra.initialize_sim(sim_path)

sim_length = ct.c_int()
warmup_days = ct.c_int()
tot_cells = ct.c_int()
idragra.get_sim_info(sim_length, warmup_days, tot_cells) # More explicitly, arguments could be written as (ct.byref(sim_length), ct.byref(warmup_days), ct.byref(tot_cells)

doy = ct.c_int()
year = ct.c_int()
idragra.start_loop(doy, year)

for d in range(sim_length.value + warmup_days.value):

    if (d % 10 == 0):
        print("day of simulation:", d, flush=True)  # flush for visibility
        print("Percolation in the last 10 days out of cell 1:", percolation_sum, "mm", flush=True)
        percolation_sum = 0.0

    idragra.run_one_day(ct.byref(doy), ct.byref(year))

    # Returns outputs if they are not set to None; target cells can be restricted using mask.
    h_irr  = None
    h_perc = (ct.c_double * tot_cells.value)()
    h_t    = None
    h_e    = None
    mask   = None # "None" achieves the same result as (c_int * tot_cells.value)(*([1] * tot_cells.value)), i.e., outputs for all cells are filled.
                  # Consider initializing to [0] and setting only control cells to [1]: for cid in control_cells:   mask[cid - 1] = 1
    idragra.get_results(tot_cells.value, mask, h_irr, h_perc, h_t, h_e) # In order: number of cells, mask, irrigation, percolation, transpiration, evaporation (fluxes are in mm)

    percolation_sum = percolation_sum + h_perc[0] # Example: summing percolation out of the first cell

print("Reached the end of the simulation period", flush=True)
idragra.finalize_sim()

elapsed = time.time() - start_time
print()
print("It took", elapsed, "seconds (includes pauses).", flush=True)
print("i.e.", float(elapsed) * 1000.0 / float(tot_cells.value), "ms per cell per year.", flush=True)