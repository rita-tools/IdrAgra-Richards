from pathlib import Path
import os, ctypes as ct, time, sys

start_time = time.time()
print("WORKER: starting...", flush=True)

HERE = Path(__file__).resolve().parent
DLL_DIR = (HERE / ".." / "release" / "lib").resolve()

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
# ------------------------------------------

sim_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..")).encode("utf-8")

idragra.initialize_sim(sim_path)

sim_length = ct.c_int()
warmup_days = ct.c_int()
tot_cells = ct.c_int()
idragra.get_sim_info(sim_length, warmup_days, tot_cells)

doy = ct.c_int()
year = ct.c_int()
idragra.start_loop(doy, year)

for d in range(sim_length.value + warmup_days.value):
    if (d % 10 == 0):
        print("day of simulation:", d, flush=True)  # flush for visibility
    idragra.run_one_day(ct.byref(doy), ct.byref(year))

print("Reached the end of the simulation period", flush=True)
idragra.finalize_sim()

elapsed = time.time() - start_time
print()
print("It took", elapsed, "seconds (includes pauses).", flush=True)
print("i.e.", float(elapsed) * 1000.0 / float(tot_cells.value), "ms per cell per year.", flush=True)