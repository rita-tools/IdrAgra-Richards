from pathlib import Path
import os, ctypes as ct

HERE = Path(__file__).resolve().parent
DLL_DIR = (HERE / ".." / "release" / "lib").resolve()

# Makes sure that os has access to mingw64/bin [Is this needed to access the ctypes-cdll library?]
_mingw = None
if hasattr(os, "add_dll_directory") and os.path.isdir(r"C:\msys64\mingw64\bin"):
    _mingw = os.add_dll_directory(r"C:\msys64\mingw64\bin")

# Loads the idragra library specifying that it follows the C calling convention
idragra = ct.CDLL(str(DLL_DIR / "idragra.dll"))


# Defines the types of all arguments exchanged with the idragra procedures
idragra.initialize_sim.argtypes = [ct.c_char_p]
idragra.initialize_sim.restype  = None  # or ct.c_int if you return error codes

idragra.get_sim_info.argtypes = [ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
idragra.get_sim_info.restype  = None

idragra.start_loop.argtypes = [ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
idragra.start_loop.restype  = None

idragra.run_one_day.argtypes = [ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
idragra.run_one_day.restype  = None


sim_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "inputs")).encode("utf-8") # encode allows to go from a c string to a python string

try:
    idragra.initialize_sim(sim_path)
except OSError as e:
    print("Couldn't load/call initialize_sim:", e)
    raise

sim_length = ct.c_int()
warmup_days = ct.c_int()
idragra.get_sim_info(sim_length, warmup_days)

doy = ct.c_int()
year = ct.c_int()
idragra.start_loop(doy, year)

for d in range(sim_length.value + warmup_days.value):
    if (d%10 == 0):
        print("day of simulation:", d)
    idragra.run_one_day(ct.byref(doy), ct.byref(year))

print("Reached the end of the simulation period")