from pathlib import Path
import os, ctypes as ct, time, threading, sys

start_time = time.time()
print("Starting IdrAgra simulation...")

# ---------- Output/error redirection to both console and log.txt ----------

# Reads from src_fd and write to both dst_fd (original console) and file_obj
def redirect_logs(source, dest_console, dest_file):
    with os.fdopen(source, "rb", closefd=True) as r:
        while True:
            chunk = r.read(4096) # Reads in chunks of (up to) 4KB (consider increasing to 16384 or 32768 to reduce calls)
            if not chunk: # if there is nothing more to read, exit
                break
            os.write(dest_console, chunk) # Writes to original console
            dest_file.write(chunk)        # Writes to log file
            dest_file.flush()             # CHANGED: ensure prompt writes show up & file not empty

# Opens the log file in binary mode, replacing it if already existing
log = open("log.txt", "wb")

# Takes note of the original "standard output file descriptor" (used to write to console)
std_out_fd = os.dup(1)
print("test1")
# Creates a pipe (read and write ends are chosen automatically between available fds [i.e. could be 3 and 4])
read_out, write_out = os.pipe()
print("test1")
# Replaces the default write end of the pipe to fd 1 (standard output)
os.dup2(write_out, 1)
os.close(write_out)

# Creates a thread that reads from the pipe and forwards to both original stdout and log file:
t1 = threading.Thread(target=redirect_logs, args=(read_out, std_out_fd, log), daemon=False)  # CHANGED: non-daemon
t1.start()  # <-- start the forwarder BEFORE rebinding/printing

# Does the same for standard error:
std_err_fd = os.dup(2)
read_err, write_err = os.pipe()
os.dup2(write_err, 2)
os.close(write_err)
t2 = threading.Thread(target=redirect_logs, args=(read_err, std_err_fd, log), daemon=False)  # CHANGED: non-daemon
t2.start()  # <-- start the forwarder BEFORE rebinding/printing

# Rebind Python's high-level streams to the new fd 1/2 so print() goes into the pipes
# sys.stdout = os.fdopen(1, mode="w", buffering=1, encoding="utf-8", errors="replace", closefd=False)
# sys.stderr = os.fdopen(2, mode="w", buffering=1, encoding="utf-8", errors="replace", closefd=False)

os.write(1, b"[TEE READY on stdout]\n")
os.write(2, b"[TEE READY on stderr]\n")
# --------------------------------------------------------------------------

HERE = Path(__file__).resolve().parent
DLL_DIR = (HERE / ".." / "release" / "lib").resolve()

# Makes sure that os has access to mingw64/bin [Is this needed to access the ctypes-cdll library?]
_mingw = None
if hasattr(os, "add_dll_directory") and os.path.isdir(r"C:\msys64\mingw64\bin"):
    _mingw = os.add_dll_directory(r"C:\msys64\mingw64\bin")

# Loads the idragra library specifying that it follows the C calling convention
idragra = ct.CDLL(str(DLL_DIR / "idragra.dll"))

# ----- Defines the types of all arguments exchanged with the idragra procedures -----
idragra.initialize_sim.argtypes = [ct.c_char_p]
idragra.initialize_sim.restype  = None # todo: consider returning error codes

idragra.get_sim_info.argtypes = [ct.POINTER(ct.c_int), ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
idragra.get_sim_info.restype  = None

idragra.start_loop.argtypes = [ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
idragra.start_loop.restype  = None

idragra.run_one_day.argtypes = [ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
idragra.run_one_day.restype  = None
#--------------------------------------------------------------------------------------

sim_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..")).encode("utf-8") # encode allows to go from a c string to a python string

try:
    idragra.initialize_sim(sim_path)
except OSError as e:
    print("Couldn't load/call initialize_sim:", e)
    raise

sim_length = ct.c_int()
warmup_days = ct.c_int()
tot_cells = ct.c_int()
idragra.get_sim_info(sim_length, warmup_days, tot_cells)

doy = ct.c_int()
year = ct.c_int()
idragra.start_loop(doy, year)

for d in range(sim_length.value + warmup_days.value):
    if (d%10 == 0):
        #time.sleep(0.01)  # Allow other threads to run every 10 days
        print("day of simulation:", d)
    idragra.run_one_day(ct.byref(doy), ct.byref(year))

print("Reached the end of the simulation period")

idragra.finalize_sim()

end_time = time.time()
elapsed_time = end_time - start_time
print("")
print("It took", elapsed_time, "seconds (includes pauses).")
print("i.e.", float(elapsed_time) * 1000.0 / float(tot_cells.value), "ms per cell per year.")  # avoid int division edge cases

# ---- CHANGED: graceful shutdown so log.txt isn't empty and threads exit cleanly ----
try:
    os.close(1)
except OSError:
    pass
try:
    os.close(2)
except OSError:
    pass
t1.join(timeout=2.0)
t2.join(timeout=2.0)
log.close()
# -----------------------------------------------------------------------------------
