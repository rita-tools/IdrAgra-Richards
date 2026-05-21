# idragra.py

import os, sys, time, csv
from cffi import FFI # Foreign Function Interface, used to call C-compatible functions in idragra.dll
from pathlib import Path
from typing import NamedTuple, Sequence

from runtime_paths import ensure_cwd, desired_cwd, exe_dir, bundle_dir
from logger import get_fortran_logger, ensure_fortran_argv_registered

_CFFI_ARGV_KEEPALIVE = None  # holds (argv_bufs, c_argv) so GC won't free them


class SimInfo(NamedTuple):
    sim_length: int
    warmup_days: int
    tot_cells: int
    needs_modflow_sim: bool
    control_cells: list[int]

class LoopDate(NamedTuple):
    doy: int
    year: int

class SimResults(NamedTuple):
    h_perc: list[float]

class IdrAgraDll:
    def __init__(self, ffi: FFI, lib):
        self._ffi = ffi
        self._lib = lib

    def __getattr__(self, name: str):
        return getattr(self._lib, name)

    def initialize_sim(self, sim_root: Path) -> None:
        sim_root_c = self._ffi.new("char[]", os.fsencode(os.fspath(sim_root)))
        self._lib.initialize_sim(sim_root_c)

    def get_sim_info(self) -> SimInfo:
        sim_length = self._ffi.new("int*")
        warmup_days = self._ffi.new("int*")
        tot_cells = self._ffi.new("int*")
        needs_modflow_sim = self._ffi.new("_Bool*")
        control_cell_count = self._ffi.new("int*")

        self._lib.get_sim_info(
            sim_length,
            warmup_days,
            tot_cells,
            needs_modflow_sim,
            self._ffi.NULL,
            0,
            control_cell_count,
        )
        n_control_cells = int(control_cell_count[0])
        control_cells = self._ffi.new(f"int[{max(n_control_cells, 1)}]")
        if n_control_cells > 0:
            self._lib.get_sim_info(
                sim_length,
                warmup_days,
                tot_cells,
                needs_modflow_sim,
                control_cells,
                n_control_cells,
                control_cell_count,
            )
            n_control_cells = int(control_cell_count[0])

        return SimInfo(
            sim_length=int(sim_length[0]),
            warmup_days=int(warmup_days[0]),
            tot_cells=int(tot_cells[0]),
            needs_modflow_sim=bool(needs_modflow_sim[0]),
            control_cells=[int(control_cells[i]) for i in range(n_control_cells)],
        )

    def start_loop(self) -> LoopDate:
        doy = self._ffi.new("int*")
        year = self._ffi.new("int*")

        self._lib.start_loop(doy, year)

        return LoopDate(doy=int(doy[0]), year=int(year[0]))

    def run_one_day(
        self,
        date: LoopDate,
        tot_cells: int,
        wtable_z: Sequence[float] | None = None,
    ) -> LoopDate:
        doy = self._ffi.new("int*", date.doy)
        year = self._ffi.new("int*", date.year)
        wtable_z_ptr = (
            self._ffi.new("double[]", list(wtable_z))
            if wtable_z is not None
            else self._ffi.NULL
        )

        self._lib.run_one_day(doy, year, int(tot_cells), wtable_z_ptr)

        return LoopDate(doy=int(doy[0]), year=int(year[0]))

    def get_results(self, tot_cells: int) -> SimResults:
        h_perc = self._ffi.new(f"double[{tot_cells}]")

        self._lib.get_results(
            int(tot_cells),
            self._ffi.NULL,  # mask
            self._ffi.NULL,  # h_irr
            h_perc,
            self._ffi.NULL,  # h_t
            self._ffi.NULL,  # h_e
        )

        return SimResults(h_perc=[float(h_perc[c]) for c in range(tot_cells)])

    def finalize_sim(self) -> None:
        self._lib.finalize_sim()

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
void get_sim_info(int* sim_length_days, int* warmup_days, int* tot_cells, _Bool* needs_modflow_sim,
                  int* control_cells, int max_control_cells, int* control_cell_count);
void start_loop(int* doy, int* year);
void run_one_day(int* doy, int* year, int tot_cells, double* wtable_modflow);
void finalize_sim(void);
const char* last_error(void);
void get_results(int tot_cells, const int* mask, double* h_irr, double* h_perc, double* h_t, double* h_e);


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

def build_ffi_and_open() -> tuple[FFI, IdrAgraDll]:
    hdr = load_header_text()
    ffi = FFI()
    ffi.cdef(hdr)

    so = dll_path()
    try_add_search_dirs()
    lib = ffi.dlopen(str(so))
    return ffi, IdrAgraDll(ffi, lib)

# ---------- command line arguments ----------

# Makes sure Fortran runtime can access the command line arguments.
def set_gfortran_argv_if_available(ffi, lib) -> None:
    program_name = sys.argv[0]
    args = [program_name, *sys.argv[1:]]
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


# -------------todo: move to dedicated output module ---------------

def print_wt_output(cell: int, doy: int, wtable_z: float, h_perc: float) -> None:
    """
    Append one row to a per-cell CSV:
      Output/wt_cell_XXXXX.csv

    Args:
      cell: 0-based cell index (Python)
      doy:  day-of-year (int)
      wtable_z: water table depth (or head/depth you pass)
      h_perc: percolation for this cell (same units as your model output)
    """
    out_dir = Path("Output")
    out_dir.mkdir(parents=True, exist_ok=True)

    # Write filenames as 1-based for readability
    p = out_dir / f"wt_cell_{cell+1:05d}.csv"
    is_new = not p.exists()

    with p.open("a", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter=";")
        if is_new:
            w.writerow(["doy", "wtable_z", "h_perc"])
        w.writerow([int(doy), float(wtable_z), float(h_perc)])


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

    idragra.initialize_sim(sim_root)

    # Retrieves some static information about the simulation.
    print("")
    logi("Retrieving simulation info [fortran --> python]...")
    sim_info = idragra.get_sim_info()
    sim_length = sim_info.sim_length
    warmup_days = sim_info.warmup_days
    tot_cells = sim_info.tot_cells
    needs_modflow_sim = sim_info.needs_modflow_sim
    debug_log_cell = sim_info.control_cells[0] if sim_info.control_cells else 1
    debug_log_cell_index = debug_log_cell - 1
    logi("Simulation info retrieved!")
    print("")

    total_days = sim_length + warmup_days

    # Sets up MODFLOW simulation if needed. The coupling is synchronous and in-process:
    # IdrAgra produces percolation for one day, MODFLOW advances that day, then returns
    # the water table for IdrAgra's next day.
    modflow = None
    if needs_modflow_sim:
        import modflow as modflow_module

        modflow_module.DEBUG_LOG_CELL = debug_log_cell
        modflow = modflow_module.ModflowCoupler(
            tot_cells,
            total_days,
            logi=logi,
            logw=logw,
            loge=loge,
        )
        wtable_z = modflow.initial_wtable_z()


    # todo: can this be merged with get_sim_info?
    current_date = idragra.start_loop()

    # Main simulation loop
    for day in range(total_days):

        # Runs IdrAgra for today (cells from 1 to tot_cells, in order)
        # (also sets doy and year to tomorrow's values)
        if needs_modflow_sim:
            current_date = idragra.run_one_day(current_date, tot_cells, wtable_z)
        else:
            current_date = idragra.run_one_day(current_date, tot_cells)

        # Receives some outputs from the fortran part
        results = idragra.get_results(tot_cells)

        # Sends percolation to MODFLOW and receives groundwater heads back
        if needs_modflow_sim:
            if modflow is None:
                raise RuntimeError("MODFLOW coupling was requested but not initialized")
            wtable_z = modflow.advance_one_day(day, results.h_perc)

            print_wt_output(
                debug_log_cell_index,
                current_date.doy,
                wtable_z[debug_log_cell_index],
                results.h_perc[debug_log_cell_index],
            )

    logi("Reached the end of the simulation period")
    if modflow is not None:
        modflow.close()
    idragra.finalize_sim()

    elapsed = time.time() - start_time
    logi(f"It took {elapsed} seconds (includes pauses).")
    logi(f"i.e. {float(elapsed) * 1000.0 / (float(tot_cells) * (float(total_days)/365.25))} ms per cell per year.")
    return 0
