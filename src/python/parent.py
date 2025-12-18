# src/python/parent.py
# Note: the fortran logging procedures are not available here; use regular prints or the tee helpers.
import os, sys, subprocess, threading, shutil
from pathlib import Path
from common.tempdirs import temp_root
from common.logger import log_path, tee_line_stream

_ORIG_CWD = Path.cwd()

def desired_cwd() -> Path:
    # Frozen: always run relative to the folder containing the .exe
    if is_frozen():
        return exe_dir()
    # Dev: keep whatever folder you launched from (your real working directory)
    return _ORIG_CWD

def ensure_cwd():
    d = desired_cwd()
    os.chdir(d)
    return d

# Deals with Windows DLL search path issues #todo: is this actually needed?
def _bootstrap_windows_dll_dirs():
    if os.name != "nt":
        return
    if not hasattr(os, "add_dll_directory"):
        return

    exe = Path(sys.executable).resolve()
    env_root = exe.parent                      # ...\.pixi\envs\default
    repo_root = Path(__file__).resolve().parents[2]  # repo root

    dll_dirs = [
        env_root,
        env_root / "Library" / "bin",          # IMPORTANT for numpy/openblas on conda-style envs
        env_root / "Scripts",
        repo_root,                             # if idragra.dll is in repo root
        repo_root / "release",                 # if you move it back
        Path("C:/msys64/mingw64/bin"),         # gfortran runtime DLLs (if you still rely on MSYS)
    ]

    for d in dll_dirs:
        try:
            if d.exists():
                os.add_dll_directory(str(d))
        except Exception:
            pass

_bootstrap_windows_dll_dirs()

def _load_build_info():
    try:
        from build_info import __version__, __build_date__ # build_info is generated at compilation ("make buildinfo")
        return __version__, __build_date__
    except Exception:
        print("[PARENT] Could not load build info; has build_info.py been generated during compilation?")
        return "unknown", "unknown"

def print_header():
    version, build_date = _load_build_info()

    print("")
    print("[PARENT] =======================================================================")
    print("[PARENT]                       IdrAgra v3 alpha - Welcome!                      ")
    print("[PARENT] =======================================================================")
    print("")
    print(f"[PARENT] You are running version {version}, built on {build_date}.")
    print("")
    print("[PARENT] This is a work in progress, and might not work as expected.")
    print("[PARENT] Bugs? Issues? Suggestions? Let us know at paolo.soffietti@unimi.it")
    print("")
    print("[PARENT] =======================================================================")
    print("")

# Ensure package imports work when this file is executed directly as a script.
if __package__ in (None, ""):
    _this = Path(__file__).resolve()
    _pkg_root = _this.parent  # .../src/python
    if str(_pkg_root) not in sys.path:
        sys.path.insert(0, str(_pkg_root))

# --- small helpers ---
def exe_dir() -> Path:
    return Path(sys.executable).resolve().parent

def is_frozen() -> bool:
    return getattr(sys, "frozen", False)

def clean_temp_root():
    root = temp_root()  # also ensures exe_dir()/temp exists
    # Go up one level to delete the whole temp directory
    temp_dir = root  # root IS the temp dir
    if temp_dir.exists():
        try:
            shutil.rmtree(temp_dir)
            print(f"[PARENT] Removed old temp directory {temp_dir}")
        except Exception as e:
            print(f"[PARENT] Could not fully remove temp directory {temp_dir}: {e}")
    temp_dir.mkdir(parents=True, exist_ok=True)

# Launches a subprocess for the given role
def launch_role_subprocess(role: str, extra_args: list[str] | None = None, *,
                           stdin=None, capture_io: bool = True) -> subprocess.Popen:
    user_args = [a for a in sys.argv[1:]
                 if a not in ("--as-worker", "--role", "idragra", "modflow", "logger")]
    if extra_args:
        user_args.extend(extra_args)

    creationflags = 0
    if os.name == "nt" and hasattr(subprocess, "CREATE_NEW_PROCESS_GROUP"):
        creationflags = subprocess.CREATE_NEW_PROCESS_GROUP

    # ensure unbuffered stdio in children
    env = os.environ.copy()
    env["PYTHONUNBUFFERED"] = "1"                # Python unbuffered
    env.setdefault("GFORTRAN_UNBUFFERED_ALL", "1")  # helps many MinGW gfortran builds

    if is_frozen():
        # Frozen (i.e. exe file, release): re-run the bundled exe with a role flag
        cmd = [sys.executable, "--role", role, *user_args]
    else:
        # Dev: run this .py file as a script, not as a module
        script = Path(__file__).resolve()
        cmd = [sys.executable, "-u", str(script), "--role", role, *user_args]

    cwd = str(desired_cwd())

    return subprocess.Popen(
        cmd,
        cwd=cwd,
        stdin=stdin,
        stdout=(subprocess.PIPE if capture_io else None),
        stderr=(subprocess.PIPE if capture_io else None),
        bufsize=0,
        creationflags=creationflags,
        env=env,
    )

# supervisor main; starts and monitors all roles
def supervise():
    cwd = ensure_cwd()
    lp = log_path()
    clean_temp_root()
    print("")
    print(f"[PARENT] EXE is {sys.executable}")
    print(f"[PARENT] working directory is {cwd}")
    print(f"[PARENT] logging at {lp}")
    print("")
    lp.parent.mkdir(parents=True, exist_ok=True)

    # Start IdrAgra and MODFLOW workers (roles) with their own pipes.
    idragra = launch_role_subprocess("idragra")
    modflow = launch_role_subprocess("modflow")

    threads = []
    with open(lp, "wb", buffering=0) as log_fh:
        # Tee IDRAGRA (stdout & stderr)
        if idragra.stdout:
            threads.append(threading.Thread(
                target=tee_line_stream, args=(idragra.stdout, sys.stdout, log_fh, "[IDRAGRA] "), daemon=False))
        if idragra.stderr:
            threads.append(threading.Thread(
                target=tee_line_stream, args=(idragra.stderr, sys.stderr, log_fh, "[IDRAGRA][ERR] "), daemon=False))

        # Tee MODFLOW (stdout & stderr)
        if modflow.stdout:
            threads.append(threading.Thread(
                target=tee_line_stream, args=(modflow.stdout, sys.stdout, log_fh, "[MODFLOW] "), daemon=False))
        if modflow.stderr:
            threads.append(threading.Thread(
                target=tee_line_stream, args=(modflow.stderr, sys.stderr, log_fh, "[MODFLOW][ERR] "), daemon=False))

        for t in threads:
            t.start()

        rc_idra = rc_mod = 0
        try:
            rc_idra = idragra.wait()
            rc_mod  = modflow.wait()
        finally:
            for t in threads:
                try:
                    t.join(timeout=3)
                except Exception:
                    pass

    print(f"[PARENT]: IdrAgra rc={rc_idra}  MODFLOW rc={rc_mod}")
    return 0 if (rc_idra == 0 and rc_mod == 0) else 1

# Role dispatcher: when run with --role <name>, import and run that role in-process.
def dispatch_role():
    ensure_cwd()
    if "--role" in sys.argv:
        try:
            i = sys.argv.index("--role")
            role = sys.argv[i+1] if i+1 < len(sys.argv) else ""
        except Exception:
            role = ""
        if role == "idragra":
            from roles.idragra import main as _main
            return _main()
        elif role == "modflow":
            from roles.modflow import main as _main
            return _main()
        else:
            print("[PARENT] Unknown role. Valid roles: idragra | modflow")
            return 2
    else:
        return supervise()

if __name__ == "__main__":
    if "--role" not in sys.argv: # makes sure header is only printed once
        print_header()
    rc = dispatch_role()
    os._exit(0 if rc is None else int(rc))