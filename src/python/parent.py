# parent.py
# Note: the fortran logging procedures are not available here; use regular prints or the tee helpers.

import os, sys
from pathlib import Path
from common.runtime_paths import ensure_cwd, desired_cwd, reset_temp_root, bundle_dir

# Deals with Windows DLL search path issues #todo: is this actually needed?
def _bootstrap_windows_dll_dirs():
    if os.name != "nt":
        return
    if not hasattr(os, "add_dll_directory"):
        return

    exe = Path(sys.executable).resolve()
    env_root = exe.parent                      # ...\.pixi\envs\default
    repo_root = Path(__file__).resolve().parents[2]  # repo root
    bundled_root = bundle_dir()

    dll_dirs = [
        bundled_root,                         # PyInstaller extraction dir in frozen mode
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


# supervisor main; runs the coupled IdrAgra/MODFLOW workflow in one process
def supervise():
    cwd = desired_cwd()
    print("")
    print(f"[PARENT] EXE is {sys.executable}")
    print(f"[PARENT] working directory is {cwd}")
    print("[PARENT] running IdrAgra and MODFLOW in one process")
    print("")

    from roles.idragra import main as _main
    rc = _main()
    print(f"[PARENT]: IdrAgra rc={rc}")
    return 0 if rc is None else int(rc)

# Role dispatcher: when run with --role <name>, import and run that role in-process.
def dispatch_role():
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
            print("[PARENT] The MODFLOW worker role is obsolete; MODFLOW now runs in-process with IdrAgra.")
            return 2
        else:
            print("[PARENT] Unknown role. Valid roles: idragra | modflow")
            return 2
    else:
        return supervise()

if __name__ == "__main__":
    ensure_cwd()

    # these trigger only once (this main can be called more times)
    if "--role" not in sys.argv:
        print_header()
        reset_temp_root() # cleans the temporary folder (might contain last simulation's files)

    rc = dispatch_role()
    os._exit(0 if rc is None else int(rc))
