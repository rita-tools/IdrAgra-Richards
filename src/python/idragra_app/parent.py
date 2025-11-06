import subprocess, sys, threading, os
from pathlib import Path

try:
    import worker  # noqa: F401  # static import for PyInstaller analysis
except Exception:
    worker = None

def is_in_venv():
    return sys.prefix != sys.base_prefix

def is_frozen():
    return getattr(sys, "frozen", False)

def log_path() -> Path:
    # Write log next to the EXE when frozen; otherwise use your old location
    if is_frozen():
        return Path(sys.executable).with_name("log.txt")
    return Path(__file__).resolve().parent / ".." / ".." / "log.txt"

def tee_stream(src, console, log_fh):
    while True:
        b = src.readline()
        if not b:
            break
        console.write(b.decode("utf-8", errors="replace"))
        console.flush()
        log_fh.write(b)
        log_fh.flush()
    src.close()

def run_worker_subprocess(log):
    cmd = [sys.executable, "-u", str(Path(__file__).resolve().parent / "worker.py")]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=0)
    t_out = threading.Thread(target=tee_stream, args=(p.stdout, sys.stdout, log))
    t_err = threading.Thread(target=tee_stream, args=(p.stderr, sys.stderr, log))
    t_out.start(); t_err.start()
    rc = p.wait(); t_out.join(); t_err.join()
    return rc

def run_worker_inprocess():
    # Frozen: import and run worker in the same process (stable DLL search & simplest)
    from worker import main as worker_main
    rc = worker_main()
    return 0 if rc is None else int(rc)

def main():
    lp = log_path()
    print(f"PARENT: CWD={os.getcwd()}")
    print(f"PARENT: logging to {lp}")

    # Only warn about venv in dev, and only if interactive
    if not is_frozen() and not is_in_venv() and sys.stdin.isatty():
        print("PARENT: running outside a virtual environment.", flush=True)
        ans = input("PARENT: Do you still want to proceed? (y/n): ").strip().lower()
        if ans != "y":
            print("PARENT: Exiting as per user request.", flush=True)
            sys.exit(1)

    with open(lp, "wb") as log:
        rc = run_worker_inprocess() if is_frozen() else run_worker_subprocess(log)

    print(f"PARENT: worker exited with code {rc}")
    os._exit(int(rc))  # <- no traceback; make sure 'rc' is int
if __name__ == "__main__":
    main()