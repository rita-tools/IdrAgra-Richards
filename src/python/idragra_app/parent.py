# parent.py
import os, sys, signal, subprocess, threading
from pathlib import Path

# Ensure src/python/ is on sys.path when running as a script in VSCode
_THIS = Path(__file__).resolve()
_SRC_PY = _THIS.parents[1]  # .../src/python
if str(_SRC_PY) not in sys.path:
    sys.path.insert(0, str(_SRC_PY))

# --- import worker for in-process 'worker mode' ---
# PyInstaller bundles it via --hidden-import=idragra_app.worker
from idragra_app.worker import main as worker_main  # type: ignore


def exe_dir() -> Path:
    return Path(sys.executable).resolve().parent


def log_path() -> Path:
    return exe_dir() / "log.txt"  # next to the .exe


def tee_stream(src, console, log_fh):
    """Mirror bytes from pipe to console (decoded) and to log (bytes)."""
    try:
        read = src.read
        while True:
            b = read(32768)
            if not b:
                break
            console.write(b.decode("utf-8", errors="replace"))
            console.flush()
            log_fh.write(b)
            log_fh.flush()
    finally:
        try:
            src.close()
        except Exception:
            pass


def run_worker_mode() -> int:
    """Executed inside the SAME EXE when launched with --as-worker."""
    rc = worker_main()
    return 0 if rc is None else int(rc)

# Normally the code is run "frozen", i.e. as a PyInstaller EXE.
# In some instances (e.g. VSCode debugging) it is run "not frozen"/"dev mode", i.e. as a script.
def is_frozen() -> bool:
    return getattr(sys, "frozen", False)

def launch_worker_subprocess():
    # forward user args (everything after program name), keep their order
    user_args = [a for a in sys.argv[1:] if a != "--as-worker"]

    creationflags = 0
    if os.name == "nt" and hasattr(subprocess, "CREATE_NEW_PROCESS_GROUP"):
        creationflags = subprocess.CREATE_NEW_PROCESS_GROUP

    if is_frozen():
        # Re-run the EXE itself
        cmd = [sys.executable, "--as-worker", *user_args]
    else:
        # Run this source file with Python
        script = Path(__file__).resolve()
        cmd = [sys.executable, str(script), "--as-worker", *user_args]

    return subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        stdin=subprocess.DEVNULL,   # set to None if you want worker to read from console
        bufsize=0,
        creationflags=creationflags,
    )



def terminate_worker(p: subprocess.Popen, graceful_ms=1500):
    """Try a graceful stop, then force kill."""
    try:
        if p.poll() is not None:
            return
        if os.name == "nt":
            try:
                p.send_signal(signal.CTRL_BREAK_EVENT)  # type: ignore[attr-defined]
            except Exception:
                p.terminate()
        else:
            p.send_signal(signal.SIGINT)
        p.wait(timeout=graceful_ms / 1000.0)
    except Exception:
        pass
    finally:
        if p.poll() is None:
            try:
                p.kill()
            except Exception:
                pass


def parent_main():
    lp = log_path()
    print(f"PARENT: EXE={sys.executable}")
    print(f"PARENT: logging to {lp}")

    lp.parent.mkdir(parents=True, exist_ok=True)

    with open(lp, "wb", buffering=0) as log:
        p = launch_worker_subprocess()

        t_out = threading.Thread(target=tee_stream, args=(p.stdout, sys.stdout, log), daemon=False)
        t_err = threading.Thread(target=tee_stream, args=(p.stderr, sys.stderr, log), daemon=False)
        t_out.start(); t_err.start()

        rc = 0
        try:
            rc = p.wait()
        except KeyboardInterrupt:
            sys.stderr.write("\nPARENT: Ctrl+C received, stopping worker...\n")
            sys.stderr.flush()
            terminate_worker(p)
            rc = 130
        finally:
            try:
                if p.stdout:
                    p.stdout.close()
                if p.stderr:
                    p.stderr.close()
            except Exception:
                pass
            for t in (t_out, t_err):
                try:
                    t.join(timeout=3)
                except Exception:
                    pass

    print(f"PARENT: worker exited with code {rc}")
    os._exit(int(rc))


if __name__ == "__main__":
    # Dispatch: if '--as-worker' is present, run worker mode and exit.
    if "--as-worker" in sys.argv:
        rc = run_worker_mode()
        os._exit(int(rc))
    else:
        parent_main()