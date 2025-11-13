# src/python/idragra_app/parent.py
# Note: the fortran logging procedures are not available here; use regular "print()" statements.
import os, sys, signal, subprocess, threading
from pathlib import Path

# Ensure package imports work when this file is executed directly as a script.
if __package__ in (None, ""):
    _this = Path(__file__).resolve()
    _pkg_root = _this.parents[1]  # .../src/python
    if str(_pkg_root) not in sys.path:
        sys.path.insert(0, str(_pkg_root))

# --- small helpers ---
def exe_dir() -> Path:
    return Path(sys.executable).resolve().parent

def log_path() -> Path:
    return exe_dir() / "log.txt"  # next to the EXE

def is_frozen() -> bool:
    return getattr(sys, "frozen", False)

# --- process launch helpers ---
def launch_role_subprocess(role: str, extra_args: list[str] | None = None, *,
                           stdin=None, capture_io: bool = True):
    user_args = [a for a in sys.argv[1:] if a not in ("--as-worker", "--role", "idragra", "modflow", "logger")]
    if extra_args:
        user_args.extend(extra_args)

    creationflags = 0
    if os.name == "nt" and hasattr(subprocess, "CREATE_NEW_PROCESS_GROUP"):
        creationflags = subprocess.CREATE_NEW_PROCESS_GROUP

    # ensure unbuffered stdio in children
    env = os.environ.copy()
    env["PYTHONUNBUFFERED"] = "1"

    if is_frozen():
        # re-run the same EXE
        cmd = [sys.executable, "--role", role, *user_args]
    else:
        # run as a module with -u (unbuffered)
        cmd = [sys.executable, "-u", "-m", "idragra_app.parent", "--role", role, *user_args]

    if capture_io:
        return subprocess.Popen(
            cmd, stdin=stdin, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            bufsize=0, creationflags=creationflags, env=env
        )
    else:
        # for the logger: inherit console for stdout/stderr so you see it live
        return subprocess.Popen(
            cmd, stdin=stdin, stdout=None, stderr=None,
            bufsize=0, creationflags=creationflags, env=env
        )

# --- stream forwarding ---
def forward_stream(src, dst, prefix: bytes):
    """
    Prefix each line from src with the [source] (idragra/modflow/...) and write into dst.
    Blank lines are forwarded as just b"\\n" (no prefix).
    """
    buf = b""
    try:
        while True:
            chunk = src.read(32768)
            if not chunk:
                break
            buf += chunk
            # process complete lines
            while True:
                nl = buf.find(b"\n")
                if nl < 0:
                    break
                line = buf[:nl]      # no '\n'
                buf = buf[nl+1:]
                if line.strip():
                    dst.write(prefix + line + b"\n")
                else:
                    dst.write(b"\n")
                dst.flush()
        # tail (no trailing newline)
        if buf:
            if buf.strip():
                dst.write(prefix + buf)
            else:
                dst.write(b"\n")
            dst.flush()
    except Exception:
        # logger likely gone -> stop forwarding
        pass
    finally:
        try: src.close()
        except Exception: pass

def terminate(p: subprocess.Popen, graceful_ms=1500):
    """Gracefully stop a child; fallback to kill."""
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

# --- supervisor main ---
def supervise():
    lp = log_path()
    print(f"SUPERVISOR: EXE={sys.executable}")
    print(f"SUPERVISOR: log at {lp}")
    lp.parent.mkdir(parents=True, exist_ok=True)

    # Start logger as a role process with a dedicated stdin (PIPE).
    logger = launch_role_subprocess("logger", stdin=subprocess.PIPE, capture_io=False)

    # Start IdrAgra and MODFLOW workers (roles) with their own pipes.
    idragra = launch_role_subprocess("idragra")
    modflow = launch_role_subprocess("modflow")

    # Forward children's stdout/stderr into logger's stdin with prefixes.
    threads = []
    threads.append(threading.Thread(target=forward_stream, args=(idragra.stdout, logger.stdin, b"[IDRAGRA] "), daemon=False))
    threads.append(threading.Thread(target=forward_stream, args=(idragra.stderr, logger.stdin, b"[IDRAGRA] "), daemon=False))
    threads.append(threading.Thread(target=forward_stream, args=(modflow.stdout, logger.stdin, b"[MODFLOW] "), daemon=False))
    threads.append(threading.Thread(target=forward_stream, args=(modflow.stderr, logger.stdin, b"[MODFLOW] "), daemon=False))
    for t in threads:
        t.start()

    rc_idra = rc_mod = 0
    try:
        rc_idra = idragra.wait()
        rc_mod  = modflow.wait()
    except KeyboardInterrupt:
        sys.stderr.write("\nSUPERVISOR: Ctrl+C, stopping children...\n"); sys.stderr.flush()
        terminate(idragra); terminate(modflow)
        rc_idra = idragra.poll() or 130
        rc_mod  = modflow.poll()  or 130
    finally:
        # Close logger stdin after children stop, so it can exit.
        try:
            if logger.stdin:
                logger.stdin.close()
        except Exception:
            pass
        for t in threads:
            try: t.join(timeout=3)
            except Exception: pass

        try:
            logger.wait(timeout=3) # code seems to hang here
        except Exception:
            try: logger.kill()
            except Exception: pass

    print(f"SUPERVISOR: IdrAgra rc={rc_idra}  MODFLOW rc={rc_mod}")
    return 0 if (rc_idra == 0 and rc_mod == 0) else 1

# --- role dispatcher ---
def dispatch_role():
    # When run with --role <name>, import and run that role in-process.
    if "--role" in sys.argv:
        try:
            i = sys.argv.index("--role")
            role = sys.argv[i+1] if i+1 < len(sys.argv) else ""
        except Exception:
            role = ""
        if role == "idragra":
            from idragra_app.roles.idragra import main as _main
            return _main()
        elif role == "modflow":
            from idragra_app.roles.modflow import main as _main
            return _main()
        elif role == "logger":
            from idragra_app.roles.logger import main as _main
            return _main()
        else:
            print("Unknown role. Valid roles: idragra | modflow | logger", flush=True)
            return 2
    else:
        return supervise()

if __name__ == "__main__":
    rc = dispatch_role()
    os._exit(0 if rc is None else int(rc))