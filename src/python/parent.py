import subprocess, sys, threading, os
from pathlib import Path

LOG_PATH = (Path(__file__).resolve().parent / ".." / "log.txt")

def is_in_venv():
    return sys.prefix != sys.base_prefix

def tee_stream(src, console, log_fh):
    # read as bytes to avoid encoding surprises
    while True:
        b = src.readline()  # line-buffered; switch to read(16384) for raw chunks
        if not b:
            break
        # write to console (text)
        console.write(b.decode("utf-8", errors="replace"))
        console.flush()
        # write to file (bytes)
        log_fh.write(b)
        log_fh.flush()
    src.close()

def main():
    # 1) Show exactly where we will write the log
    print(f"PARENT: CWD={os.getcwd()}")
    print(f"PARENT: logging to {LOG_PATH}")

    # 2) Open log file in binary *once*
    with open(LOG_PATH, "wb") as log:
        # 3) Launch worker with unbuffered I/O (-u)
        cmd = [sys.executable, "-u", str(Path(__file__).resolve().parent / "worker.py")]
        # Optional: set cwd explicitly if you want the worker to run from repo root
        # cwd = Path(__file__).resolve().parent.parent  # example
        p = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            bufsize=0,  # unbuffered pipes
            # cwd=cwd  # uncomment if you need a specific working directory
        )

        # 4) Start tee threads (non-daemon so we can join)
        t_out = threading.Thread(target=tee_stream, args=(p.stdout, sys.stdout, log), daemon=False)
        t_err = threading.Thread(target=tee_stream, args=(p.stderr, sys.stderr, log), daemon=False)
        t_out.start(); t_err.start()

        # 5) Wait for worker; then drain threads
        rc = p.wait()
        t_out.join()
        t_err.join()

    print(f"PARENT: worker exited with code {rc}")
    # Optionally propagate exit code:
    sys.exit(rc)

if is_in_venv():
    print("PARENT: running inside a virtual environment.", flush=True)
else:
    print("PARENT: running outside a virtual environment.", flush=True)
    print("PARENT: Do you still want to proceed? (y/n): ", end="", flush=True)
    answer = input().strip().lower()
    if answer != "y":
        print("PARENT: Exiting as per user request.", flush=True)
        sys.exit(1)

if __name__ == "__main__":
    main()
