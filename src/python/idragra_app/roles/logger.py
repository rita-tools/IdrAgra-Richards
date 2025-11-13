# src/python/idragra_app/roles/logger.py
import sys
from pathlib import Path

def log_path() -> Path:
    from pathlib import Path
    return Path(sys.executable).resolve().parent / "log.txt"

def main():
    lp = log_path()
    # Open binary for raw passthrough; mirror to console.
    with open(lp, "ab", buffering=0) as file:
        src = sys.stdin.buffer
        out = sys.stdout.buffer
        while True:
            b = src.read(32768)
            if not b:
                break
            # Write to console first (so user sees live output), then to file.
            try:
                out.write(b); out.flush()
            except Exception:
                pass
            try:
                file.write(b); file.flush()
            except Exception:
                pass
    return 0
