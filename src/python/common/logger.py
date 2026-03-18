# common/logger.py
# Deals with logging to file and console; all log messages originates from the print_log Fortran procedure, inside the IdrAgra DLL.
# future: improve the performance by:
    # 1. Adding the option to only print to log.txt (no console)
    # 2. Buffering messages and flushing periodically (instead of line-by-line)

from __future__ import annotations
from pathlib import Path
import os, sys
from cffi import FFI
from typing import BinaryIO
from common.runtime_paths import bundle_dir, desired_cwd, exe_dir

# Prints the log file at the current working directory
def log_path() -> Path:
    return Path.cwd() / "log.txt"

def tee_line_stream(src: BinaryIO, console: BinaryIO, log_fh: BinaryIO, prefix: str):
    """
    Binary tee:
      - read one line at a time (bytes)
      - prefix non-blank lines (bytes)
      - write to console *and* file in binary (no decode/encode)
      - flush after every line (keeps output live)
    Accepts either a binary console (has .write(b)) or a text console (uses .buffer).
    """
    # Get a binary console stream (works for sys.stdout/sys.stderr or already-binary handles)
    console_b = getattr(console, "buffer", console)
    pref_b    = prefix.encode("utf-8", errors="replace")

    try:
        while True:
            b = src.readline()  # includes trailing b"\n" if present
            if not b:
                break

            out = (pref_b + b) if b.strip() else b

            # console (binary)
            try:
                console_b.write(out)
                console_b.flush()
            except Exception:
                pass

            # file (binary)
            try:
                log_fh.write(out)
                log_fh.flush()
            except Exception:
                pass
    except Exception:
        # Best-effort; never crash caller due to logging
        pass
    finally:
        try:
            src.close()
        except Exception:
            pass

# -------- paths / dll discovery --------

def _dll_path() -> Path:
    candidates = []

    env = os.environ.get("IDRAGRA_DLL")
    if env:
        candidates.append(Path(env))

    bundled = bundle_dir()
    if bundled is not None:
        candidates.append(bundled / "idragra.dll")

    candidates += [
        Path(r"C:/msys64/home/Soffi/IdrAgra_v3/idragra.dll"),   # dev path
        exe_dir() / "idragra.dll",                              # next to EXE / interpreter
        desired_cwd() / "idragra.dll",                          # current app root
        Path.cwd() / "IdrAgra_v3" / "idragra.dll",              # CWD project
    ]
    for p in candidates:
        if p.exists():
            return p
    raise FileNotFoundError("idragra.dll not found in: " + " | ".join(map(str, candidates)))

def _try_add_search_dirs():
    if hasattr(os, "add_dll_directory"):
        bundled = bundle_dir()
        if bundled is not None and bundled.exists():
            os.add_dll_directory(str(bundled))

        os.add_dll_directory(str(exe_dir()))
        msys_bin = Path(r"C:\msys64\mingw64\bin")
        if msys_bin.exists():
            os.add_dll_directory(str(msys_bin))

# -------- headers --------

_FALLBACK_PROTOS = r"""
void log_emit_c(int level,
                const char* msg,  int msg_len,
                const char* date, int date_len,
                int cell, int lyr_n, int hour);

/* If available, let Python set argv for libgfortran */
void _gfortran_set_args(int, char**);
void __gfortran_set_args(int, char**);
"""

# If you ship an idragra.h, you can read+append logger prototype instead.
def _load_header_text() -> str:
    # Keep it minimal: we only need log_emit_c (+ optional set_args)
    return _FALLBACK_PROTOS

# -------- singleton state per process --------

_INT_SENTINEL = -2147483648
_ffi: FFI | None = None
_lib = None
_loge = _logw = _logi = None
_CFFI_ARGV_KEEPALIVE = None  # (argv_bufs, c_argv)

def _ptr_and_len(ffi: FFI, s: str | None):
    if not s:
        return ffi.NULL, 0, None
    b = s.encode("utf-8", errors="replace")
    buf = ffi.new("char[]", b)
    return buf, len(b), buf

# --- unified binding + logger factory ---

def _bind(lib_override=None, ffi_override: FFI | None = None) -> None:
    """
    Initialize CFFI and bind log_emit_c into Python callables (idempotent).
    If lib_override is provided, use it (with ffi_override or a minimal FFI).
    Otherwise, lazily dlopen idragra.dll and cache the singleton.
    """
    global _ffi, _lib, _loge, _logw, _logi, _CFFI_ARGV_KEEPALIVE
    if _loge is not None and lib_override is None:
        return

    if lib_override is not None:
        lib = lib_override
        ffi = ffi_override or FFI()
        if ffi_override is None:
            ffi.cdef(_load_header_text())
    else:
        _try_add_search_dirs()
        ffi = FFI()
        ffi.cdef(_load_header_text())
        lib = ffi.dlopen(str(_dll_path()))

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
            int(cell if cell is not None else _INT_SENTINEL),
            int(lyr_n if lyr_n is not None else _INT_SENTINEL),
            int(hour if hour is not None else _INT_SENTINEL),
        )

    def loge(msg: str, **kw): flog(0, msg, **kw)
    def logw(msg: str, **kw): flog(1, msg, **kw)
    def logi(msg: str, **kw): flog(2, msg, **kw)

    _ffi, _lib = ffi, lib
    _loge, _logw, _logi = loge, logw, logi


def get_fortran_logger(lib=None, ffi: FFI | None = None):
    """
    Returns (loge, logw, logi) backed by Fortran's log_emit_c.

    - If you pass `lib` (and optionally `ffi`), it uses those (no extra dlopen).
    - If you pass nothing, it lazily dlopen()s idragra.dll once per process and caches it.
    """
    _bind(lib_override=lib, ffi_override=ffi)
    return _loge, _logw, _logi


def ensure_fortran_argv_registered(ffi: FFI | None = None, lib=None):
    """
    Make current process argv visible to libgfortran.
    - If `ffi`/`lib` are provided, use them.
    - Otherwise use the singleton created by get_fortran_logger().
    """
    global _CFFI_ARGV_KEEPALIVE
    if ffi is None or lib is None:
        # make sure singleton exists
        _bind()
        ffi = _ffi
        lib = _lib
    assert ffi is not None and lib is not None

    # Strip framework flags; keep user args
    program_name = sys.argv[0]
    rest = []
    skip = False
    for a in sys.argv[1:]:
        if skip:  # skip arg after --role
            skip = False
            continue
        if a in ("--as-worker",):
            continue
        if a == "--role":
            skip = True
            continue
        rest.append(a)
    args = [program_name, *rest]

    argv_bufs = [ffi.new("char[]", a.encode("utf-8")) for a in args]
    c_argv    = ffi.new("char*[]", argv_bufs)
    argc      = len(argv_bufs)

    for sym in ("_gfortran_set_args", "__gfortran_set_args"):
        func = getattr(lib, sym, None)
        if func is not None:
            func(argc, c_argv)
            _CFFI_ARGV_KEEPALIVE = (argv_bufs, c_argv)
            break
