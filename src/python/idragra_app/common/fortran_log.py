# src/python/idragra_app/common/fortran_log.py
from __future__ import annotations
from pathlib import Path
import os, sys
from cffi import FFI

# -------- paths / dll discovery --------

def _exe_dir() -> Path:
    return Path(sys.executable).resolve().parent

def _dll_path() -> Path:
    candidates = [
        Path(r"C:/msys64/home/Soffi/IdrAgra_v3/idragra.dll"),   # dev path
        _exe_dir() / "idragra.dll",                             # next to EXE
        Path.cwd() / "IdrAgra_v3" / "idragra.dll",              # CWD project
        Path(sys.executable).parent / "idragra.dll",            # when frozen
    ]
    for p in candidates:
        if p.exists():
            return p
    raise FileNotFoundError("idragra.dll not found in: " + " | ".join(map(str, candidates)))

def _try_add_search_dirs():
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(_exe_dir()))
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

def _bind() -> None:
    """Initialize CFFI and bind log_emit_c into Python callables (idempotent)."""
    global _ffi, _lib, _loge, _logw, _logi, _CFFI_ARGV_KEEPALIVE
    if _loge is not None:
        return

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
        _ = (keep1, keep2)  # keep buffers alive until call returns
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

def ensure_fortran_argv_registered():
    """Optional: make current process argv visible to libgfortran (nice for errors)."""
    global _CFFI_ARGV_KEEPALIVE
    _bind()
    ffi, lib = _ffi, _lib
    assert ffi is not None and lib is not None

    # Strip our framework flags; keep user args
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
        func = getattr(_lib, sym, None)
        if func is not None:
            func(argc, c_argv)
            _CFFI_ARGV_KEEPALIVE = (argv_bufs, c_argv)
            break

def get_fortran_logger():
    """
    Returns (loge, logw, logi) backed by Fortran's log_emit_c.
    Safe to call from any process. Lazily initializes on first use.
    """
    _bind()
    return _loge, _logw, _logi