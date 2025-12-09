import numpy as np

def format_array_for_log(arr, *, max_elems: int, precision: int) -> str:
    arr = np.asarray(arr, dtype=float)

    if arr.size > max_elems:
        shown = arr[:max_elems]
        suffix = "..."
    else:
        shown = arr
        suffix = ""

    s = np.array2string(
        shown,
        precision=precision,
        separator=", ",
        suppress_small=True,  # True avoids tiny sci-notation
    )
    return f"{s}{suffix}"
