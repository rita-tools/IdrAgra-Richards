#!/usr/bin/env python3
"""
Convert an IdrAgra-style weather folder to a netCDF file.

Expected input layout:

    Weather/
      rain.txt
      temp_min.txt
      temp_max.txt
      hum_min.txt
      hum_max.txt
      rad.txt
      wind.txt
      CO2_conc.txt          optional / annual

Daily weather files are expected to have:

    line 1: comment
    line 2: Date <sep> cell1 <sep> cell2 ...
    line 3+: YYYY-MM-DD <sep> value <sep> value ...

CO2_conc.txt is expected to have:

    line 1: comment
    line 2: year <sep> co2_concentration (ppm)
    line 3+: 2000 <sep> 370.00

The output stores daily variables as var(cell, time), which is convenient
for Fortran arrays declared as var(ncells, ntimes). CO2 is stored as a
separate 1D variable co2_concentration(year).

This version intentionally does not read static cell metadata/coordinates.
"""

from __future__ import annotations

import argparse
import re
import sys
import tempfile
import zipfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


# Edit these if your model uses different names/units.
# Variables not listed here will still be written, using the file stem as name.
VARIABLE_METADATA = {
    "rain": {
        "long_name": "daily rainfall",
        "units": "mm day-1",
    },
    "temp_min": {
        "long_name": "daily minimum air temperature",
        "units": "degree_Celsius",
    },
    "temp_max": {
        "long_name": "daily maximum air temperature",
        "units": "degree_Celsius",
    },
    "hum_min": {
        "long_name": "daily minimum relative humidity",
        "units": "%",
    },
    "hum_max": {
        "long_name": "daily maximum relative humidity",
        "units": "%",
    },
    "rad": {
        "long_name": "daily solar radiation",
        "units": "MJ m-2 day-1",
    },
    "wind": {
        "long_name": "daily wind speed",
        "units": "m s-1",
    },
}

CO2_FILENAME = "CO2_conc.txt"


def decode_sep(sep: str | None) -> str | None:
    """Decode command-line separators such as '\\t'. Use None for pandas auto-detect."""
    if sep is None or sep.lower() == "auto":
        return None
    return sep.encode("utf-8").decode("unicode_escape")


def first_line(path: Path) -> str:
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        return handle.readline().strip()


def read_table_after_comment(path: Path, sep: str | None) -> pd.DataFrame:
    engine = "python" if sep is None or (isinstance(sep, str) and len(sep) != 1) else "c"
    df = pd.read_csv(path, skiprows=1, sep=sep, engine=engine)
    df.columns = [str(c).strip() for c in df.columns]
    return df


def find_date_column(columns: List[str]) -> str:
    for col in columns:
        if col.strip().lower() in {"date", "day", "time"}:
            return col
    raise ValueError(f"Could not find a Date column. Columns are: {columns}")


def read_daily_file(path: Path, sep: str | None) -> Tuple[pd.DatetimeIndex, List[str], np.ndarray, str]:
    df = read_table_after_comment(path, sep)
    date_col = find_date_column(list(df.columns))

    dates = pd.to_datetime(df[date_col], format="%Y-%m-%d", errors="raise")
    cell_columns = [c for c in df.columns if c != date_col]

    if not cell_columns:
        raise ValueError(f"No cell columns found in {path}")

    data = df[cell_columns].apply(pd.to_numeric, errors="coerce").to_numpy()

    # Input files are arranged as rows=time, columns=cell.
    # Output netCDF variables are arranged as (cell, time).
    data = data.T

    return pd.DatetimeIndex(dates), cell_columns, data, first_line(path)


def parse_cell_ids(cell_names: List[str]) -> np.ndarray:
    """Return integer cell IDs. For cell1/cell2/... use those numbers; otherwise use 1..n."""
    ids: List[int] = []
    for name in cell_names:
        match = re.fullmatch(r"cell\s*_?\s*(\d+)", name.strip(), flags=re.IGNORECASE)
        if match is None:
            return np.arange(1, len(cell_names) + 1, dtype=np.int32)
        ids.append(int(match.group(1)))
    return np.asarray(ids, dtype=np.int32)


def read_co2_file(path: Path, sep: str | None) -> Optional[Tuple[np.ndarray, np.ndarray, str]]:
    if not path.exists():
        return None

    df = read_table_after_comment(path, sep)
    columns_lower = {c.lower().strip(): c for c in df.columns}

    year_col = columns_lower.get("year")
    if year_col is None:
        # Fall back to the first column.
        year_col = df.columns[0]

    value_cols = [c for c in df.columns if c != year_col]
    if not value_cols:
        raise ValueError(f"Could not find a CO2 concentration column in {path}")

    co2_col = value_cols[0]
    years = pd.to_numeric(df[year_col], errors="raise").astype(np.int32).to_numpy()
    values = pd.to_numeric(df[co2_col], errors="coerce").to_numpy(dtype=np.float64)

    return years, values, first_line(path)


def resolve_weather_folder(input_path: Path, temp_dir: tempfile.TemporaryDirectory[str] | None) -> Path:
    """Accept either a directory or a .zip file containing a weather directory."""
    if input_path.is_dir():
        return input_path

    if input_path.is_file() and zipfile.is_zipfile(input_path):
        if temp_dir is None:
            raise RuntimeError("Internal error: temp_dir is required for zip input")
        with zipfile.ZipFile(input_path) as zf:
            zf.extractall(temp_dir.name)

        root = Path(temp_dir.name)
        candidates = [p for p in root.rglob("*") if p.is_dir() and any(p.glob("*.txt"))]
        if not candidates:
            raise ValueError(f"No directory containing .txt files found inside {input_path}")

        # Prefer a folder literally named Weather, otherwise use the first candidate.
        for candidate in candidates:
            if candidate.name.lower() == "weather":
                return candidate
        return candidates[0]

    raise ValueError(f"Input path is neither a directory nor a zip file: {input_path}")


def load_weather_folder(
    folder: Path,
    sep: str | None,
) -> Tuple[pd.DatetimeIndex, List[str], Dict[str, np.ndarray], Dict[str, str], Optional[Tuple[np.ndarray, np.ndarray, str]]]:
    daily_files = sorted(
        p for p in folder.glob("*.txt")
        if p.name.lower() != CO2_FILENAME.lower()
    )

    if not daily_files:
        raise ValueError(f"No daily .txt weather files found in {folder}")

    reference_dates: Optional[pd.DatetimeIndex] = None
    reference_cells: Optional[List[str]] = None
    variables: Dict[str, np.ndarray] = {}
    comments: Dict[str, str] = {}

    for path in daily_files:
        varname = path.stem
        dates, cells, data, comment = read_daily_file(path, sep)

        if reference_dates is None:
            reference_dates = dates
        elif not dates.equals(reference_dates):
            raise ValueError(f"Date axis in {path.name} does not match the first daily file")

        if reference_cells is None:
            reference_cells = cells
        elif cells != reference_cells:
            raise ValueError(f"Cell columns in {path.name} do not match the first daily file")

        variables[varname] = data
        comments[varname] = comment

    assert reference_dates is not None
    assert reference_cells is not None

    co2 = read_co2_file(folder / CO2_FILENAME, sep)
    return reference_dates, reference_cells, variables, comments, co2


def encode_cell_names_as_char_array(cell_names: List[str]) -> np.ndarray:
    """Return a padded S1 array with shape (cell, cell_name_strlen)."""
    encoded_cell_names = [name.encode("utf-8") for name in cell_names]
    max_name_len = max(len(name) for name in encoded_cell_names)

    data = np.full((len(cell_names), max_name_len), b" ", dtype="S1")
    for i, encoded_name in enumerate(encoded_cell_names):
        data[i, :len(encoded_name)] = np.frombuffer(encoded_name, dtype="S1")
    return data


def write_netcdf(
    output_path: Path,
    dates: pd.DatetimeIndex,
    cell_names: List[str],
    variables: Dict[str, np.ndarray],
    comments: Dict[str, str],
    co2: Optional[Tuple[np.ndarray, np.ndarray, str]],
    dtype: str,
    nc_format: str,
    compress: bool,
    complevel: int,
    fill_value: float,
) -> None:
    try:
        from netCDF4 import Dataset, date2num
    except ImportError as exc:
        raise RuntimeError(
            "This script requires the Python package 'netCDF4'. Install it, for example, with:\n"
            "  pixi add netcdf4 pandas numpy\n"
            "or, in MSYS2 MinGW64:\n"
            "  pacman -S mingw-w64-x86_64-python-netcdf4 mingw-w64-x86_64-python-pandas"
        ) from exc

    dtype_code = {"float32": "f4", "float64": "f8"}[dtype]
    output_path.parent.mkdir(parents=True, exist_ok=True)

    ncell = len(cell_names)
    ntime = len(dates)
    cell_ids = parse_cell_ids(cell_names)

    with Dataset(output_path, "w", format=nc_format) as ds:
        ds.createDimension("cell", ncell)
        ds.createDimension("time", ntime)

        ds.title = "Weather input converted from text files"
        ds.history = "Created by weather_to_netcdf_v3.py"
        ds.source_layout = "daily variables from text files with rows=time and columns=cell"
        ds.storage_note = "daily variables are stored as variable(cell, time)"

        cell_var = ds.createVariable("cell", "i4", ("cell",))
        cell_var.long_name = "simulation cell index"
        cell_var[:] = cell_ids

        cell_name_data = encode_cell_names_as_char_array(cell_names)
        ds.createDimension("cell_name_strlen", cell_name_data.shape[1])
        cell_name_var = ds.createVariable("cell_name", "S1", ("cell", "cell_name_strlen"))
        cell_name_var.long_name = "original cell column name"
        cell_name_var[:, :] = cell_name_data

        time_units = f"days since {dates[0].strftime('%Y-%m-%d')} 00:00:00"
        py_dates = [d.to_pydatetime() for d in dates]
        time_values = date2num(py_dates, units=time_units, calendar="standard")

        time_var = ds.createVariable("time", "i4", ("time",))
        time_var.long_name = "time"
        time_var.units = time_units
        time_var.calendar = "standard"
        time_var[:] = np.rint(time_values).astype(np.int32)

        var_kwargs = {}
        if compress:
            var_kwargs = {"zlib": True, "shuffle": True, "complevel": complevel}

        for name, data in variables.items():
            if data.shape != (ncell, ntime):
                raise ValueError(f"Variable {name} has shape {data.shape}, expected {(ncell, ntime)}")

            var = ds.createVariable(
                name,
                dtype_code,
                ("cell", "time"),
                fill_value=fill_value,
                **var_kwargs,
            )
            meta = VARIABLE_METADATA.get(name, {})
            var.long_name = meta.get("long_name", name)
            var.units = meta.get("units", "unknown")
            var.source_comment = comments.get(name, "")
            var[:, :] = np.ma.masked_invalid(data.astype(np.float64, copy=False))

        if co2 is not None:
            years, co2_values, co2_comment = co2
            ds.createDimension("year", len(years))

            year_var = ds.createVariable("year", "i4", ("year",))
            year_var.long_name = "year"
            year_var[:] = years

            co2_var = ds.createVariable(
                "co2_concentration",
                dtype_code,
                ("year",),
                fill_value=fill_value,
                **var_kwargs,
            )
            co2_var.long_name = "annual atmospheric CO2 concentration"
            co2_var.units = "ppm"
            co2_var.source_comment = co2_comment
            co2_var[:] = np.ma.masked_invalid(co2_values.astype(np.float64, copy=False))


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert an IdrAgra-style weather folder to a netCDF file."
    )
    parser.add_argument(
        "input",
        type=Path,
        help="Weather folder path, or a .zip file containing the Weather folder.",
    )
    parser.add_argument(
        "output",
        type=Path,
        help="Output .nc file path.",
    )
    parser.add_argument(
        "--sep",
        default="\\t",
        help="Column separator. Default is tab. Use 'auto' for pandas auto-detection.",
    )
    parser.add_argument(
        "--dtype",
        choices=["float32", "float64"],
        default="float64",
        help="Floating-point type used for weather variables. Default: float64.",
    )
    parser.add_argument(
        "--format",
        choices=["NETCDF4", "NETCDF4_CLASSIC", "NETCDF3_64BIT", "NETCDF3_CLASSIC"],
        default="NETCDF4_CLASSIC",
        help="netCDF file format. Default: NETCDF4_CLASSIC.",
    )
    parser.add_argument(
        "--compress",
        action="store_true",
        help="Enable zlib compression. Usually leave off for first performance benchmarks.",
    )
    parser.add_argument(
        "--complevel",
        type=int,
        default=4,
        help="Compression level if --compress is used. Default: 4.",
    )
    parser.add_argument(
        "--fill-value",
        type=float,
        default=-9999.0,
        help="Fill value for missing numeric data. Default: -9999.0.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate and summarize the input without writing a netCDF file.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(argv)
    sep = decode_sep(args.sep)

    temp_dir: Optional[tempfile.TemporaryDirectory[str]] = None
    try:
        if args.input.is_file() and zipfile.is_zipfile(args.input):
            temp_dir = tempfile.TemporaryDirectory()
        folder = resolve_weather_folder(args.input, temp_dir)

        dates, cells, variables, comments, co2 = load_weather_folder(folder, sep)
        if args.dry_run:
            print("Dry run only; no netCDF file written")
        else:
            write_netcdf(
                output_path=args.output,
                dates=dates,
                cell_names=cells,
                variables=variables,
                comments=comments,
                co2=co2,
                dtype=args.dtype,
                nc_format=args.format,
                compress=args.compress,
                complevel=args.complevel,
                fill_value=args.fill_value,
            )
            print(f"Wrote {args.output}")
        print(f"  cells: {len(cells)}")
        print(f"  daily timesteps: {len(dates)} from {dates[0].date()} to {dates[-1].date()}")
        print(f"  daily variables: {', '.join(sorted(variables))}")
        if co2 is not None:
            print(f"  annual CO2 values: {len(co2[0])} years from {co2[0][0]} to {co2[0][-1]}")
        else:
            print("  annual CO2 values: not found")
        return 0

    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    finally:
        if temp_dir is not None:
            temp_dir.cleanup()


if __name__ == "__main__":
    raise SystemExit(main())
