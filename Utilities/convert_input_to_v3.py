#!/usr/bin/env python3
"""
Converts an IdrAgra v2 input folder into a v3 input folder.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import math
import os
import re
import shutil
import sys
import tempfile
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple
from datetime import date

NODATA_DEFAULT = -9999.0


def read_text(path: Path) -> str:
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            return path.read_text(encoding=enc)
        except UnicodeDecodeError:
            continue
    return path.read_text(errors="replace")


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def progress(message: str) -> None:
    print(f"[convert] {message}", flush=True)


def clean_value(value: str) -> str:
    value = value.split("#", 1)[0].strip()
    if (value.startswith('"') and value.endswith('"')) or (value.startswith("'") and value.endswith("'")):
        value = value[1:-1]
    return value.strip()


def parse_key_values(path: Path) -> Dict[str, str]:
    out: Dict[str, str] = {}
    if not path.exists():
        return out
    for line in read_text(path).splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#") or "=" not in stripped:
            continue
        key, value = stripped.split("=", 1)
        key = key.strip()
        if key:
            out[key] = clean_value(value)
    return out


def looks_like_main_parameters(path: Path) -> bool:
    values = parse_key_values(path)
    if not values:
        return False
    keys = {key.lower() for key in values}
    return (
        "mode" in keys
        and ("inputpath" in keys or "meteopath" in keys)
        and ("zevap" in keys or "zroot" in keys or "startirrseason" in keys)
    )


def find_case_insensitive(parent: Path, name: str) -> Optional[Path]:
    candidate = parent / name
    if candidate.exists():
        return candidate
    lower_name = name.lower()
    for item in parent.iterdir():
        if item.name.lower() == lower_name:
            return item
    return None


def bat_parameter_candidates(path: Path) -> List[str]:
    text = read_text(path)
    candidates: List[str] = []
    # The common v2 launcher form is: executable -f parameter_file.txt
    for match in re.finditer(r'''(?:^|\s)[-/]f\s+([^\s"']+|"[^"]+"|'[^']+')''', text, flags=re.I | re.M):
        token = match.group(1).strip().strip('\"\'')
        if token.lower().endswith(".txt"):
            candidates.append(token)
    # Fallback: collect text-file tokens from the BAT, then validate them as IdrAgra parameter files.
    for match in re.finditer(r'''([^\s"']+\.txt|"[^"]+\.txt"|'[^']+\.txt')''', text, flags=re.I):
        token = match.group(1).strip().strip('\"\'')
        if token not in candidates:
            candidates.append(token)
    return candidates


def discover_main_file(root: Path) -> Tuple[Path, Optional[Path]]:
    default = find_case_insensitive(root, "idragra_parameters.txt")
    if default is not None and looks_like_main_parameters(default):
        return default, None

    for bat in sorted(root.glob("*.bat")):
        for candidate_name in bat_parameter_candidates(bat):
            candidate = find_case_insensitive(root, candidate_name)
            if candidate is not None and candidate.is_file() and looks_like_main_parameters(candidate):
                return candidate, bat

    candidates = [p for p in sorted(root.glob("*.txt")) if looks_like_main_parameters(p)]
    if len(candidates) == 1:
        return candidates[0], None
    if len(candidates) > 1:
        names = ", ".join(p.name for p in candidates)
        raise FileNotFoundError(
            f"Multiple possible IdrAgra parameter files found in {root}: {names}. "
            "Use the folder with the BAT file that specifies the correct -f file, or rename the desired file."
        )
    raise FileNotFoundError(f"Cannot find an IdrAgra main parameter file in {root}")


def resolve_v2_root_and_main_file(path: Path) -> Tuple[Path, Path, Optional[Path]]:
    path = path.resolve()
    if path.is_file():
        if path.suffix.lower() == ".txt" and looks_like_main_parameters(path):
            return path.parent, path, None
        if path.suffix.lower() == ".bat":
            for candidate_name in bat_parameter_candidates(path):
                candidate = find_case_insensitive(path.parent, candidate_name)
                if candidate is not None and looks_like_main_parameters(candidate):
                    return path.parent, candidate, path
        raise FileNotFoundError(f"Cannot resolve an IdrAgra v2 dataset from file: {path}")

    try:
        main_file, bat_file = discover_main_file(path)
        return path, main_file, bat_file
    except FileNotFoundError:
        pass

    child_matches: List[Tuple[Path, Path, Optional[Path]]] = []
    for child in sorted(p for p in path.iterdir() if p.is_dir()):
        try:
            child_main, child_bat = discover_main_file(child)
            child_matches.append((child, child_main, child_bat))
        except FileNotFoundError:
            continue
    if len(child_matches) == 1:
        return child_matches[0]
    if len(child_matches) > 1:
        names = ", ".join(item[0].name for item in child_matches)
        raise FileNotFoundError(f"Multiple child IdrAgra datasets found in {path}: {names}")
    raise FileNotFoundError(f"Cannot find an IdrAgra main parameter file in {path} or a single child directory")


def bool_from_tf(value: str, default: bool = False) -> bool:
    if value is None:
        return default
    return str(value).strip().upper() in {"T", "TRUE", "1", "YES", "Y"}


def norm_rel_path(value: str) -> Path:
    value = clean_value(value).replace("\\", "/")
    return Path(value)


def fmt_num(value) -> str:
    if value is None:
        return "*"
    if isinstance(value, str):
        return value
    if isinstance(value, float):
        if math.isnan(value):
            return "*"
        if abs(value - round(value)) < 1e-10:
            return str(int(round(value)))
        return ("%.10g" % value)
    return str(value)




def format_table(rows: List[Sequence[object]], tab_size: int = 8, min_gap: int = 2) -> str:
    """Return a whitespace-separated table aligned using tab stops.

    The file uses tab characters, but it may write more than one tab between
    adjacent fields. Column start positions are calculated from the widest value
    in each previous column and rounded up to the next tab stop. This displays
    neatly in editors using standard 8-character tab stops.
    """
    str_rows = [[fmt_num(cell) for cell in row] for row in rows]
    if not str_rows:
        return ""
    col_count = max(len(row) for row in str_rows)
    widths = [0] * col_count
    for row in str_rows:
        for i, value in enumerate(row):
            widths[i] = max(widths[i], len(value))

    starts = [0] * col_count
    for i in range(1, col_count):
        raw_start = starts[i - 1] + widths[i - 1] + min_gap
        starts[i] = ((raw_start + tab_size - 1) // tab_size) * tab_size

    lines: List[str] = []
    for row in str_rows:
        parts: List[str] = []
        col_pos = 0
        for i, value in enumerate(row):
            parts.append(value)
            col_pos += len(value)
            if i == len(row) - 1:
                continue
            target = starts[i + 1]
            spaces_needed = max(1, target - col_pos)
            tabs_needed = max(1, (spaces_needed + tab_size - 1) // tab_size)
            parts.append("\t" * tabs_needed)
            col_pos += tabs_needed * tab_size - (col_pos % tab_size)
        lines.append("".join(parts).rstrip())
    return "\n".join(lines)


def format_delimited_table(rows: List[Sequence[object]], delimiter: str = "\t") -> str:
    """Return a table with exactly one delimiter between fields.

    Use this for wide matrix files such as weather and *_by_year files,
    where extra tabs would be interpreted as empty columns by spreadsheet
    software.
    """
    return "\n".join(delimiter.join(fmt_num(cell) for cell in row) for row in rows)


def parse_float(value: str, default: Optional[float] = None) -> Optional[float]:
    try:
        return float(str(value).strip())
    except Exception:
        return default


def parse_int(value: str, default: Optional[int] = None) -> Optional[int]:
    try:
        return int(float(str(value).strip()))
    except Exception:
        return default


class AscGrid:
    def __init__(self, path: Path, header: Dict[str, float], values: List[float]):
        self.path = path
        self.header = header
        self.values = values
        self.ncols = int(header.get("ncols", 0))
        self.nrows = int(header.get("nrows", 0))
        self.nodata = float(header.get("nodata_value", NODATA_DEFAULT))

    def is_nodata(self, value: float) -> bool:
        return math.isnan(value) or abs(value - self.nodata) < 1e-9

    def row_col(self, flat_index: int) -> Tuple[int, int]:
        """Return zero-based ASC row and column for a flattened raster index."""
        return flat_index // self.ncols, flat_index % self.ncols

    def center_xy(self, flat_index: int) -> Tuple[float, float]:
        row = flat_index // self.ncols
        col = flat_index % self.ncols
        xll = self.header.get("xllcorner", self.header.get("xllcenter", 0.0))
        yll = self.header.get("yllcorner", self.header.get("yllcenter", 0.0))
        cellsize = self.header.get("cellsize", 1.0)
        x = xll + (col + 0.5) * cellsize
        y = yll + (self.nrows - row - 0.5) * cellsize
        return x, y


def read_asc(path: Path) -> AscGrid:
    lines = read_text(path).splitlines()
    header: Dict[str, float] = {}
    data_start = 0
    for i, line in enumerate(lines):
        parts = line.strip().split()
        if len(parts) >= 2 and parts[0].lower() in {
            "ncols", "nrows", "xllcorner", "yllcorner", "xllcenter", "yllcenter", "cellsize", "nodata_value"
        }:
            try:
                header[parts[0].lower()] = float(parts[1])
            except ValueError:
                pass
            data_start = i + 1
        elif header:
            data_start = i
            break
    values: List[float] = []
    for line in lines[data_start:]:
        for part in line.strip().split():
            try:
                values.append(float(part))
            except ValueError:
                values.append(float("nan"))
    expected = int(header.get("ncols", 0) * header.get("nrows", 0))
    if expected and len(values) != expected:
        raise ValueError(f"{path}: expected {expected} raster values, found {len(values)}")
    return AscGrid(path, header, values)


def find_existing(root: Path, *names: str) -> Optional[Path]:
    for name in names:
        p = root / name
        if p.exists():
            return p
    return None


def parse_v2_table(path: Path, start_token: str = "table", end_token: str = "endtable") -> List[List[str]]:
    rows: List[List[str]] = []
    in_table = False
    for raw in read_text(path).splitlines():
        line_no_comment = raw.split("#", 1)[0].strip()
        if not line_no_comment:
            continue
        low = line_no_comment.lower().replace(" ", "")
        if low.startswith(start_token.lower()) or low.startswith((start_token + "=").lower()):
            in_table = True
            continue
        if low.startswith(end_token.lower()) or low.startswith((end_token + "=").lower()):
            break
        if in_table:
            rows.append(line_no_comment.split())
    return rows


def parse_control_cell_rows(path: Path) -> Tuple[Optional[List[str]], List[List[str]]]:
    """Read v2 cells.txt table rows, preserving a possible header row."""
    if not path.exists():
        return None, []
    rows = parse_v2_table(path)
    if not rows:
        return None, []
    first = [token.lower() for token in rows[0]]
    header_tokens = {"id", "cell", "cell_id", "cellid", "x", "y", "row", "col", "column"}
    if any(token in header_tokens for token in first):
        return rows[0], rows[1:]
    return None, rows


def parse_control_cells(path: Path) -> List[str]:
    """Return the first field of each cells.txt row. Kept for compatibility."""
    _, rows = parse_control_cell_rows(path)
    return [row[0] for row in rows if row]


def parse_date_dmy(text: str) -> dt.date:
    return dt.datetime.strptime(text.strip(), "%d/%m/%Y").date()


def is_leap_year(year: int) -> bool:
    return year % 4 == 0 and (year % 100 != 0 or year % 400 == 0)


def doy_to_date(year: int, doy: int) -> dt.date:
    return dt.date(year, 1, 1) + dt.timedelta(days=max(1, doy) - 1)


def doy_to_v3_month_day(doy: int, start: dt.date, end: dt.date) -> str:
    """Convert a v2 irrigation-season DOY to a v3 recurring month-day token.

    v3 accepts yyyy-mm-dd, ****-mm-dd and mm-dd. For v2 DOY values, use
    ****-mm-dd so the irrigation season is repeated every simulation year. The
    DOY calendar is non-leap by default. If the simulation spans exactly one
    year and that year is leap, interpret the DOY in that leap year instead.
    """
    one_year = start.year == end.year
    year = start.year if (one_year and is_leap_year(start.year)) else 2001
    max_doy = 366 if is_leap_year(year) else 365
    doy = max(1, min(int(doy), max_doy))
    date = dt.date(year, 1, 1) + dt.timedelta(days=doy - 1)
    return f"****-{date.month:02d}-{date.day:02d}"


def output_timestep_from_v2(params: Dict[str, str]) -> str:
    """Convert the v2 periodic-output settings to the v3 time_step token.

    v2 MonthlyFlag=T means monthly output. With MonthlyFlag=F, DeltaDate
    gives the interval in days. v3 has named tokens for 1 and 7 days, and
    accepts the generic '<N>d' form for all other positive intervals.
    StartDate and EndDate are intentionally ignored for now.
    """
    if bool_from_tf(params.get("MonthlyFlag", "F")):
        return "monthly"

    delta_days = parse_int(params.get("DeltaDate", "1"), 1) or 1
    delta_days = max(1, delta_days)
    if delta_days == 1:
        return "daily"
    if delta_days == 7:
        return "weekly"
    return f"{delta_days}d"


def irrigation_season_value_to_v3(value: str, start: dt.date, end: dt.date, default_doy: int) -> str:
    """Return a v3 irrigation-season date token from a v2 value.

    Integer values are interpreted as DOY. Existing yyyy-mm-dd, ****-mm-dd,
    mm-dd, yyyy/mm/dd, ****/mm/dd or mm/dd values are normalized and passed on.
    """
    raw = clean_value(value or "")
    if not raw:
        return doy_to_v3_month_day(default_doy, start, end)
    if re.fullmatch(r"\d{1,3}", raw):
        return doy_to_v3_month_day(int(raw), start, end)
    normalized = raw.replace("/", "-")
    if re.fullmatch(r"\*{4}-\d{1,2}-\d{1,2}", normalized):
        _, month, day = normalized.split("-")
        return f"****-{int(month):02d}-{int(day):02d}"
    if re.fullmatch(r"\d{1,2}-\d{1,2}", normalized):
        month, day = normalized.split("-")
        return f"****-{int(month):02d}-{int(day):02d}"
    if re.fullmatch(r"\d{4}-\d{1,2}-\d{1,2}", normalized):
        year, month, day = normalized.split("-")
        return f"{int(year):04d}-{int(month):02d}-{int(day):02d}"
    return raw


def date_range(start: dt.date, end: dt.date) -> List[dt.date]:
    days = (end - start).days
    if days < 0:
        raise ValueError(f"Invalid date range {start} to {end}")
    return [start + dt.timedelta(days=i) for i in range(days + 1)]


class Station:
    def __init__(self, station_id: int, file_name: str, path: Path, x: Optional[float], y: Optional[float]):
        self.station_id = station_id
        self.file_name = file_name
        self.path = path
        self.x = x
        self.y = y
        self.lat: Optional[float] = None
        self.alt: Optional[float] = None
        self.start: Optional[dt.date] = None
        self.end: Optional[dt.date] = None
        self.columns: List[str] = []
        self.rows_by_date: Dict[dt.date, Dict[str, float]] = {}


def parse_station_file(path: Path, fallback_id: Optional[int] = None) -> Tuple[int, Optional[float], Optional[float], dt.date, dt.date, List[str], Dict[dt.date, Dict[str, float]]]:
    lines = [ln for ln in read_text(path).splitlines() if ln.strip()]
    if len(lines) < 5:
        raise ValueError(f"Weather station file is too short: {path}")

    station_id = fallback_id
    m_id = re.search(r"(?:Id\s*stazione|station)\s*:\s*(\d+)", lines[0], flags=re.I)
    if m_id:
        station_id = int(m_id.group(1))
    if station_id is None:
        m_name = re.search(r"(\d+)", path.stem)
        if not m_name:
            raise ValueError(f"Cannot determine station id for {path}")
        station_id = int(m_name.group(1))

    lat_alt = [parse_float(x) for x in lines[1].split()[:2]]
    lat = lat_alt[0] if len(lat_alt) > 0 else None
    alt = lat_alt[1] if len(lat_alt) > 1 else None

    m_dates = re.search(r"(\d{2}/\d{2}/\d{4})\s*[-]+>\s*(\d{2}/\d{2}/\d{4})", lines[2])
    if not m_dates:
        raise ValueError(f"Cannot parse date range in {path}: {lines[2]}")
    start = parse_date_dmy(m_dates.group(1))
    end = parse_date_dmy(m_dates.group(2))
    columns = lines[3].split()
    dates = date_range(start, end)
    data_lines = lines[4:]
    if len(data_lines) < len(dates):
        raise ValueError(f"{path}: expected at least {len(dates)} data rows, found {len(data_lines)}")
    rows_by_date: Dict[dt.date, Dict[str, float]] = {}
    for d, raw in zip(dates, data_lines):
        parts = raw.split()
        if len(parts) < len(columns):
            raise ValueError(f"{path}: too few values on {d}: {raw}")
        rows_by_date[d] = {col: float(val) for col, val in zip(columns, parts)}
    return station_id, lat, alt, start, end, columns, rows_by_date


def parse_weather_stations(path: Path, meteo_path: Path) -> Dict[int, Station]:
    rows = parse_v2_table(path, start_token="table", end_token="endtable")
    stations: Dict[int, Station] = {}
    for row in rows:
        if not row or row[0].lower() in {"sar.dat", "filename", "file", "station"}:
            continue
        file_name = row[0]
        x = parse_float(row[1]) if len(row) > 1 else None
        y = parse_float(row[2]) if len(row) > 2 else None
        fallback_id = parse_int(Path(file_name).stem)
        full_path = meteo_path / file_name
        station_id, lat, alt, start, end, columns, rows = parse_station_file(full_path, fallback_id)
        st = Station(station_id, file_name, full_path, x, y)
        st.lat, st.alt, st.start, st.end, st.columns, st.rows_by_date = lat, alt, start, end, columns, rows
        stations[station_id] = st
    if not stations:
        raise ValueError(f"No weather stations found in {path}")
    return stations


def split_transpirative_layers(total_mm: float, max_thickness_mm: float) -> List[float]:
    if total_mm <= 0:
        return []
    if max_thickness_mm <= 0:
        raise ValueError("max layer thickness must be positive")
    n = max(1, int(math.ceil(total_mm / max_thickness_mm)))
    each = total_mm / n
    layers = [each for _ in range(n)]
    # Avoid outputs such as 299.999999999 due to binary rounding.
    return [round(x, 6) for x in layers]


def copy_crop_files(v2_root: Path, out_input: Path, warnings: List[str], add_root_distrib: bool = True) -> None:
    src = v2_root / "landuses" / "crop_parameters"
    dst = out_input / "Crop"
    dst.mkdir(parents=True, exist_ok=True)
    if not src.exists():
        warnings.append(f"Crop parameter folder not found: {src}")
        return
    for file in sorted(src.glob("*.tab")):
        text = read_text(file)
        if add_root_distrib and re.search(r"^\s*root_distrib\s*=", text, flags=re.I | re.M) is None:
            add_line = "root_distrib = 0.0  # v3 default; do not map from v2 RFt\n"
            marker = re.search(r"(^\s*#\s*Add here extra option\(s\).*?$)", text, flags=re.I | re.M)
            if marker:
                insert_at = marker.end()
                text = text[:insert_at] + "\n" + add_line + text[insert_at:]
            else:
                table_marker = re.search(r"^\s*#\s*table of GDD", text, flags=re.I | re.M)
                if table_marker:
                    text = text[:table_marker.start()] + add_line + "\n" + text[table_marker.start():]
                else:
                    text = text.rstrip() + "\n" + add_line
        write_text(dst / file.name, text)


def remove_v2_only_irrigation_method_params(text: str) -> str:
    """Remove v2-only irrigation-method parameters that are no longer used by v3."""
    deprecated = {"min_a", "max_a", "min_b", "max_b"}
    kept: List[str] = []
    for line in text.splitlines():
        stripped = line.lstrip()
        if stripped.startswith("#"):
            kept.append(line)
            continue
        match = re.match(r"\s*([A-Za-z_][A-Za-z0-9_]*)\s*=", line)
        if match and match.group(1).lower() in deprecated:
            continue
        kept.append(line)
    return "\n".join(kept) + ("\n" if text.endswith("\n") or kept else "")


def add_eff_to_irrigation_method(text: str, fallback_eff: Optional[float]) -> str:
    if re.search(r"^\s*eff\s*=", text, flags=re.I | re.M):
        return text
    eff = fallback_eff
    m = re.search(r"Irrigation efficiency\s*:\s*([0-9.+-Ee]+)", text, flags=re.I)
    if m:
        eff = parse_float(m.group(1), fallback_eff)
    if eff is None:
        return text
    lines = text.splitlines()
    out: List[str] = []
    inserted = False
    for line in lines:
        out.append(line)
        if not inserted and re.search(r"Irrigation efficiency\s*:", line, flags=re.I):
            out.append(f"eff = {fmt_num(eff)}")
            inserted = True
    if not inserted:
        # Put it after Id if possible.
        out = []
        for line in lines:
            out.append(line)
            if not inserted and re.match(r"\s*Id\s*=", line, flags=re.I):
                out.append(f"eff = {fmt_num(eff)}")
                inserted = True
    if not inserted:
        out.append(f"eff = {fmt_num(eff)}")
    return "\n".join(out) + "\n"


def copy_irrigation_methods(v2_root: Path, out_input: Path, geodata: Path, active_indices: List[int], warnings: List[str]) -> None:
    src = v2_root / "irrmethods"
    dst = out_input / "Irrigation" / "Methods"
    dst.mkdir(parents=True, exist_ok=True)
    if not src.exists():
        warnings.append(f"Irrigation methods folder not found: {src}")
        return

    method_files = [
        p.name
        for p in sorted(src.glob("*.txt"))
        if re.match(r"\s*\d+_", p.stem)
    ]

    written_ids: set[int] = set()
    for name in method_files:
        src_file = src / name
        if not src_file.exists():
            warnings.append(f"Irrigation method listed but not found: {src_file}")
            continue
        text = read_text(src_file)
        text = remove_v2_only_irrigation_method_params(text)
        id_match = re.search(r"^\s*id\s*=\s*(\d+)\b", text, flags=re.I | re.M)
        name_match = re.match(r"\s*(\d+)", src_file.stem)
        if id_match:
            method_id = int(id_match.group(1))
        elif name_match:
            method_id = int(name_match.group(1))
        else:
            warnings.append(f"Cannot determine irrigation method ID: {src_file}")
            continue
        if method_id < 1 or method_id > 999:
            warnings.append(f"Irrigation method ID must be between 1 and 999: {src_file}")
            continue
        if method_id in written_ids:
            warnings.append(f"Duplicate irrigation method ID {method_id}: {src_file}")
            continue
        written_ids.add(method_id)
        # Do not promote v2 commented irrigation-efficiency notes into active v3 parameters.
        # Spatial application efficiency, when present, is written to Irrigation/appl_eff_by_year.txt.
        suffix = re.sub(r"^\s*\d+\s*[_-]*", "", src_file.stem).strip()
        output_name = f"{method_id}_{suffix}.txt" if suffix else f"{method_id}.txt"
        write_text(dst / output_name, text)


def parse_landuse_rows(path: Path) -> List[Tuple[str, List[str]]]:
    parsed: List[Tuple[str, List[str]]] = []
    for raw in read_text(path).splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        low = line.lower().replace(" ", "")
        if low.startswith("endtable"):
            break
        row = line.split()
        if not row or row[0].lower() in {"cr_id", "id", "table", "table="}:
            continue
        crop_names = row[1:]
        parsed.append((row[0], crop_names))
    return parsed


def write_landuse_db(v2_root: Path, out_input: Path, warnings: List[str]) -> None:
    src = v2_root / "landuses" / "soil_uses.txt"
    dst = out_input / "Landuse" / "Landuse_db.txt"
    dst.parent.mkdir(parents=True, exist_ok=True)
    if not src.exists():
        warnings.append(f"Landuse file not found: {src}")
        rows = [["ID", "is_urb", "crop1", "crop2", "crop3", "crop4"]]
        write_text(dst, "# generated by converter\n" + format_table(rows) + "\n")
        return
    rows: List[List[object]] = [["ID", "is_urb", "crop1", "crop2", "crop3", "crop4"]]
    for lu_id, crops in parse_landuse_rows(src):
        clean_crops = ["" if c == "*" else c for c in crops[:4]]
        while len(clean_crops) < 4:
            clean_crops.append("")
        rows.append([lu_id, "0"] + clean_crops)
    write_text(dst, "# generated from v2 landuses/soil_uses.txt\n" + format_table(rows) + "\n")


def select_base_landuse_grid(geodata: Path) -> Optional[Path]:
    base = geodata / "soiluse.asc"
    if base.exists():
        return base
    yearly = sorted(geodata.glob("soiluse_*.asc"))
    return yearly[0] if yearly else None


def active_cell_indices(geodata: Path, warnings: List[str]) -> Tuple[List[int], AscGrid]:
    domain_path = geodata / "domain.asc"
    if domain_path.exists():
        grid = read_asc(domain_path)
        active = [i for i, v in enumerate(grid.values) if (not grid.is_nodata(v)) and v != 0]
        return active, grid
    # Fallback to the first ASC in geodata.
    asc_files = sorted(geodata.glob("*.asc"))
    if not asc_files:
        raise FileNotFoundError(f"No ASC grids found in {geodata}")
    warnings.append("domain.asc not found; using all non-nodata cells from the first ASC grid")
    grid = read_asc(asc_files[0])
    active = [i for i, v in enumerate(grid.values) if not grid.is_nodata(v)]
    return active, grid


def domain_cell_ids(active_indices: List[int]) -> List[str]:
    """Assign v3 cell IDs from the active cells in the domain raster.

    ASC grids are read in their natural row-major order: left-to-right within
    each row, and top-to-bottom across rows. Active cells receive IDs starting
    from 1 in that order.
    """
    return [str(i + 1) for i in range(len(active_indices))]


def _norm_column_name(value: str) -> str:
    return re.sub(r"[^a-z0-9]", "", value.lower())


def _header_index(header: Optional[List[str]], names: Sequence[str]) -> Optional[int]:
    if not header:
        return None
    wanted = {_norm_column_name(name) for name in names}
    for i, token in enumerate(header):
        if _norm_column_name(token) in wanted:
            return i
    return None


def _value_at(row: List[str], index: Optional[int]) -> Optional[str]:
    if index is None or index < 0 or index >= len(row):
        return None
    return row[index]


def _parse_float_token(value: Optional[str]) -> Optional[float]:
    if value is None:
        return None
    try:
        return float(str(value).replace(",", "."))
    except Exception:
        return None


def _parse_int_token(value: Optional[str]) -> Optional[int]:
    parsed = _parse_float_token(value)
    if parsed is None or not math.isfinite(parsed):
        return None
    rounded = int(round(parsed))
    if abs(parsed - rounded) > 1e-6:
        return None
    return rounded


def _domain_bounds(grid: AscGrid) -> Tuple[float, float, float, float]:
    xll = grid.header.get("xllcorner", grid.header.get("xllcenter", 0.0))
    yll = grid.header.get("yllcorner", grid.header.get("yllcenter", 0.0))
    cellsize = grid.header.get("cellsize", 1.0)
    return xll, xll + grid.ncols * cellsize, yll, yll + grid.nrows * cellsize


def _coords_in_domain(grid: AscGrid, x: float, y: float) -> bool:
    xmin, xmax, ymin, ymax = _domain_bounds(grid)
    cellsize = grid.header.get("cellsize", 1.0)
    tol = max(abs(cellsize), 1.0) * 1e-6
    return (xmin - tol) <= x <= (xmax + tol) and (ymin - tol) <= y <= (ymax + tol)


def _flat_index_from_xy(grid: AscGrid, x: float, y: float) -> Optional[int]:
    if not _coords_in_domain(grid, x, y):
        return None
    xll = grid.header.get("xllcorner", grid.header.get("xllcenter", 0.0))
    yll = grid.header.get("yllcorner", grid.header.get("yllcenter", 0.0))
    cellsize = grid.header.get("cellsize", 1.0)
    col = int(math.floor((x - xll) / cellsize))
    row_from_bottom = int(math.floor((y - yll) / cellsize))
    # If a coordinate lies exactly on the upper/right border, clamp it inside.
    col = max(0, min(grid.ncols - 1, col))
    row_from_bottom = max(0, min(grid.nrows - 1, row_from_bottom))
    row = grid.nrows - 1 - row_from_bottom
    return row * grid.ncols + col


def _flat_index_from_row_col(grid: AscGrid, row_value: int, col_value: int) -> Optional[int]:
    # Accept both 1-based and 0-based row/column coordinates. Reported rows/cols
    # in the conversion report are always 1-based ASC row/column positions.
    if 1 <= row_value <= grid.nrows and 1 <= col_value <= grid.ncols:
        row = row_value - 1
        col = col_value - 1
    elif 0 <= row_value < grid.nrows and 0 <= col_value < grid.ncols:
        row = row_value
        col = col_value
    else:
        return None
    return row * grid.ncols + col


XY_MODE_PRIORITIES_INTEGER = ["grid_x_col_y_row", "grid_x_row_y_col", "map_coordinates"]
XY_MODE_PRIORITIES_NONINTEGER = ["map_coordinates", "grid_x_col_y_row", "grid_x_row_y_col"]


def _xy_mode_label(mode: str) -> str:
    labels = {
        "map_coordinates": "x/y map coordinates",
        "grid_x_col_y_row": "x/y grid indices (X=column, Y=row)",
        "grid_x_row_y_col": "x/y grid indices (X=row, Y=column)",
    }
    return labels.get(mode, mode)


def _flat_index_from_xy_mode(grid: AscGrid, x: float, y: float, mode: str) -> Optional[int]:
    """Return the ASC flat index for one interpretation of a cells.txt X/Y pair.

    v2 cells.txt files encountered in practice may use X/Y either as map
    coordinates or as ASC-grid indices. When they are grid indices, different
    workflows may write X as the column index or as the row index. This helper
    supports both conventions without assuming that a one-row/one-column domain
    is a special case.
    """
    if mode == "map_coordinates":
        return _flat_index_from_xy(grid, x, y)

    xi = _parse_int_token(str(x))
    yi = _parse_int_token(str(y))
    if xi is None or yi is None:
        return None

    if mode == "grid_x_col_y_row":
        return _flat_index_from_row_col(grid, row_value=yi, col_value=xi)
    if mode == "grid_x_row_y_col":
        return _flat_index_from_row_col(grid, row_value=xi, col_value=yi)
    return None


def _xy_mode_candidates(grid: AscGrid, x: float, y: float) -> Dict[str, Optional[int]]:
    return {
        "map_coordinates": _flat_index_from_xy_mode(grid, x, y, "map_coordinates"),
        "grid_x_col_y_row": _flat_index_from_xy_mode(grid, x, y, "grid_x_col_y_row"),
        "grid_x_row_y_col": _flat_index_from_xy_mode(grid, x, y, "grid_x_row_y_col"),
    }


def _choose_xy_mapping_mode(
    rows: List[List[str]],
    x_idx: Optional[int],
    y_idx: Optional[int],
    domain_grid: AscGrid,
    active_lookup: Dict[int, Tuple[int, str]],
) -> Optional[str]:
    """Choose a single, generic interpretation for cells.txt X/Y columns.

    The choice is made by scoring all control-cell rows, rather than by special
    casing domains that happen to have one row or one column. For each possible
    interpretation, the score counts how many rows map into active domain cells
    and, secondarily, how many rows map inside the ASC grid at all.
    """
    if x_idx is None or y_idx is None:
        return None

    scores = {mode: {"active": 0, "valid": 0} for mode in XY_MODE_PRIORITIES_INTEGER}
    any_noninteger = False
    considered = 0

    for row in rows:
        x_value = _parse_float_token(_value_at(row, x_idx))
        y_value = _parse_float_token(_value_at(row, y_idx))
        if x_value is None or y_value is None:
            continue
        considered += 1
        if _parse_int_token(str(x_value)) is None or _parse_int_token(str(y_value)) is None:
            any_noninteger = True
        for mode, flat_index in _xy_mode_candidates(domain_grid, x_value, y_value).items():
            if flat_index is not None:
                scores[mode]["valid"] += 1
                if flat_index in active_lookup:
                    scores[mode]["active"] += 1

    if considered == 0:
        return None

    priority = XY_MODE_PRIORITIES_NONINTEGER if any_noninteger else XY_MODE_PRIORITIES_INTEGER
    best_mode = None
    best_tuple = (-1, -1, -1)
    # Later negative priority rank means earlier modes win ties.
    for priority_rank, mode in enumerate(priority):
        score = scores[mode]
        candidate_tuple = (score["active"], score["valid"], -priority_rank)
        if candidate_tuple > best_tuple:
            best_tuple = candidate_tuple
            best_mode = mode

    if best_tuple[0] <= 0 and best_tuple[1] <= 0:
        return None
    return best_mode


def build_control_cell_mapping(
    cells_path: Path,
    domain_grid: AscGrid,
    active_indices: List[int],
    cell_ids: List[str],
    warnings: List[str],
) -> Tuple[List[str], List[List[object]]]:
    """Map v2 cells.txt control entries onto generated v3 sequential cell IDs.

    v3 cell IDs are generated from active cells in domain.asc. This function
    maps v2 control-cell entries to that new ID system. If cells.txt contains
    X/Y columns, their meaning is inferred generically by testing three possible
    interpretations across all rows: map coordinates, grid indices with
    X=column/Y=row, and grid indices with X=row/Y=column. The interpretation
    that maps the most rows into active domain cells is used and reported.
    """
    active_lookup = {idx: (pos, cell_ids[pos]) for pos, idx in enumerate(active_indices)}
    header, rows = parse_control_cell_rows(cells_path)
    mapping_rows: List[List[object]] = [[
        "v2_entry", "v2_id", "v2_x", "v2_y", "v3_cell", "asc_row", "asc_col",
        "center_x", "center_y", "method", "status",
    ]]
    mapped_ids: List[str] = []
    seen_ids = set()
    if not rows:
        return [], mapping_rows

    id_idx = _header_index(header, ["id", "cell", "cell_id", "cellid"])
    x_idx = _header_index(header, ["x", "xcoord", "coordx", "xcenter", "centerx", "easting"])
    y_idx = _header_index(header, ["y", "ycoord", "coordy", "ycenter", "centery", "northing"])
    row_idx = _header_index(header, ["row", "r", "i"])
    col_idx = _header_index(header, ["col", "column", "c", "j"])

    # Headerless legacy files are often ID X Y. Treat columns 2 and 3 as a
    # possible X/Y pair, but only if they can be mapped by the generic scorer.
    inferred_xy_from_headerless = False
    if header is None and x_idx is None and y_idx is None and rows and all(len(row) >= 3 for row in rows):
        x_idx, y_idx = 1, 2
        inferred_xy_from_headerless = True

    xy_mode = _choose_xy_mapping_mode(rows, x_idx, y_idx, domain_grid, active_lookup)
    if inferred_xy_from_headerless and xy_mode is None:
        x_idx, y_idx = None, None

    for n, row in enumerate(rows, start=1):
        if not row:
            continue
        v2_entry = " ".join(row)
        v2_id = _value_at(row, id_idx) if id_idx is not None else row[0]
        x_value = _parse_float_token(_value_at(row, x_idx))
        y_value = _parse_float_token(_value_at(row, y_idx))
        method = ""
        status = "unmapped"
        flat_index: Optional[int] = None

        # Header-guided or inferred x/y mapping, using the globally selected
        # interpretation. If a row fails under that interpretation, try the
        # other x/y interpretations for that row before falling back to ID.
        if x_value is not None and y_value is not None:
            if xy_mode is not None:
                flat_index = _flat_index_from_xy_mode(domain_grid, x_value, y_value, xy_mode)
                method = _xy_mode_label(xy_mode)
            if flat_index is None:
                for fallback_mode in XY_MODE_PRIORITIES_INTEGER:
                    if fallback_mode == xy_mode:
                        continue
                    candidate = _flat_index_from_xy_mode(domain_grid, x_value, y_value, fallback_mode)
                    if candidate is not None:
                        flat_index = candidate
                        method = _xy_mode_label(fallback_mode) + " (row fallback)"
                        break

        # Header-guided row/column mapping.
        if flat_index is None and row_idx is not None and col_idx is not None:
            rv = _parse_int_token(_value_at(row, row_idx))
            cv = _parse_int_token(_value_at(row, col_idx))
            if rv is not None and cv is not None:
                flat_index = _flat_index_from_row_col(domain_grid, rv, cv)
                method = "row/column"

        # Fallback: assume the v2 ID is the same active-domain sequential order.
        if flat_index is None:
            id_int = _parse_int_token(v2_id)
            if id_int is not None and 1 <= id_int <= len(active_indices):
                flat_index = active_indices[id_int - 1]
                method = "sequential active-domain ID"

        v3_cell = "*"
        asc_row = "*"
        asc_col = "*"
        center_x = "*"
        center_y = "*"
        if flat_index is not None and flat_index in active_lookup:
            pos, v3_cell = active_lookup[flat_index]
            row0, col0 = domain_grid.row_col(flat_index)
            asc_row = row0 + 1
            asc_col = col0 + 1
            center_x, center_y = domain_grid.center_xy(flat_index)
            status = "mapped"
            if v3_cell not in seen_ids:
                mapped_ids.append(v3_cell)
                seen_ids.add(v3_cell)
            else:
                status = "mapped duplicate"
        elif flat_index is not None:
            status = "outside active domain"

        mapping_rows.append([
            v2_entry, v2_id or "*", x_value if x_value is not None else "*", y_value if y_value is not None else "*",
            v3_cell, asc_row, asc_col, center_x, center_y, method or "*", status,
        ])

    failed = sum(1 for row in mapping_rows[1:] if str(row[-1]).startswith("unmapped") or row[-1] == "outside active domain")
    if failed:
        warnings.append(f"{failed} v2 control-cell entry/entries could not be mapped to active domain.asc cells")
    if rows and not mapped_ids:
        warnings.append("v2 cells.txt contains control-cell entries, but none were mapped; v3 control_cells will be empty")
    return mapped_ids, mapping_rows

def grid_values(path: Optional[Path], active_indices: List[int], default, cast=None) -> List:
    if path is None or not path.exists():
        return [default for _ in active_indices]
    grid = read_asc(path)
    out = []
    for i in active_indices:
        v = grid.values[i]
        if grid.is_nodata(v):
            out.append(default)
        elif cast:
            out.append(cast(v))
        else:
            out.append(v)
    return out


def encoded_station_weight(value: float, station_ids: Sequence[int]) -> Optional[Tuple[int, float]]:
    if math.isnan(value) or value <= -9000:
        return None
    sid_floor = int(math.floor(value))
    frac = value - sid_floor
    if sid_floor in station_ids:
        return sid_floor, frac if frac > 0 else 1.0
    sid_round = int(round(value))
    if sid_round in station_ids:
        return sid_round, 1.0
    # Some rasters may store station rank instead of station id.
    rank = int(round(value))
    if 1 <= rank <= len(station_ids):
        return station_ids[rank - 1], 1.0
    return None


def compute_weather_weights(
    geodata: Path,
    active_indices: List[int],
    domain_grid: AscGrid,
    stations: Dict[int, Station],
    n_nearest: int,
    warnings: List[str],
) -> List[Dict[int, float]]:
    station_ids = sorted(stations)
    meteo_grids = []
    for p in sorted(geodata.glob("meteo_*.asc"), key=lambda p: int(re.search(r"(\d+)", p.stem).group(1)) if re.search(r"(\d+)", p.stem) else 0):
        meteo_grids.append(read_asc(p))

    weights_per_cell: List[Dict[int, float]] = []
    if meteo_grids:
        for idx in active_indices:
            weights: Dict[int, float] = defaultdict(float)
            for grid in meteo_grids:
                item = encoded_station_weight(grid.values[idx], station_ids)
                if item is None:
                    continue
                sid, w = item
                weights[sid] += w
            total = sum(weights.values())
            if total > 0:
                weights_per_cell.append({sid: w / total for sid, w in weights.items()})
            else:
                weights_per_cell.append({})
        missing = sum(1 for w in weights_per_cell if not w)
        if missing == 0:
            return weights_per_cell
        warnings.append(f"Meteo weight rasters were incomplete for {missing} cells; falling back to IDW for those cells")
    else:
        warnings.append("No meteo_*.asc rasters found; computing weather interpolation weights from station and cell coordinates")
        weights_per_cell = [{} for _ in active_indices]

    for pos, idx in enumerate(active_indices):
        if weights_per_cell[pos]:
            continue
        if len(stations) == 1:
            weights_per_cell[pos] = {next(iter(stations)): 1.0}
            continue
        x, y = domain_grid.center_xy(idx)
        distances: List[Tuple[float, int]] = []
        for sid, st in stations.items():
            if st.x is None or st.y is None:
                continue
            d = math.hypot(x - st.x, y - st.y)
            distances.append((d, sid))
        if not distances:
            weights_per_cell[pos] = {next(iter(stations)): 1.0}
            continue
        distances.sort()
        nearest = distances[: max(1, min(n_nearest, len(distances)))]
        if nearest[0][0] < 1e-12:
            weights_per_cell[pos] = {nearest[0][1]: 1.0}
        else:
            inv = [(1.0 / (d * d), sid) for d, sid in nearest]
            total = sum(w for w, _ in inv)
            weights_per_cell[pos] = {sid: w / total for w, sid in inv}
    return weights_per_cell


def _compress_weather_weights(
    weights: List[Dict[int, float]],
) -> Tuple[List[Tuple[Tuple[int, float], ...]], List[int]]:
    """Deduplicate identical cell interpolation-weight combinations.

    Large domains often contain many cells with exactly the same station
    weights. Computing each unique combination once per day can substantially
    reduce weather conversion time without changing the generated values.
    """
    unique: List[Tuple[Tuple[int, float], ...]] = []
    index_by_signature: Dict[Tuple[Tuple[int, float], ...], int] = {}
    cell_to_unique: List[int] = []

    for weight_map in weights:
        signature = tuple(sorted(weight_map.items()))
        unique_index = index_by_signature.get(signature)
        if unique_index is None:
            unique_index = len(unique)
            index_by_signature[signature] = unique_index
            unique.append(signature)
        cell_to_unique.append(unique_index)
    return unique, cell_to_unique


def write_weather_files(
    v2_root: Path,
    out_input: Path,
    params: Dict[str, str],
    geodata: Path,
    active_indices: List[int],
    domain_grid: AscGrid,
    warnings: List[str],
    weather_decimals: int,
) -> Tuple[dt.date, dt.date, Dict[int, Station], List[Dict[int, float]]]:
    """Spatialize station weather and stream all seven output files at once.

    The previous implementation rebuilt a complete in-memory table and repeated
    the date/cell/station interpolation loop separately for every weather
    variable. This version performs the interpolation once per day for all
    variables, reuses identical weight combinations, and writes rows directly
    to buffered files.
    """
    meteo_path = v2_root / norm_rel_path(params.get("MeteoPath", "meteodata"))
    station_list = v2_root / params.get("MeteoFileName", "weather_stations.dat")
    stations = parse_weather_stations(station_list, meteo_path)
    starts = [s.start for s in stations.values() if s.start]
    ends = [s.end for s in stations.values() if s.end]
    start = max(starts)
    end = min(ends)
    dates = date_range(start, end)
    n_nearest = parse_int(params.get("MeteoStatWeightNum", "5"), 5) or 5
    progress(f"Using up to {n_nearest} nearest meteorological station(s) for weather interpolation")
    weights = compute_weather_weights(geodata, active_indices, domain_grid, stations, n_nearest, warnings)

    variable_map = [
        ("temp_max.txt", "T_max"),
        ("temp_min.txt", "T_min"),
        ("rain.txt", "P_tot"),
        ("hum_max.txt", "U_max"),
        ("hum_min.txt", "U_min"),
        ("wind.txt", "V_med"),
        ("rad.txt", "RG_CORR"),
    ]
    out_dir = out_input / "Weather"
    out_dir.mkdir(parents=True, exist_ok=True)

    unique_weights, cell_to_unique = _compress_weather_weights(weights)
    progress(
        f"Weather interpolation uses {len(unique_weights)} unique weight combination(s) "
        f"across {len(active_indices)} cell(s)"
    )
    progress(f"Weather values will be written with up to {weather_decimals} decimal place(s)")

    header = "Date\t" + "\t".join(f"cell{i + 1}" for i in range(len(active_indices))) + "\n"
    handles = []
    try:
        for out_name, col in variable_map:
            progress(f"Opening weather file {out_name} ({col})")
            handle = (out_dir / out_name).open("w", encoding="utf-8", newline="\n", buffering=1024 * 1024)
            handle.write("# generated from v2 station weather files\n")
            handle.write(header)
            handles.append(handle)

        total_days = len(dates)
        report_every = max(1, total_days // 10)
        columns = [col for _, col in variable_map]

        for day_index, current_date in enumerate(dates, start=1):
            # Resolve station dictionaries once for this date and convert each
            # station row into a fixed tuple in output-variable order.
            station_values: Dict[int, Tuple[float, ...]] = {}
            for sid, station in stations.items():
                try:
                    day_row = station.rows_by_date[current_date]
                    station_values[sid] = tuple(day_row[col] for col in columns)
                except KeyError as exc:
                    raise KeyError(
                        f"Missing weather column/date {exc.args[0]}/{current_date} for station {sid}"
                    ) from exc

            # Calculate each distinct spatial interpolation only once.
            interpolated: List[Tuple[float, ...]] = []
            for signature in unique_weights:
                sums = [0.0] * len(columns)
                for sid, weight in signature:
                    values = station_values[sid]
                    for variable_index, station_value in enumerate(values):
                        sums[variable_index] += weight * station_value
                interpolated.append(tuple(round(value, weather_decimals) for value in sums))

            # Build and stream one row to every weather file. Only the compact
            # unique-result lookup is repeated for individual cells.
            line_parts = [[current_date.isoformat()] for _ in variable_map]
            for unique_index in cell_to_unique:
                values = interpolated[unique_index]
                for variable_index, value in enumerate(values):
                    line_parts[variable_index].append(fmt_num(value))
            for handle, parts in zip(handles, line_parts):
                handle.write("\t".join(parts) + "\n")

            if day_index == total_days or day_index % report_every == 0:
                progress(f"Weather rows written: {day_index}/{total_days} days")
    finally:
        for handle in handles:
            handle.close()

    return start, end, stations, weights


def write_co2(v2_root: Path, out_input: Path, warnings: List[str]) -> bool:
    src = v2_root / "CO2_conc.dat"
    if not src.exists():
        warnings.append("CO2_conc.dat not found; fixed_canopy_res will be enabled in the main file")
        return False
    rows: List[Tuple[str, str]] = []
    for raw in read_text(src).splitlines():
        stripped = raw.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.replace("\t", " ").split()
        if not parts or parts[0].lower() == "year":
            continue
        if len(parts) >= 2 and re.match(r"^\d{4}$", parts[0]):
            rows.append((parts[0], parts[1]))
    table_rows: List[List[object]] = [["year", "co2_concentration (ppm)"]]
    for year, co2 in rows:
        table_rows.append([year, co2])
    write_text(out_input / "Weather" / "CO2_conc.txt", "# generated from v2 CO2_conc.dat\n" + format_table(table_rows) + "\n")
    return bool(rows)


SOIL_PARAMS = ["Ksat", "Theta_sat", "Theta_FC", "Theta_WP", "Theta_r"]
SOIL_LAYER1_RASTERS = {
    "Ksat": "Ksat_I.asc",
    "Theta_sat": "ThetaI_sat.asc",
    "Theta_FC": "ThetaI_FC.asc",
    "Theta_WP": "ThetaI_WP.asc",
    "Theta_r": "ThetaI_r.asc",
}
SOIL_LAYER2_RASTERS = {
    "Ksat": "Ksat_II.asc",
    "Theta_sat": "ThetaII_sat.asc",
    "Theta_FC": "ThetaII_FC.asc",
    "Theta_WP": "ThetaII_WP.asc",
    "Theta_r": "ThetaII_r.asc",
}


def load_soil_parameter_grids(geodata: Path, warnings: List[str]) -> Dict[Tuple[str, str], Optional[AscGrid]]:
    """Load soil hydraulic rasters used to define generated v3 soil IDs."""
    grids: Dict[Tuple[str, str], Optional[AscGrid]] = {}
    for layer_name, raster_map in (("I", SOIL_LAYER1_RASTERS), ("II", SOIL_LAYER2_RASTERS)):
        for param_name, raster_name in raster_map.items():
            path = geodata / raster_name
            if path.exists():
                grids[(layer_name, param_name)] = read_asc(path)
            else:
                grids[(layer_name, param_name)] = None
                warnings.append(f"Missing soil parameter raster: {raster_name}; generated soil classes will use '*' for {param_name}_{layer_name}")
    return grids


def soil_param_value(
    grid: Optional[AscGrid],
    idx: int,
    raster_label: str,
    nodata_counts: Dict[str, int],
) -> str:
    """Return a stable string value for a soil parameter at one active cell."""
    if grid is None:
        return "*"
    if idx >= len(grid.values):
        raise ValueError(f"{grid.path}: active cell index {idx} is outside the raster")
    value = grid.values[idx]
    if grid.is_nodata(value):
        nodata_counts[raster_label] += 1
        return "*"
    return fmt_num(value)


def build_generated_soil_classes(
    geodata: Path,
    active_indices: List[int],
    warnings: List[str],
) -> Tuple[List[int], Dict[int, Dict[str, Dict[str, str]]]]:
    """Generate v3 soil IDs from unique combinations of soil parameter values.

    v2 soilid.asc is intentionally ignored. Each active cell is represented by
    the tuple of its layer-I and layer-II hydraulic parameters. The first unique
    tuple encountered receives soil ID 1, the next receives ID 2, and so on.
    """
    grids = load_soil_parameter_grids(geodata, warnings)
    nodata_counts: Dict[str, int] = defaultdict(int)
    class_by_key: Dict[Tuple[str, ...], int] = {}
    classes: Dict[int, Dict[str, Dict[str, str]]] = {}
    soil_ids: List[int] = []

    for idx in active_indices:
        layer_values: Dict[str, Dict[str, str]] = {"I": {}, "II": {}}
        key_parts: List[str] = []
        for layer_name in ("I", "II"):
            for param_name in SOIL_PARAMS:
                value = soil_param_value(
                    grids[(layer_name, param_name)],
                    idx,
                    f"{param_name}_{layer_name}",
                    nodata_counts,
                )
                layer_values[layer_name][param_name] = value
                key_parts.append(value)
        key = tuple(key_parts)
        if key not in class_by_key:
            soil_id = len(class_by_key) + 1
            class_by_key[key] = soil_id
            classes[soil_id] = layer_values
        soil_ids.append(class_by_key[key])

    for label, count in sorted(nodata_counts.items()):
        warnings.append(f"Soil parameter {label} contains NODATA for {count} active cell(s); generated soil classes use '*' for those values")
    return soil_ids, classes


def write_soil_db(
    v2_root: Path,
    out_input: Path,
    params: Dict[str, str],
    geodata: Path,
    active_indices: List[int],
    max_layer2_thickness_mm: float,
    warnings: List[str],
) -> Tuple[List[int], List[float]]:
    z_evap_m = parse_float(params.get("zEvap", "0.1"), 0.1) or 0.1
    z_root_m = parse_float(params.get("zRoot", "0.9"), 0.9) or 0.9
    layer_thicknesses = [round(z_evap_m * 1000.0, 6)] + split_transpirative_layers(z_root_m * 1000.0, max_layer2_thickness_mm)

    soil_ids, soil_classes = build_generated_soil_classes(geodata, active_indices, warnings)

    rows: List[List[object]] = [["id", "lyr", "thic", "ksat", "t_sat", "t_fc", "t_wp", "t_res", "n", "m", "a"]]
    for sid in sorted(soil_classes):
        for lyr_idx, thic in enumerate(layer_thicknesses, start=1):
            source_layer = "I" if lyr_idx == 1 else "II"
            source = soil_classes[sid][source_layer]
            rows.append([
                sid,
                lyr_idx,
                thic,
                source["Ksat"],
                source["Theta_sat"],
                source["Theta_FC"],
                source["Theta_WP"],
                source["Theta_r"],
                "*",
                "*",
                "*",
            ])
    write_text(
        out_input / "Soil" / "soil_db.txt",
        "# generated from unique active-cell soil parameter combinations. ksat is assumed to be mm/h; VG curve parameters are left to v3 (*)\n"
        + format_table(rows)
        + "\n",
    )
    return soil_ids, layer_thicknesses


def write_initial_conditions(
    v2_root: Path,
    out_input: Path,
    params: Dict[str, str],
    geodata: Path,
    active_indices: List[int],
    cell_ids: List[str],
    layer_thicknesses: List[float],
    warnings: List[str],
) -> bool:
    init_path = v2_root / norm_rel_path(params.get("InitialConditionPath", "init_cond"))
    base = params.get("InitialCondition", "IC_theta")
    p_i = init_path / f"{base}I.asc"
    p_ii = init_path / f"{base}II.asc"
    if not p_i.exists():
        p_i = init_path / "IC_thetaI.asc"
    if not p_ii.exists():
        p_ii = init_path / "IC_thetaII.asc"
    if not p_i.exists() or not p_ii.exists():
        if bool_from_tf(params.get("InitialThetaFlag", "F")):
            warnings.append(
                "InitialThetaFlag is T, but initial condition rasters were not found; "
                "the generated v3 parameters will use warmup instead."
            )
        return False
    g_i = read_asc(p_i)
    g_ii = read_asc(p_ii)
    n_layers = len(layer_thicknesses)
    rows: List[List[object]] = [["cell_id"] + [f"theta{i}" for i in range(1, n_layers + 1)]]
    for cell_id, idx in zip(cell_ids, active_indices):
        vals = [g_i.values[idx]] + [g_ii.values[idx] for _ in range(n_layers - 1)]
        rows.append([cell_id] + vals)
    write_text(out_input / "Soil" / "initial_condition.txt", "# generated from v2 initial soil moisture rasters\n" + format_table(rows) + "\n")
    return True


def write_cell_info(
    out_input: Path,
    geodata: Path,
    active_indices: List[int],
    cell_ids: List[str],
    soil_ids: List[int],
    stations: Dict[int, Station],
    weights: List[Dict[int, float]],
    warnings: List[str],
) -> None:
    landuse_path = select_base_landuse_grid(geodata)
    if landuse_path is None:
        warnings.append("No soiluse.asc or soiluse_YYYY.asc found; landuse_id defaults to 1")
    landuse_ids = grid_values(landuse_path, active_indices, 1, lambda v: int(round(v)))
    irr_unit_ids = grid_values(geodata / "irr_units.asc", active_indices, 0, lambda v: int(round(v)))
    irr_methods = grid_values(geodata / "irr_meth.asc", active_indices, 0, lambda v: int(round(v)))
    # IdrAgra v2 stores slope as percent; v3 expects the dimensionless m/m ratio.
    slopes = grid_values(
        geodata / "slope.asc",
        active_indices,
        0.0,
        lambda v: v / 100.0,
    )
    areas = grid_values(geodata / "shapearea.asc", active_indices, None)

    # Default area from ASC cellsize if shapearea is absent.
    if all(a is None for a in areas):
        ref_grid = read_asc(geodata / "domain.asc") if (geodata / "domain.asc").exists() else read_asc(next(geodata.glob("*.asc")))
        cell_area = ref_grid.header.get("cellsize", 1.0) ** 2
        areas = [cell_area for _ in active_indices]

    first_station = next(iter(stations.values()))
    rows: List[List[object]] = [["cell", "soil_id", "landuse_id", "irr_unit_id", "irr_method", "slope", "latitude", "altitude", "area[m2]"]]
    for i, cell_id in enumerate(cell_ids):
        wmap = weights[i] if i < len(weights) else {}
        if wmap:
            lat = sum((stations[sid].lat or 0.0) * w for sid, w in wmap.items())
            alt = sum((stations[sid].alt or 0.0) * w for sid, w in wmap.items())
        else:
            lat = first_station.lat or 0.0
            alt = first_station.alt or 0.0
        rows.append([
            cell_id,
            soil_ids[i],
            landuse_ids[i],
            irr_unit_ids[i],
            irr_methods[i],
            slopes[i],
            lat,
            alt,
            areas[i],
        ])
    write_text(out_input / "cell_info.txt", format_table(rows) + "\n")


def year_from_raster_name(path: Path, prefix: str) -> Optional[int]:
    """Return YYYY from files such as soiluse_2014.asc or irr_meth_2014.asc."""
    pattern = rf"^{re.escape(prefix)}_(\d{{4}})\.asc$"
    match = re.match(pattern, path.name, flags=re.I)
    return int(match.group(1)) if match else None


def find_yearly_rasters(geodata: Path, prefix: str) -> List[Tuple[int, Path]]:
    """Find yearly override rasters and return them sorted by year."""
    found: List[Tuple[int, Path]] = []
    for path in geodata.glob(f"{prefix}_*.asc"):
        year = year_from_raster_name(path, prefix)
        if year is not None:
            found.append((year, path))
    return sorted(found, key=lambda item: (item[0], item[1].name.lower()))


def yearly_grid_values(
    path: Path,
    active_indices: List[int],
    fallback_values: Optional[List[int]],
    default: int,
    cast,
    warnings: List[str],
    label: str,
) -> List[object]:
    """Extract active-cell values from a yearly raster.

    NODATA in an active cell is written as '*', which v3 interprets as
    'use the regular value from cell_info.txt'.
    """
    grid = read_asc(path)
    out: List[object] = []
    nodata_count = 0
    for pos, idx in enumerate(active_indices):
        if idx >= len(grid.values):
            raise ValueError(f"{path}: active cell index {idx} is outside the raster")
        value = grid.values[idx]
        if grid.is_nodata(value):
            nodata_count += 1
            out.append("*")
        else:
            out.append(cast(value))
    if nodata_count:
        warnings.append(
            f"{path.name} contains NODATA for {nodata_count} active {label} cell(s); "
            "writing '*' so v3 uses the regular cell_info.txt value"
        )
    return out


def write_yearly_override_table(path: Path, cell_ids: List[str], rows: List[Tuple[int, List[object]]]) -> None:
    """Write a v3 year-by-year cell override table.

    The first line is intentionally informational and is skipped by v3.
    Columns after year are labelled c<cell_id>, using the active v3 cell IDs in the same order used by cell_info.txt.
    Each row contains the per-cell value assigned to that cell for that year.
    """
    table_rows: List[List[object]] = [["year"] + [f"c{cell_id}" for cell_id in cell_ids]]
    for year, values in rows:
        table_rows.append([year] + list(values))
    intro = f"# generated by convert_input_to_v3.py; values are ordered as active cells in cell_info.txt"
    write_text(path, intro + "\n" + format_delimited_table(table_rows) + "\n")




def years_between(start: date, end: date) -> List[int]:
    return list(range(start.year, end.year + 1))


def write_application_efficiency_by_year(
    out_input: Path,
    geodata: Path,
    active_indices: List[int],
    cell_ids: List[str],
    simulation_years: List[int],
    warnings: List[str],
) -> List[int]:
    """Convert appl_eff.asc and appl_eff_YYYY.asc into v3 Irrigation/appl_eff_by_year.txt.

    appl_eff.asc is treated as the default spatial application-efficiency map and is
    expanded to all simulation years. Year-specific appl_eff_YYYY.asc rasters replace
    the default row for their own year. If only yearly rasters exist, only those
    years are written. NODATA is written as '*', matching the other yearly override
    tables.
    """
    base_path = geodata / "appl_eff.asc"
    yearly_paths = find_yearly_rasters(geodata, "appl_eff")

    if not base_path.exists() and not yearly_paths:
        return []

    rows_by_year: Dict[int, List[object]] = {}

    if base_path.exists():
        base_values = yearly_grid_values(
            base_path,
            active_indices,
            fallback_values=None,
            default=0,
            cast=lambda v: fmt_num(v),
            warnings=warnings,
            label="application-efficiency",
        )
        years_to_write = simulation_years or [year for year, _ in yearly_paths]
        for year in years_to_write:
            rows_by_year[year] = list(base_values)

    for year, raster_path in yearly_paths:
        values = yearly_grid_values(
            raster_path,
            active_indices,
            fallback_values=None,
            default=0,
            cast=lambda v: fmt_num(v),
            warnings=warnings,
            label="application-efficiency",
        )
        rows_by_year[year] = values

    rows = sorted(rows_by_year.items(), key=lambda item: item[0])
    out_path = out_input / "Irrigation" / "appl_eff_by_year.txt"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    write_yearly_override_table(out_path, cell_ids, rows)
    return [year for year, _ in rows]


def write_yearly_cell_overrides(
    out_input: Path,
    geodata: Path,
    active_indices: List[int],
    cell_ids: List[str],
    simulation_years: List[int],
    warnings: List[str],
) -> Dict[str, List[int]]:
    """Convert v2 yearly ASC rasters into v3 cell_*_by_year.txt override tables."""
    written: Dict[str, List[int]] = {"landuse": [], "irr_method": [], "appl_eff": []}

    landuse_yearly = find_yearly_rasters(geodata, "soiluse")
    if landuse_yearly:
        base_landuse_path = select_base_landuse_grid(geodata)
        base_landuse = grid_values(base_landuse_path, active_indices, 1, lambda v: int(round(v)))
        rows: List[Tuple[int, List[int]]] = []
        for year, raster_path in landuse_yearly:
            values = yearly_grid_values(
                raster_path,
                active_indices,
                fallback_values=base_landuse,
                default=1,
                cast=lambda v: int(round(v)),
                warnings=warnings,
                label="landuse",
            )
            rows.append((year, values))
        write_yearly_override_table(out_input / "cell_landuse_by_year.txt", cell_ids, rows)
        written["landuse"] = [year for year, _ in rows]

    irr_yearly = find_yearly_rasters(geodata, "irr_meth")
    if irr_yearly:
        base_irr = grid_values(geodata / "irr_meth.asc", active_indices, 0, lambda v: int(round(v)))
        rows = []
        for year, raster_path in irr_yearly:
            values = yearly_grid_values(
                raster_path,
                active_indices,
                fallback_values=base_irr,
                default=0,
                cast=lambda v: int(round(v)),
                warnings=warnings,
                label="irrigation-method",
            )
            rows.append((year, values))
        write_yearly_override_table(out_input / "cell_irr_method_by_year.txt", cell_ids, rows)
        written["irr_method"] = [year for year, _ in rows]

    written["appl_eff"] = write_application_efficiency_by_year(
        out_input, geodata, active_indices, cell_ids, simulation_years, warnings
    )

    return written


def write_decision_table(out_input: Path, mode: int) -> None:
    rows: List[List[object]] = [
        ["Action", "Out1", "Out2", "Out3", "DOY", "GDD", "h_pond", "h_lyr1", "h_forecast", "t_rootzone", "temp_avg", "irr_method", "crop_id"],
        ["'Sow'", "'-'", "'-'", "'-'", "'>= sow_date_min AND <= sow_date_min + sow_delay_max'", "'-'", "'-'", "'-'", "'-'", "'-'", "'>= temp_sow_min'", "'-'", "'-'"],
        ["'Sow'", "'-'", "'-'", "'-'", "'= sow_date_min + sow_delay_max'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'"],
        ["'Harvest'", "'-'", "'-'", "'-'", "'= harv_date_max'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'"],
        ["'Harvest'", "'-'", "'-'", "'-'", "'< harv_date_max'", "'>= gdd_max'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'"],
        ["'Harvest'", "'-'", "'-'", "'-'", "'= next_crop_sow_date_min - next_crop_prep_days'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'", "'-'"],
    ]
    extra_lines: List[str] = []
    if mode == 2:
        rows.append(["'Irrigate'", "'-'", "'t_fc'", "'-'", "'>= irr_start AND <= irr_end'", "'-'", "'-'", "'-'", "'-'", "'< t_trigger'", "'-'", "'-'", "'-'"])
    elif mode in (1, 3):
        rows.append(["'Irrigate'", "'h_method'", "'-'", "'-'", "'>= irr_start AND <= irr_end'", "'-'", "'-'", "'-'", "'-'", "'< t_trigger'", "'-'", "'-'", "'-'"])
    elif mode == 4:
        extra_lines.append("# mode 4 uses fixed irrigation applications; copy/check the v2 irrigation-event file manually if it is not in the output.")
    text = "# generated from v2 default IdrAgra behavior\n" + format_table(rows) + "\n"
    if extra_lines:
        text += "\n" + "\n".join(extra_lines) + "\n"
    write_text(out_input / "Decision_table.txt", text)


def write_main_parameters(
    out_input: Path,
    params: Dict[str, str],
    start: dt.date,
    end: dt.date,
    control_cells: List[str],
    co2_written: bool,
    init_written: bool,
    geodata: Path,
    active_indices: List[int],
    params_filename: str,
) -> None:
    mode = parse_int(params.get("Mode", "0"), 0) or 0
    initial_theta_flag = bool_from_tf(params.get("InitialThetaFlag", "F"))
    needs_warmup = "F" if (initial_theta_flag and init_written) else "T"
    init_file = "initial_condition.txt" if init_written else ""

    start_irr = irrigation_season_value_to_v3(params.get("StartIrrSeason", "1"), start, end, 1)
    end_irr = irrigation_season_value_to_v3(params.get("EndIrrSeason", "366"), start, end, 366)

    use_water = "T" if mode == 1 else "F"
    use_turns = "T" if mode == 1 else "F"

    control = " ".join(control_cells)
    fixed_canopy = "F" if co2_written else "T"
    output_timestep = output_timestep_from_v2(params)

    text = f"""################ Input file for IdrAgra v3 ################
# Generated by convert_idragra_v2_to_v3.py

########## Settings ##########

project_name =
start_date = {start.isoformat()}
end_date   = {end.isoformat()}

use_modflow_sim = F
use_measured_wtable = F
use_water_availability = {use_water}
use_irrigation_turns = {use_turns}
iu_flow_only_in_turn = T
use_preferential_flow = F

irr_season_start = {start_irr}
irr_season_end   = {end_irr}

control_cells = {control}
simulate_control_cells_only = F

needs_warmup = {needs_warmup}
warmup_years = 1
init_condition_file = {init_file}

fixed_canopy_res = {fixed_canopy}

########## Parameters ##########

forecast_days = 4		# number of days to use in precipitation forecast (excluding current day). Used in decision tables.
kc_min = 0.175
significant_rain = 3		# [mm] amount of rainfall that is considered "significant" in FAO56 procedures (recommended: 3-4 mm).
canopy_res = 70.039		# [?] Canopy resistance value used if no CO2 concentration is specified.

# Ponding
h_pond_max = 20			# [mm] Surface outlet threshold for pond drainage. This value is applied globally to all cells, but can be overridden by setting a value for a specific irrigation method.
pond_excess_half_life = 1.0	# [h] Half-life of pond water above the outlet threshold, before slope correction.
pond_drain_slope_factor = 10.0	# [-] Shortens the excess-pond half-life by (1 + factor * sqrt(cell slope)).

# Preferential flow
pf_max_rate = 0.0 # [mm/h] Maximum rate of preferential flow. If 0, preferential flow is disabled.
pf_pond_threshold = 10.0 # [mm] Ponding threshold above which preferential flow is allowed.
pf_profile_bypass_fraction = 0.1 # [-] Fraction of the preferential flow that bypasses the soil profile entirely, contributing directly to deep percolation.

# Richards' equation solver
max_iterations = 20		# [-] During hourly balance solving, the model will run up to this number of iterations at each time-step to try reaching a stable state
max_hour_splits	= 2		# [-] Maximum number of times the hourly timestep can be halved if stable state isn't reached.
				#     e.g. max_hour_splits = 2 potentially reduces time-step twice, down to 15 minutes (60 -> 30 -> 15).
iterations_converg = 0.0001	# [mm] Steady state is assumed to have been reached when layer moisture in two subsequent iterations differ by less than this value.

########## Input files ##########
# Note: paths containing spaces (e.g. Input\\a folder\\a file) are ammissible, but must be enclosed in quotes (e.g. "Input\\a folder\\a file")

# Paths to specific files
cell_info       = Input\\cell_info.txt
decision_table 	= Input\\decision_table.txt

# Paths to the main input folders
weather_path		= Input\\Weather\\
soil_path		= Input\\Soil\\
landuse_path		= Input\\Landuse\\
irrigation_methods_path	= Input\\Irrigation\\Methods\\
distrib_network_path	= "Input\\Irrigation\\Distribution network\\"
irrigation_turns_path	= Input\\Irrigation\\Turn\\
crops_path		= Input\\Crop\\
wtable_path		= Input\\	# Only required if use_measured_wtable = T

soil_db	= soil_db.txt		# Located in soil_path
land_db	= landuse_db.txt	# Located in landuse_path

init_condition_file 	= initial_condition.txt # Located in soil_path; only required if needs_warmup = F
wtable_file		= wtable.txt		# Located in wtable_path; only required if use_measured_wtable = T
no_crop 		= 0_empty_crop.tab 	# File that stores the parameters for baresoil (must always be read); located in the crops_path

# Weather variables file names (located in weather_path)
max_hum        = hum_max.txt
min_hum        = hum_min.txt
max_temp       = temp_max.txt
min_temp       = temp_min.txt
rain           = rain.txt
radiation      = rad.txt
wind_speed     = wind.txt
co2_conc       = CO2_conc.txt	# Only required if fixed_canopy_res = F

########## Output ##########

time_step = {output_timestep}	# period covered by each row in spatial output files. [daily, weekly, monthly, yearly, or an interval like 10d]
output_path = Output\\ 	# Path to the output folder
csv_separator = ;	# character to use as separator in .csv files (i.e. usually "," or ";")
print_warmup = F	# wheter to produce output files during the warmup period [T/F]

# Which spatial outputs to write (F = file is not written)
print_et0 = 		T
print_irrigation = 	T
print_transp_act = 	T
print_transp_pot = 	T
print_evap = 		T
"""
    write_text(out_input / params_filename, text)


def derive_bat_name(source_bat: Optional[Path], params_filename: str) -> str:
    if source_bat is not None:
        stem = source_bat.stem
        if not stem.lower().endswith("_v3"):
            stem = stem + "_v3"
        return stem + ".bat"
    stem = Path(params_filename).stem
    return f"run_{stem}_v3.bat"


def write_v3_launcher_bat(output_root: Path, params_filename: str, source_bat: Optional[Path], executable: str) -> Path:
    bat_name = derive_bat_name(source_bat, params_filename)
    exe = executable.strip() or "idragra_v3.exe"
    lines = [
        "@echo off",
        "cd /d \"%~dp0\"",
        f'"{exe}" -f "{params_filename}"',
        "pause",
        "",
    ]
    path = output_root / bat_name
    write_text(path, "\n".join(lines))
    return path


def copy_mode4_fixed_irrigation_files(v2_root: Path, out_input: Path, mode: int, warnings: List[str]) -> None:
    if mode != 4:
        return
    # No definitive v2 file name was provided. Copy plausible root-level fixed-irrigation text/dat files.
    dst = out_input / "Irrigation" / "Fixed applications"
    patterns = ["*fixed*", "*irrig*", "*irr*app*", "*events*"]
    copied = 0
    for pattern in patterns:
        for p in v2_root.glob(pattern):
            if p.is_file() and p.suffix.lower() in {".txt", ".dat", ".csv"} and p.name.lower() not in {"idragra_parameters.txt"}:
                dst.mkdir(parents=True, exist_ok=True)
                shutil.copy2(p, dst / p.name)
                copied += 1
    if copied == 0:
        warnings.append("Mode 4 detected, but no obvious fixed-irrigation event file was found. Copy it manually into the v3 input folder.")


def convert(args: argparse.Namespace) -> int:
    warnings: List[str] = []
    temp_dir = None
    v2_arg = Path(args.v2).resolve()
    progress(f"Reading v2 input: {v2_arg}")
    if v2_arg.is_file() and v2_arg.suffix.lower() == ".zip":
        progress("Extracting v2 ZIP archive")
        temp_dir = tempfile.TemporaryDirectory(prefix="idragra_v2_")
        with zipfile.ZipFile(v2_arg) as zf:
            zf.extractall(temp_dir.name)
        v2_root, params_file, source_bat = resolve_v2_root_and_main_file(Path(temp_dir.name))
    else:
        v2_root, params_file, source_bat = resolve_v2_root_and_main_file(v2_arg)
    progress(f"Using v2 root: {v2_root}")
    progress(f"Using main parameter file: {params_file.name}")
    if source_bat:
        progress(f"Main parameter file discovered from BAT: {source_bat.name}")
    output_root = Path(args.output).resolve()
    out_input = output_root / "Input"
    if output_root.exists():
        if not args.overwrite:
            raise FileExistsError(f"Output folder already exists: {output_root}. Use --overwrite to replace it.")
        progress(f"Removing existing output folder: {output_root}")
        shutil.rmtree(output_root)
    progress(f"Creating output folder: {output_root}")
    out_input.mkdir(parents=True, exist_ok=True)

    progress("Parsing main parameters")
    params = parse_key_values(params_file)
    params_filename = params_file.name
    geodata = v2_root / norm_rel_path(params.get("InputPath", "geodata"))
    if not geodata.exists():
        raise FileNotFoundError(f"InputPath/geodata folder not found: {geodata}")

    progress("Reading domain and assigning cell IDs")
    active_indices, domain_grid = active_cell_indices(geodata, warnings)
    progress(f"Found {len(active_indices)} active cell(s)")
    cells_path = v2_root / "cells.txt"
    cell_ids = domain_cell_ids(active_indices)

    progress("Copying crop parameter files")
    copy_crop_files(v2_root, out_input, warnings, add_root_distrib=not args.no_add_root_distrib)
    progress("Writing land-use database")
    write_landuse_db(v2_root, out_input, warnings)
    progress("Building soil database from unique hydraulic parameter combinations")
    soil_ids, layer_thicknesses = write_soil_db(
        v2_root, out_input, params, geodata, active_indices, args.max_layer2_thickness_mm, warnings
    )
    progress(f"Generated {len(set(soil_ids))} soil class(es)")
    progress("Writing initial conditions if available")
    init_written = write_initial_conditions(v2_root, out_input, params, geodata, active_indices, cell_ids, layer_thicknesses, warnings)
    progress("Copying irrigation method files")
    copy_irrigation_methods(v2_root, out_input, geodata, active_indices, warnings)

    progress("Spatializing weather station data to cells")
    start, end, stations, weather_weights = write_weather_files(
        v2_root, out_input, params, geodata, active_indices, domain_grid, warnings, args.weather_decimals
    )
    progress("Writing CO2 data if available")
    co2_written = write_co2(v2_root, out_input, warnings)
    progress("Writing cell_info.txt")
    write_cell_info(out_input, geodata, active_indices, cell_ids, soil_ids, stations, weather_weights, warnings)
    progress("Writing yearly land-use, irrigation-method, and application-efficiency overrides if present")
    yearly_overrides = write_yearly_cell_overrides(
        out_input, geodata, active_indices, cell_ids, years_between(start, end), warnings
    )
    progress("Mapping v2 control cells to v3 cell IDs")
    control_cells, control_mapping_rows = build_control_cell_mapping(cells_path, domain_grid, active_indices, cell_ids, warnings)
    progress(f"Mapped {len(control_cells)} control cell(s)")
    progress("Writing decision table")
    write_decision_table(out_input, parse_int(params.get("Mode", "0"), 0) or 0)
    progress("Writing v3 main parameter file")
    write_main_parameters(out_input, params, start, end, control_cells, co2_written, init_written, geodata, active_indices, params_filename)
    progress("Writing v3 launcher BAT")
    launcher_bat = write_v3_launcher_bat(output_root, params_filename, source_bat, args.v3_executable)
    progress("Copying fixed-irrigation files if mode 4")
    copy_mode4_fixed_irrigation_files(v2_root, out_input, parse_int(params.get("Mode", "0"), 0) or 0, warnings)

    # Place empty optional folders so the v3 layout is recognizable.
    (out_input / "Irrigation" / "Distribution network").mkdir(parents=True, exist_ok=True)
    (out_input / "Irrigation" / "Turn").mkdir(parents=True, exist_ok=True)

    control_mapping_text = format_table(control_mapping_rows)

    log_lines = [
        "IdrAgra v2 -> v3 conversion report",
        f"v2 root: {v2_root}",
        f"v2 main parameter file: {params_file.name}",
        f"v2 launcher BAT used for discovery: {source_bat.name if source_bat else 'none'}",
        f"output: {output_root}",
        f"v3 main parameter file: Input/{params_filename}",
        f"v3 launcher BAT: {launcher_bat.name}",
        "cell IDs: generated sequentially from active domain.asc cells in ASC row order",
        f"active cells: {len(active_indices)}",
        f"control cells mapped from v2 cells.txt: {len(control_cells)}",
        f"generated soil classes: {len(set(soil_ids))}",
        f"soil ids: {' '.join(map(str, sorted(set(soil_ids))))}",
        f"soil layer thicknesses [mm]: {' '.join(fmt_num(x) for x in layer_thicknesses)}",
        f"weather dates: {start.isoformat()} to {end.isoformat()}",
        f"weather interpolation stations: {parse_int(params.get('MeteoStatWeightNum', '5'), 5) or 5}",
        f"yearly landuse override years: {' '.join(map(str, yearly_overrides.get('landuse', []))) or 'none'}",
        f"yearly irrigation-method override years: {' '.join(map(str, yearly_overrides.get('irr_method', []))) or 'none'}",
        f"yearly application-efficiency override years: {' '.join(map(str, yearly_overrides.get('appl_eff', []))) or 'none'}",
        "",
        "Control cell mapping (v2 cells.txt -> v3 control_cells):",
        control_mapping_text,
        "",
    ]
    if warnings:
        log_lines.append("Warnings / assumptions:")
        log_lines.extend(f"- {w}" for w in warnings)
    else:
        log_lines.append("Warnings / assumptions: none")
    progress("Writing conversion report")
    write_text(output_root / "conversion_report.txt", "\n".join(log_lines) + "\n")

    print("Converted IdrAgra input written to", output_root)
    if warnings:
        print(f"Completed with {len(warnings)} warning(s). See conversion_report.txt.")
    if temp_dir is not None:
        temp_dir.cleanup()
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Convert an IdrAgra v2 input dataset to a v3-style Input folder.")
    p.add_argument("v2", help="Path to the IdrAgra v2 input folder, or its parent if it contains one v2 folder")
    p.add_argument("output", help="Output folder to create. The converter will create output/Input/...")
    p.add_argument("--overwrite", action="store_true", help="Replace the output folder if it already exists")
    p.add_argument(
        "--max-layer2-thickness-mm",
        type=float,
        default=350.0,
        help="Maximum thickness for each v3 sublayer created from v2 zRoot, in mm. Default: 350 mm.",
    )
    p.add_argument(
        "--v3-executable",
        default="idragra_v3.exe",
        help="Executable name/path written into the generated v3 launcher BAT. Default: idragra_v3.exe.",
    )
    p.add_argument(
        "--weather-decimals",
        type=int,
        default=3,
        choices=range(0, 9),
        metavar="N",
        help=(
            "Maximum decimal places written in spatial weather files (0-8). "
            "Default: 3. This reduces text-file size; float32 alone would not."
        ),
    )
    p.add_argument(
        "--no-add-root-distrib",
        action="store_true",
        help="Copy crop .tab files without adding root_distrib = 0.0 when absent.",
    )
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return convert(args)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

# FORMAT_VERSION = tab_stop_domain_soil_progress_irrdates_clean_irr_params_control_mapping_2026_07_08

# CONTROL_CELL_MAPPING_VERSION = generic_xy_grid_or_coordinate_mapping_2026_07_08

# FORMAT_VERSION = verbose_generic_controlmap_2026_07_08
