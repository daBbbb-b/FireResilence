"""Acquire public 2024 ACS 5-year table-based Summary File and join core BGs.

Uses official public FTP table files, not the key-restricted Census API.
All ACS estimates describe complete Census block groups, never city-clipped
pieces. This stage does not compute wildfire or evacuation outcomes.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import time

import geopandas as gpd
import pandas as pd
import requests


BASE_URL = (
    "https://www2.census.gov/programs-surveys/acs/summary_file/2024/"
    "table-based-SF/data/5YRData"
)
TABLE_LENGTHS = {"B01003": 1, "B19013": 1, "B25044": 15, "B01001": 49}
USER_AGENT = "CE263H-Wildfire-Egress-Research/0.1 (public-data academic research)"
BG_PREFIX = "1500000US"


def table_url(table: str) -> str:
    if table not in TABLE_LENGTHS:
        raise ValueError(f"Unexpected table {table}")
    return f"{BASE_URL}/acsdt5y2024-{table.lower()}.dat"


def raw_path(data_root: Path, table: str) -> Path:
    return data_root / "raw" / "acs2024" / table_url(table).rsplit("/", 1)[-1]


def expected_fields(table: str) -> list[str]:
    return [f"{table}_{kind}{n:03d}" for n in range(1, TABLE_LENGTHS[table] + 1) for kind in "EM"]


def validate_header(path: Path, table: str) -> list[str]:
    if not path.is_file() or path.stat().st_size < 50:
        raise ValueError(f"Missing/empty ACS table file: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        header = next(csv.reader(fh, delimiter="|"), [])
    required = ["GEO_ID", *expected_fields(table)]
    if header != required:
        raise ValueError(f"Invalid {table} table header (possible HTML error): {header[:5]}")
    # A cached partial transfer must never pass offline processing.
    with path.open("rb") as fh:
        fh.seek(-1, 2)
        if fh.read() != b"\n":
            raise ValueError(f"ACS {table} file is not newline-terminated: {path}")
    return required


def fetch_table(data_root: Path, table: str, *, offline: bool) -> dict:
    """Atomic, length-checked download; fail closed on HTML or partial files."""
    destination = raw_path(data_root, table)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        validate_header(destination, table)
        return {"url": table_url(table), "status": "cached", "bytes": destination.stat().st_size}
    if offline:
        raise FileNotFoundError(f"Offline mode requires {destination}")

    part = destination.with_suffix(".dat.partial")
    for attempt in range(1, 4):
        try:
            with requests.get(
                table_url(table), headers={"User-Agent": USER_AGENT},
                stream=True, timeout=(20, 120),
            ) as response:
                response.raise_for_status()
                if response.status_code != 200:
                    raise ValueError("Expected full HTTP 200 table response, not a byte range")
                if "html" in response.headers.get("Content-Type", "").lower():
                    raise ValueError("Census sent HTML, not a Summary File table")
                expected_bytes = int(response.headers.get("Content-Length", "0"))
                received = 0
                with part.open("wb") as output:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            output.write(chunk)
                            received += len(chunk)
                if expected_bytes and received != expected_bytes:
                    raise ValueError(f"Partial download: {received} != {expected_bytes}")
            validate_header(part, table)
            part.replace(destination)
            return {"url": table_url(table), "status": "downloaded", "bytes": received}
        except (OSError, ValueError, requests.RequestException) as exc:
            part.unlink(missing_ok=True)
            if attempt == 3:
                raise RuntimeError(f"Unable to fetch {table} after three attempts") from exc
            time.sleep(attempt)
    raise AssertionError("unreachable")


def census_cell(value: str | None) -> tuple[int | None, str | None]:
    """Keep Census negative special codes distinguishable from valid zero.

    These four tables contain nonnegative counts or dollar amounts. Census
    negative sentinels (including -666666666 and -555555555) are not numbers.
    """
    if value is None or not value.strip():
        return None, "blank"
    token = value.strip()
    if not re.fullmatch(r"-?\d+", token):
        return None, f"non_numeric:{token}"
    number = int(token)
    if number < 0:
        return None, f"census_special:{token}"
    return number, None


def read_selected_table(path: Path, table: str, geoids: set[str]) -> tuple[dict[str, dict], list[dict]]:
    """Stream national .dat without storing nationwide records in memory."""
    expected = validate_header(path, table)
    found: dict[str, dict] = {}
    missing_cells: list[dict] = []
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="|")
        for row in reader:
            geo = row["GEO_ID"]
            if not geo.startswith(BG_PREFIX):
                continue
            geoid = geo[len(BG_PREFIX):]
            if geoid not in geoids:
                continue
            if geoid in found:
                raise ValueError(f"Duplicate Census block group in {table}: {geoid}")
            if None in row or any(row.get(col) is None for col in expected):
                raise ValueError(f"Malformed ACS row for {table}: {geoid}")
            values: dict[str, int | None] = {}
            for col in expected[1:]:
                value, reason = census_cell(row[col])
                values[col] = value
                if reason is not None:
                    missing_cells.append({
                        "GEOID": geoid, "table": table, "field": col,
                        "raw_value": row[col], "reason": reason,
                    })
            found[geoid] = values
            if len(found) == len(geoids):
                break
    return found, missing_cells


def strict_sum(row: pd.Series, fields: list[str]) -> int | None:
    values = [row.get(field) for field in fields]
    if any(pd.isna(v) for v in values):
        return None
    return int(sum(values))


def quadrature_moe(row: pd.Series, fields: list[str]) -> int | None:
    """Approximate aggregate 90% MOE; ignores inter-cell covariance."""
    values = [row.get(field) for field in fields]
    if any(pd.isna(v) for v in values):
        return None
    return math.ceil(math.sqrt(sum(float(v) ** 2 for v in values)))


def social_indicators(raw: pd.DataFrame) -> pd.DataFrame:
    older_numbers = list(range(20, 26)) + list(range(44, 50))
    older_e = [f"B01001_E{n:03d}" for n in older_numbers]
    older_m = [f"B01001_M{n:03d}" for n in older_numbers]
    cars_e = ["B25044_E003", "B25044_E010"]
    cars_m = ["B25044_M003", "B25044_M010"]
    output = raw[["GEOID", "core_overlap_fraction"]].copy()
    for name, estimate, moe in [
        ("population_full_bg", "B01003_E001", "B01003_M001"),
        ("median_household_income", "B19013_E001", "B19013_M001"),
        ("occupied_households", "B25044_E001", "B25044_M001"),
    ]:
        output[name] = raw[estimate]
        output[f"{name}_moe90"] = raw[moe]
    output["households_without_vehicle"] = raw.apply(lambda r: strict_sum(r, cars_e), axis=1)
    output["households_without_vehicle_moe90_approx"] = raw.apply(
        lambda r: quadrature_moe(r, cars_m), axis=1
    )
    output["age_65plus_population"] = raw.apply(lambda r: strict_sum(r, older_e), axis=1)
    output["age_65plus_population_moe90_approx"] = raw.apply(
        lambda r: quadrature_moe(r, older_m), axis=1
    )
    output["age_table_total_population"] = raw["B01001_E001"]
    output["age_table_total_population_moe90"] = raw["B01001_M001"]
    # Ratios remain null when either input is missing or denominator is zero.
    for name, numerator, denominator in [
        ("share_households_without_vehicle", "households_without_vehicle", "occupied_households"),
        ("share_population_65plus", "age_65plus_population", "age_table_total_population"),
    ]:
        output[name] = output[numerator] / output[denominator].where(output[denominator] > 0)
    return output


def build(data_root: Path, *, offline: bool = False) -> dict:
    units_path = data_root / "processed" / "tiger2024" / "berkeley_oakland_units.gpkg"
    if not units_path.is_file():
        raise FileNotFoundError(f"Build TIGER units before ACS: {units_path}")
    units = gpd.read_file(units_path, layer="block_groups", columns=["GEOID", "is_core", "core_overlap_fraction"])
    core = units.loc[units["is_core"]].drop(columns="geometry", errors="ignore")
    core = core[["GEOID", "core_overlap_fraction"]].sort_values("GEOID").reset_index(drop=True)
    if core.empty or core.GEOID.duplicated().any() or not core.GEOID.str.fullmatch(r"\d{12}").all():
        raise ValueError("Expected unique 12-digit core Census block group GEOIDs")
    geoids = set(core.GEOID)

    values = core.copy()
    table_receipts: dict[str, dict] = {}
    missing_codes: list[dict] = []
    for table in TABLE_LENGTHS:
        receipt = fetch_table(data_root, table, offline=offline)
        print(f"ACS {table}: {receipt['status']} {receipt['bytes']} bytes; selecting core BGs", flush=True)
        found, codes = read_selected_table(raw_path(data_root, table), table, geoids)
        print(f"ACS {table}: matched {len(found)}/{len(geoids)} BGs", flush=True)
        if not found:
            raise ValueError(f"No core block groups in Census {table} file")
        missing_geoids = sorted(geoids - found.keys())
        data = pd.DataFrame.from_dict(found, orient="index")
        data.index.name = "GEOID"
        data = data.reset_index()
        values = values.merge(data, on="GEOID", how="left", validate="one_to_one")
        table_receipts[table] = {
            **receipt, "source_fields": len(expected_fields(table)),
            "matched_core_bg": len(found), "unmatched_core_bg": len(missing_geoids),
            "unmatched_geoids": missing_geoids, "special_or_blank_cells": len(codes),
        }
        missing_codes.extend(codes)

    for col in values.columns.difference(["GEOID", "core_overlap_fraction"]):
        values[col] = values[col].astype("Int64")
    social = social_indicators(values)
    out = data_root / "processed" / "acs2024"
    out.mkdir(parents=True, exist_ok=True)
    values.to_csv(out / "bg_acs2024_estimates_moe.csv", index=False)
    social.to_csv(out / "bg_social_indicators.csv", index=False)
    pd.DataFrame(missing_codes, columns=["GEOID", "table", "field", "raw_value", "reason"]).to_csv(
        out / "missing_codes.csv", index=False
    )
    geo_core = units.loc[units["is_core"], ["GEOID", "geometry"]].merge(
        social, on="GEOID", how="inner", validate="one_to_one"
    )
    if len(geo_core) != len(geoids):
        raise ValueError("ACS spatial join lost a core block group")
    spatial_target = out / "core_block_groups_acs2024.gpkg"
    spatial_target.unlink(missing_ok=True)
    geo_core.to_file(spatial_target, layer="core_bg_social", driver="GPKG")
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "release": "2024 ACS 5-year Detailed Tables (2020-2024), table-based Summary File",
        "geography": "2024 TIGER block-group GEOID, 12 digits; 2024 Census ACS GEO_ID = 1500000US+GEOID",
        "core_block_groups": len(geoids),
        "population_scope": "FULL census block group, NOT allocated to clipped Berkeley/Oakland area",
        "core_overlap_fraction": "geometric fraction only; never used to redistribute population",
        "moe": "source 90-percent margins of error retained; derived summed MOEs by square-root-of-squares only, covariance ignored",
        "special_values": "negative Census sentinels and blanks are null, with original raw code in missing_codes.csv",
        "missingness": {c: int(social[c].isna().sum()) for c in social.columns if c != "GEOID"},
        "spatial_output": "core_block_groups_acs2024.gpkg/core_bg_social",
        "tables": table_receipts,
        "model_outputs_included": False,
    }
    (out / "receipt.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=Path(__file__).resolve().parents[1] / "data")
    parser.add_argument("--offline", action="store_true", help="Never access HTTP; require cached official .dat files")
    args = parser.parse_args()
    print(json.dumps(build(args.data_root, offline=args.offline), indent=2))


if __name__ == "__main__":
    main()
