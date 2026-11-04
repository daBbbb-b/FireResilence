"""Run one explicit METHOD-003 regional fire-arrival scenario offline.

Example:
  python -m scripts.build_fire_arrival --ignition-row 500 --ignition-col 500

The caller must choose an admissible ignition row/column. This diagnostic
entry point does not sample ignitions or produce an ensemble.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import time

import numpy as np

from src.fire_arrival import fire_arrival


ROOT = Path(__file__).resolve().parents[1]
DEM_FILE = "berkeley_oakland_dem_slope_30m.npz"
FUEL_FILE = "berkeley_oakland_fbfm40_2024_30m.npz"


def _load_inputs(data_root: Path):
    dem_path = data_root / "processed/dem" / DEM_FILE
    fuel_path = data_root / "processed/landfire" / FUEL_FILE
    dem_receipt_path = data_root / "processed/dem/receipt.json"
    fuel_receipt_path = data_root / "processed/landfire/receipt.json"
    dem_receipt = json.loads(dem_receipt_path.read_text(encoding="utf-8"))
    fuel_receipt = json.loads(fuel_receipt_path.read_text(encoding="utf-8"))
    if dem_receipt.get("product_title") != "USGS 1 Arc Second n38w123 20250826":
        raise ValueError("Unexpected or unreviewed USGS 3DEP DEM source receipt")
    if fuel_receipt.get("source") != "LF 2024 CONUS FBFM40 / USGS-USFS":
        raise ValueError("Unexpected or unreviewed LANDFIRE fuel source receipt")
    with np.load(dem_path, allow_pickle=False) as dem, np.load(
        fuel_path, allow_pickle=False
    ) as fuel:
        dem_grid = {
            "first_x_center_m": float(dem["first_x_center_m"]),
            "first_y_center_m": float(dem["first_y_center_m"]),
            "cell_size_m": float(dem["cell_size_m"]),
            "crs_epsg": int(dem["crs_epsg"]),
        }
        fuel_grid = {
            "first_x_center_m": float(fuel["first_x_center_m"]),
            "first_y_center_m": float(fuel["first_y_center_m"]),
            "cell_size_m": float(fuel["cell_size_m"]),
            "crs_epsg": int(fuel["crs_epsg"]),
        }
        if dem_grid != fuel_grid:
            raise ValueError("DEM and LANDFIRE grids are not exactly aligned")
        elevation = dem["elevation_m"].copy()
        slope_qc = dem["slope_deg"].copy()
        dem_mask = dem["within_buffer"].astype(bool)
        fuel_code = fuel["fuel_code"].copy()
        fuel_mask = fuel["within_buffer"].astype(bool)
    if not np.array_equal(dem_mask, fuel_mask):
        raise ValueError("DEM and LANDFIRE routing-buffer masks differ")
    if elevation.shape != fuel_code.shape or slope_qc.shape != elevation.shape:
        raise ValueError("DEM and LANDFIRE array dimensions differ")
    if not np.isfinite(elevation[dem_mask]).all() or not np.isfinite(slope_qc[dem_mask]).all():
        raise ValueError("DEM contains missing in-buffer elevation/slope")
    return elevation, fuel_code, dem_mask, dem_grid


def build(
    data_root: Path,
    output: Path,
    *,
    ignition_row: int,
    ignition_col: int,
    wind_bearing_deg: float,
    wind_k: float,
    rate_m_min: float,
) -> dict:
    started = time.perf_counter()
    elevation, fuel, inside, grid = _load_inputs(data_root)
    result = fire_arrival(
        elevation, fuel, inside, ignition_row, ignition_col,
        wind_bearing_deg=wind_bearing_deg, wind_k=wind_k,
        reference_rate_m_min=rate_m_min,
        first_x_center_m=grid["first_x_center_m"],
        first_y_center_m=grid["first_y_center_m"],
        cell_size_m=grid["cell_size_m"],
        crs_epsg=grid["crs_epsg"],
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    partial = output.with_name(output.name + ".partial")
    try:
        with partial.open("wb") as stream:
            np.savez_compressed(
                stream, arrival_minutes=result.arrival_minutes,
                status=result.status, ignition_row=result.source_row,
                ignition_col=result.source_col,
                wind_bearing_deg=result.wind_bearing_deg,
                wind_k=result.wind_k, reference_rate_m_min=result.reference_rate_m_min,
                first_x_center_m=grid["first_x_center_m"],
                first_y_center_m=grid["first_y_center_m"],
                cell_size_m=grid["cell_size_m"], crs_epsg=grid["crs_epsg"],
            )
        partial.replace(output)
    finally:
        partial.unlink(missing_ok=True)
    receipt = {
        "stage": "L2-METHOD-003-single-fire-arrival-diagnostic",
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "inputs": [DEM_FILE, FUEL_FILE],
        "grid": grid,
        "ignition": {
            "row": result.source_row, "col": result.source_col,
            "x_center_m": grid["first_x_center_m"] + ignition_col * grid["cell_size_m"],
            "y_center_m": grid["first_y_center_m"] - ignition_row * grid["cell_size_m"],
        },
        "wind_bearing_clockwise_from_grid_north_deg": result.wind_bearing_deg,
        "wind_anisotropy_k": result.wind_k,
        "reference_rate_m_min": result.reference_rate_m_min,
        "horizon_min": 240,
        "status_counts": {
            "nontraversable_barrier": int((result.status == 0).sum()),
            "reached_within_horizon": int((result.status == 1).sum()),
            "right_censored_traversable": int((result.status == 2).sum()),
        },
        "arrival_min_max": [
            float(result.arrival_minutes[result.status == 1].min()),
            float(result.arrival_minutes[result.status == 1].max()),
        ],
        "output": str(output),
        "elapsed_seconds": round(time.perf_counter() - started, 3),
        "interpretation": (
            "Uncalibrated single-ignition surface-fire scenario diagnostic; "
            "not a forecast, observed fire, evacuation result, or annual probability."
        ),
    }
    receipt_path = output.with_suffix(".json")
    receipt_partial = receipt_path.with_name(receipt_path.name + ".partial")
    try:
        receipt_partial.write_text(
            json.dumps(receipt, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        receipt_partial.replace(receipt_path)
    finally:
        receipt_partial.unlink(missing_ok=True)
    return receipt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--output", type=Path, default=ROOT / "temp/fire_arrival_preview.npz")
    parser.add_argument("--ignition-row", type=int, required=True)
    parser.add_argument("--ignition-col", type=int, required=True)
    parser.add_argument("--wind-bearing-deg", type=float, default=225.0)
    parser.add_argument("--wind-k", type=float, default=float(np.log(2.0)))
    parser.add_argument("--rate-m-min", type=float, default=6.0)
    args = parser.parse_args()
    print(json.dumps(build(
        args.data_root, args.output,
        ignition_row=args.ignition_row, ignition_col=args.ignition_col,
        wind_bearing_deg=args.wind_bearing_deg, wind_k=args.wind_k,
        rate_m_min=args.rate_m_min,
    ), indent=2))


if __name__ == "__main__":
    main()
