"""Check the shared geospatial/time domain of real ELMFIRE arrival NPZ archives.

Requires NumPy. This tool does NOT generate wildfires, fill gaps, or force burned
pixels to be connected. Spotting can produce physically plausible islands.

Run on the fire simulation host, e.g.:
  python3 paper_draft/validation/audit_raw_arrivals.py \
    --grid PATH/WORK/common/grid.json \
    --arrivals PATH/WORK/arrivals \
    --manifest PATH/WORK/regional_manifest.json \
    --study-squares PATH/experiment_v4/data/squares \
    --pattern 'TUNNEL_r*_diablo_W.npz' --horizons 10,30,60,120,240 \
    --out /tmp/arrival-audit.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np

CASE_NAME = re.compile(
    r"^(?P<unit>.+)_r(?P<rank>\d+)_(?P<wind>diablo_extreme|diablo|onshore)_W(?:-(?P<treatment>.+))?$"
)


def load_grid(path: Path) -> dict:
    grid = json.loads(path.read_text(encoding="utf-8"))
    nx, ny = int(grid["nx"]), int(grid["ny"])
    transform = [float(v) for v in grid["geotransform"]]
    if len(transform) != 6:
        raise ValueError("geotransform must contain 6 GDAL affine coefficients")
    x0, dx, rx, y0, ry, dy = transform
    if nx <= 0 or ny <= 0:
        raise ValueError("grid dimensions must be positive")
    if not all(math.isfinite(v) for v in transform):
        raise ValueError("grid affine coefficients must be finite")
    if not (math.isclose(dx, 30, abs_tol=1e-6)
            and math.isclose(dy, -30, abs_tol=1e-6)
            and math.isclose(rx, 0, abs_tol=1e-8)
            and math.isclose(ry, 0, abs_tol=1e-8)):
        raise ValueError("expected north-up 30-m EPSG:26910 raster; verify grid affine")
    # ELMFIRE grid.json may omit the CRS. Document rather than invent it.
    epsg = grid.get("epsg", grid.get("crs_epsg"))
    if epsg is not None and int(epsg) != 26910:
        raise ValueError(f"grid CRS {epsg} does not match EPSG:26910")
    return grid


def file_hash(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def square_id(x: float, y: float) -> str:
    return f"G1500_{math.floor(x / 1500)}_{math.floor(y / 1500)}"


def summarize_arrival(
    arrival: np.ndarray, grid: dict, horizons: tuple[int, ...],
    case: str, manifest: dict[str, list[dict]], study_squares: set[str] | None = None
) -> dict[str, Any]:
    """Quantify reach across 1.5-km bins from a SINGLE simulation's arrival clock."""
    nx, ny = int(grid["nx"]), int(grid["ny"])
    x0, dx, _, y0, _, dy = [float(x) for x in grid["geotransform"]]
    if arrival.ndim != 2 or arrival.shape != (ny, nx):
        raise ValueError(f"arrival shape {arrival.shape} differs from {(ny, nx)}")
    if arrival.dtype.kind not in "fiu":
        raise ValueError(f"arrival_min must be numeric, got {arrival.dtype}")
    if np.isnan(arrival).any() or np.isneginf(arrival).any():
        raise ValueError("arrival contains NaNs or -infinity")
    finite = np.isfinite(arrival)
    if (arrival[finite] < -1e-8).any():
        raise ValueError("negative fire arrival time")

    match = CASE_NAME.match(case)
    ignition: dict[str, Any] = {"status": "not_checked", "reason": "case/manifest mismatch"}
    source_square = None
    errors: list[str] = []
    if match:
        unit, rank = match["unit"], int(match["rank"])
        sources = [p for p in manifest.get(unit, []) if int(p["rank"]) == rank]
        if len(sources) == 1:
            src = sources[0]
            row, col = int(src["row"]), int(src["col"])
            if not (0 <= row < ny and 0 <= col < nx):
                errors.append("ignition cell outside raster")
            else:
                x = x0 + (col + 0.5) * dx
                y = y0 + (row + 0.5) * dy
                source_square = square_id(x, y)
                time = float(arrival[row, col])
                ignition = {
                    "status": "checked",
                    "row": row, "col": col,
                    "arrival_min": time if math.isfinite(time) else None,
                    "source_square": source_square,
                }
                if not math.isfinite(time) or time > 1.0:
                    errors.append("ignition cell did not burn within 1 minute")
                if unit.startswith("G1500_") and source_square != unit:
                    errors.append(f"ignition mapped to {source_square}, not named source {unit}")
        else:
            ignition["reason"] = f"no unique manifest ignition for {unit} rank {rank}"
            if manifest:
                errors.append(ignition["reason"])
    elif manifest:
        errors.append(f"could not parse case name {case} against supplied manifest")

    # Vectorized check against ALL 1.5-km squares across the full shared raster.
    # Study squares are counted separately, so a burning pixel in the buffer
    # cannot be mislabeled as a hit on one of the 111 study neighborhoods.
    snapshots = []
    try:
        from scipy.ndimage import label  # optional full-array spatial component diagnostics
    except ImportError:
        label = None
    for horizon in horizons:
        mask = finite & (arrival <= horizon)
        rows, cols = np.nonzero(mask)
        # Do not need geopandas/shapely to classify raster cell centres into
        # 1.5-km UTM squares; this is the full regular analysis grid.
        x_bins = np.floor((x0 + (cols + 0.5) * dx) / 1500).astype(np.int64)
        y_bins = np.floor((y0 + (rows + 0.5) * dy) / 1500).astype(np.int64)
        bins = set(zip(x_bins.tolist(), y_bins.tolist()))
        squares = {f"G1500_{x}_{y}" for x, y in bins}
        in_study = squares & study_squares if study_squares is not None else None
        components = None
        largest_component_fraction = None
        if label is not None and len(rows):
            component_ids, components = label(mask, structure=np.ones((3, 3), dtype=np.int8))
            population = np.bincount(component_ids[mask])
            largest_component_fraction = round(int(population.max()) / len(rows), 6)
        snapshots.append({
            "minute": horizon,
            "burned_cells": int(len(rows)),
            "components_8_neighbor": components,
            "largest_component_fraction": largest_component_fraction,
            "burned_km2": round(len(rows) * abs(dx * dy) / 1e6, 6),
            "total_square_bins_reached": len(squares),
            "crossed_ignition_square": (any(s != source_square for s in squares)
                                        if source_square is not None else None),
            "study_square_bins_reached": (len(in_study) if in_study is not None else None),
            "different_study_square_reached": (
                any(s != source_square for s in in_study)
                if in_study is not None and source_square is not None else None
            ),
        })
    if any(b["burned_cells"] < a["burned_cells"] for a, b in zip(snapshots, snapshots[1:])):
        errors.append("burned cell count decreased with time")
    return {
        "case": case,
        "shape": list(arrival.shape),
        "finite_arrival_cells": int(finite.sum()),
        "first_arrival_min": float(arrival[finite].min()) if finite.any() else None,
        "last_arrival_min": float(arrival[finite].max()) if finite.any() else None,
        "ignition": ignition,
        "snapshots": snapshots,
        "errors": errors,
        "status": "FAIL" if errors else "PASS",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=Path, required=True)
    parser.add_argument("--arrivals", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, help="JSON with 'ignitions' keyed by unit")
    parser.add_argument("--study-squares", type=Path, help="directory of G1500_*.js")
    parser.add_argument("--pattern", default="*_W.npz")
    parser.add_argument("--horizons", default="0,10,30,60,120,240")
    parser.add_argument("--max-files", type=int, default=0, help="0 means all matched archives")
    parser.add_argument("--sha256", action="store_true", help="hash archive bytes for provenance")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    grid = load_grid(args.grid)
    manifest = json.loads(args.manifest.read_text())["ignitions"] if args.manifest else {}
    study = ({p.stem for p in args.study_squares.glob("G1500_*.js")}
             if args.study_squares else None)
    if study is not None and not study:
        parser.error("--study-squares matched no G1500_*.js files")
    horizons = tuple(sorted(set(int(x) for x in args.horizons.split(","))))
    if not horizons or horizons[0] < 0:
        parser.error("--horizons must contain nonnegative minutes")
    paths = sorted(args.arrivals.glob(args.pattern))
    if args.max_files > 0:
        paths = paths[:args.max_files]
    if not paths:
        parser.error("no raw NPZ files found: verification blocked, not passed")

    runs = []
    for path in paths:
        try:
            with np.load(path, allow_pickle=False) as content:
                if "arrival_min" not in content.files:
                    raise ValueError("NPZ lacks arrival_min")
                a = np.array(content["arrival_min"], copy=True)
            result = summarize_arrival(a, grid, horizons, path.stem, manifest, study)
            if args.sha256:
                result["sha256"] = file_hash(path)
        except (ValueError, OSError, KeyError, TypeError) as error:
            result = {"case": path.stem, "status": "FAIL", "errors": [str(error)]}
        runs.append(result)
    report = {
        "status": "PASS" if all(r["status"] == "PASS" for r in runs) else "FAIL",
        "scope": "raw arrival NPZ geometry/time checks only, not predictive calibration",
        "grid_file": str(args.grid),
        "grid_shape": [int(grid["ny"]), int(grid["nx"])],
        "grid_affine": grid["geotransform"],
        "crs_assumption": "EPSG:26910 (confirmed only if explicit CRS metadata exists)",
        "npz_checked": len(runs),
        "manifest_used": bool(args.manifest),
        "study_squares_used": bool(args.study_squares),
        "runs": runs,
        "limitations": [
            "A single global simulation clock is required but cannot be inferred from filenames alone.",
            "8-neighbor component counts are optional SciPy diagnostics, not a requirement that all fire spots join.",
            "A burnt patch need not be spatially connected: spotting may ignite distant patches.",
            "Cross-square raster hits do not establish viable evacuation or observed fire rate.",
            "The fire model and input provenance must be audited separately.",
        ],
    }
    raw = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(raw, encoding="utf-8")
    print(raw)
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
