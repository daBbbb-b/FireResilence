"""Acquire categorical LANDFIRE FBFM40 fuel data, not fire/egress results.

The service's signed-integer GeoTIFF is saved unchanged and reconstructed
offline on the exact 30 m USGS 3DEP grid. No fuel-to-speed mapping is made.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import time

import numpy as np
from PIL import Image
import requests


SERVICE = ("https://lfps.usgs.gov/arcgis/rest/services/"
           "Landfire_LF2024/LF2024_FBFM40_CONUS/ImageServer")
SERVICE_NAME = "Landfire_LF2024/LF2024_FBFM40_CONUS"
USER_AGENT = "CE263H-Wildfire-Egress-Research/0.1 (public academic data)"
RAW_TIFF = "LF2024_FBFM40_CONUS_berkeley_oakland_30m.tif"
OUTPUT_NPZ = "berkeley_oakland_fbfm40_2024_30m.npz"
NODATA = -9999


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def dem_grid(data_dir: Path) -> dict:
    path = (data_dir / "processed/dem" /
            "berkeley_oakland_dem_slope_30m.npz")
    with np.load(path, allow_pickle=False) as d:
        mask = d["within_buffer"].astype(bool)
        slope_shape = d["slope_deg"].shape
        x0 = float(d["first_x_center_m"])
        y0 = float(d["first_y_center_m"])
        cell = float(d["cell_size_m"])
        epsg = int(d["crs_epsg"])
    if mask.ndim != 2 or mask.shape != slope_shape or not mask.any():
        raise ValueError("DEM mask must match the two-dimensional terrain grid")
    if epsg != 26910 or cell != 30 or not np.isfinite([x0, y0]).all():
        raise ValueError("Requires the existing EPSG:26910 30-m DEM grid")
    rows, cols = mask.shape
    return {"rows": rows, "cols": cols, "mask": mask,
            "first_x": x0, "first_y": y0, "cell": cell, "epsg": epsg}


def export_params(grid: dict) -> dict:
    """ArcGIS bounding *edges*; pixels must align with DEM cell centres."""
    c = grid["cell"]
    xmin = grid["first_x"] - c / 2
    ymax = grid["first_y"] + c / 2
    xmax = xmin + c * grid["cols"]
    ymin = ymax - c * grid["rows"]
    # Fixed-point formatting avoids scientific notation in ArcGIS bbox parsing.
    def decimal(v: float) -> str:
        return f"{v:.3f}".rstrip("0").rstrip(".")
    bounds = ",".join(decimal(v) for v in (xmin, ymin, xmax, ymax))
    return {"f": "image", "bbox": bounds,
            "bboxSR": 26910, "imageSR": 26910,
            "size": f"{grid['cols']},{grid['rows']}", "format": "tiff",
            "pixelType": "S16", "interpolation": "RSP_NearestNeighbor"}


def validate_service(meta: dict) -> None:
    sr = meta.get("spatialReference") or {}
    if (meta.get("name") != SERVICE_NAME or sr.get("wkid") != 5070 or
            meta.get("pixelSizeX") != 30 or meta.get("pixelSizeY") != 30 or
            meta.get("pixelType") != "S16" or meta.get("bandCount") != 1 or
            meta.get("noDataValue") != NODATA or
            meta.get("serviceDataType") != "esriImageServiceDataTypeThematic"):
        raise ValueError("LANDFIRE service/version or categorical raster specification changed")


def inspect_export(path: Path, grid: dict) -> np.ndarray:
    """Reject RGB renderings, wrong classes/CRS, shifted or smoothed pixels."""
    with Image.open(path) as img:
        tags = img.tag_v2
        if img.format != "TIFF" or img.size != (grid["cols"], grid["rows"]):
            raise ValueError("LANDFIRE TIFF dimensions differ from DEM grid")
        if tuple(tags.get(258, ())) != (16,) or tuple(tags.get(339, ())) != (2,):
            raise ValueError("Expected raw single-band signed 16-bit fuel codes")
        keys = tags.get(34735)
        if not keys or len(keys) != 4 + 4 * keys[3]:
            raise ValueError("Fuel GeoTIFF has no valid coordinate key directory")
        simple = {keys[i]: keys[i + 3] for i in range(4, len(keys), 4)
                  if keys[i + 1] == 0 and keys[i + 2] == 1}
        if simple.get(1025) != 1 or simple.get(3072) != grid["epsg"]:
            raise ValueError("Fuel GeoTIFF must be pixel-area EPSG:26910")
        scale, tie = tags.get(33550), tags.get(33922)
        if not scale or not tie or len(scale) != 3 or len(tie) != 6:
            raise ValueError("Missing projected GeoTIFF affine tags")
        c = grid["cell"]
        left = grid["first_x"] - c / 2
        top = grid["first_y"] + c / 2
        if (abs(scale[0] - c) > 1e-5 or abs(scale[1] - c) > 1e-5 or
                abs(tie[3] - tie[0] * c - left) > 1e-3 or
                abs(tie[4] + tie[1] * c - top) > 1e-3):
            raise ValueError("Fuel GeoTIFF grid is offset from USGS DEM")
        out = np.asarray(img)
        if out.ndim != 2 or out.dtype.kind not in "iu":
            raise ValueError("LANDFIRE response must contain integer fuel classes")
        if out.min() < -32768 or out.max() > 32767:
            raise ValueError("Fuel class exceeds signed 16-bit range")
        return out.astype(np.int16, copy=True)


def _write_json(path: Path, obj: dict) -> None:
    partial = path.with_name(path.name + ".partial")
    try:
        partial.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n",
                           encoding="utf-8")
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def acquire(data_dir: Path, grid: dict, offline: bool) -> tuple[Path, dict]:
    """Cache one exact public AOI export and its native service specification."""
    folder = data_dir / "raw/landfire"
    tif = folder / RAW_TIFF
    source_meta = folder / "service_metadata.json"
    receipt = folder / "source_receipt.json"
    params = export_params(grid)
    present = [p.is_file() for p in (tif, source_meta, receipt)]
    if all(present):
        meta = json.loads(source_meta.read_text(encoding="utf-8"))
        validate_service(meta)
        saved = json.loads(receipt.read_text(encoding="utf-8"))
        if (saved.get("service_url") != SERVICE or
                saved.get("export_params") != params or
                saved.get("exported_bytes") != tif.stat().st_size):
            raise ValueError("Cached LANDFIRE vintage, grid or file length differs")
        return tif, saved
    if offline:
        raise FileNotFoundError("Offline LANDFIRE requires TIFF, metadata and source receipt")
    if any(present):
        raise ValueError("Incomplete LANDFIRE cache: inspect before re-fetching")
    folder.mkdir(parents=True, exist_ok=True)
    headers = {"User-Agent": USER_AGENT}
    meta_response = requests.get(SERVICE, params={"f": "pjson"},
                                 headers=headers, timeout=(15, 60))
    meta_response.raise_for_status()
    meta = meta_response.json()
    validate_service(meta)

    partial = tif.with_name(tif.name + ".partial")
    try:
        with requests.get(SERVICE + "/exportImage", params=params,
                          headers=headers, stream=True,
                          timeout=(20, 120)) as response:
            response.raise_for_status()
            if not response.headers.get("Content-Type", "").lower().startswith("image/tiff"):
                raise ValueError("LANDFIRE export did not return TIFF class values")
            with partial.open("wb") as f:
                for chunk in response.iter_content(1024 * 1024):
                    if chunk:
                        f.write(chunk)
            if (response.headers.get("Content-Length") and
                    partial.stat().st_size != int(response.headers["Content-Length"])):
                raise ValueError("Truncated LANDFIRE export")
            inspect_export(partial, grid)
            source_record = {
                "service_url": SERVICE, "export_url": SERVICE + "/exportImage",
                "export_params": params, "first_recorded_utc": now_utc(),
                "source_version": "LF 2024 CONUS FBFM40",
                "native_epsg": 5070, "export_epsg": 26910,
                "source_nodata_code": NODATA,
                "exported_bytes": partial.stat().st_size,
                "response_content_type": response.headers.get("Content-Type"),
                "http_last_modified": response.headers.get("Last-Modified"),
                "http_etag": response.headers.get("ETag"),
                "source_attribution": "LANDFIRE / USGS and USFS",
            }
        partial.replace(tif)
        _write_json(source_meta, meta)
        _write_json(receipt, source_record)
    finally:
        partial.unlink(missing_ok=True)
    return tif, source_record


def build(data_dir: Path, offline: bool = False) -> dict:
    started = time.perf_counter()
    grid = dem_grid(data_dir)
    tif, source = acquire(data_dir, grid, offline)
    classes = inspect_export(tif, grid)
    inside = grid["mask"]
    fuel = np.where(inside, classes, NODATA).astype(np.int16)
    valid_inside = inside & (fuel != NODATA)
    if not valid_inside.any():
        raise ValueError("No valid LANDFIRE fuel categories in study buffer")
    values, counts = np.unique(fuel[valid_inside], return_counts=True)
    by_code = {str(int(k)): int(n) for k, n in zip(values, counts)}
    result = {
        "stage": "L0-b-LANDFIRE-FBFM40", "generated_utc": now_utc(),
        "source": "LF 2024 CONUS FBFM40 / USGS-USFS",
        "source_receipt": str(tif.parent / "source_receipt.json"),
        "source_first_recorded_utc": source["first_recorded_utc"],
        "resampling": "nearest-neighbour categorical source 5070 -> target 26910",
        "categorical_classes": by_code,
        "qc": {"shape_rows_cols": [grid["rows"], grid["cols"]],
               "buffer_cell_count": int(inside.sum()),
               "valid_fuel_inside_count": int(valid_inside.sum()),
               "nodata_inside_count": int((inside & ~valid_inside).sum()),
               "unique_valid_classes": len(by_code)},
        "limits": "Fuel labels are not fire speeds, hazard probabilities, safe exits or evacuation results",
        "elapsed_seconds": round(time.perf_counter() - started, 3),
    }
    out = data_dir / "processed/landfire"
    out.mkdir(parents=True, exist_ok=True)
    target = out / OUTPUT_NPZ
    partial = out / (OUTPUT_NPZ + ".partial")
    try:
        with partial.open("wb") as fd:
            np.savez_compressed(fd, fuel_code=fuel, within_buffer=inside,
                                source_nodata_code=NODATA,
                                first_x_center_m=grid["first_x"],
                                first_y_center_m=grid["first_y"],
                                cell_size_m=grid["cell"], crs_epsg=grid["epsg"])
        partial.replace(target)
    finally:
        partial.unlink(missing_ok=True)
    result["elapsed_seconds"] = round(time.perf_counter() - started, 3)
    _write_json(out / "receipt.json", result)
    return result


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--offline", action="store_true",
                   help="Use captured public TIFF and metadata; never make HTTP requests")
    p.add_argument("--data-dir", type=Path,
                   default=Path(__file__).resolve().parents[1] / "data")
    args = p.parse_args()
    result = build(args.data_dir, args.offline)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
