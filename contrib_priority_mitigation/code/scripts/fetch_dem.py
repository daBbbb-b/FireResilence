"""USGS 3DEP 1-arc-second DEM -> offline-reproducible 30-metre terrain slopes.

This creates terrain inputs, not fire-arrival predictions or evacuation results.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import time
import xml.etree.ElementTree as ET

import geopandas as gpd
import numpy as np
from PIL import Image
from pyproj import Transformer
import requests
from shapely import contains_xy


STEM = "USGS_1_n38w123"
URL = ("https://rockyweb.usgs.gov/vdelivery/Datasets/Staged/Elevation/1/"
       "TIFF/current/n38w123/" + STEM)
PRODUCT_TITLE = "USGS 1 Arc Second n38w123 20250826"
USER_AGENT = "CE263H-Wildfire-Egress-Research/0.1 (public academic data)"
CELL_M = 30.0


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def inspect_xml(path: Path) -> dict:
    root = ET.parse(path).getroot()
    keys = ("title", "horizdn", "altdatum", "altunits", "longres", "latres")
    fields = {k: root.findtext(".//" + k) for k in keys}
    if not all(fields.values()):
        raise ValueError("Incomplete USGS 3DEP metadata XML")
    if fields["title"] != PRODUCT_TITLE:
        raise ValueError("USGS current tile product changed; explicit re-review required")
    if fields["horizdn"] != "North American Datum of 1983":
        raise ValueError("Unexpected source horizontal datum")
    if fields["altdatum"] != "North American Vertical Datum of 1988":
        raise ValueError("Unexpected source vertical datum")
    if fields["altunits"].lower() != "meters":
        raise ValueError("DEM elevation units must be metres")
    for key in ("longres", "latres"):
        if abs(abs(float(fields[key])) - 1 / 3600) > 1e-7:
            raise ValueError("Source metadata must specify 1 arc-second")
    return fields


def inspect_tiff(path: Path) -> dict:
    """Read GeoTIFF tiepoints, pixel convention, NAD83 datum and NoData."""
    with Image.open(path) as im:
        if im.format != "TIFF" or im.mode != "F":
            raise ValueError("Expected float32 GeoTIFF")
        t = im.tag_v2
        directory = t.get(34735)
        if not directory or directory[0] != 1 or len(directory) != 4 + 4 * directory[3]:
            raise ValueError("GeoTIFF missing valid geographic key directory")
        keys = {directory[i]: directory[i + 3] for i in range(4, len(directory), 4)
                if directory[i + 1] == 0 and directory[i + 2] == 1}
        if keys.get(2048) != 4269 or keys.get(2054) != 9102:
            raise ValueError("Expected EPSG:4269 NAD83 degrees in TIFF")
        raster_type = keys.get(1025)
        if raster_type not in (1, 2):
            raise ValueError("Missing PixelIsArea/PixelIsPoint flag")
        scales, ties = t.get(33550), t.get(33922)
        if not scales or not ties or len(scales) != 3 or len(ties) != 6:
            raise ValueError("Missing geographic transform tags")
        sx, sy, sz = map(float, scales)
        ci, ri, _, lon, lat, _ = map(float, ties)
        if sz != 0 or abs(sx - 1 / 3600) > 1e-7 or abs(sy - 1 / 3600) > 1e-7:
            raise ValueError("Wrong DEM grid spacing or orientation")
        nodata = float(t[42113])
        if not np.isfinite(nodata):
            raise ValueError("Invalid GeoTIFF NoData")
        centre = 0.5 if raster_type == 1 else 0.0
        return {"width": im.width, "height": im.height,
                "left_lon": lon + (centre - ci) * sx,
                "top_lat": lat - (centre - ri) * sy,
                "step_lon": sx, "step_lat": sy,
                "raster_type": raster_type, "source_epsg": 4269,
                "nodata": nodata}


def fetch_source(path: Path, suffix: str, offline: bool) -> dict:
    """Stream the official public file once; all subsequent builds are local."""
    if path.is_file():
        if path.stat().st_size < 100:
            raise ValueError(f"Incomplete cached DEM file: {path}")
        return {"status": "cached", "bytes": path.stat().st_size}
    if offline:
        raise FileNotFoundError(f"Offline 3DEP source missing: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(path.suffix + ".partial")
    for attempt in range(3):
        try:
            with requests.get(URL + suffix, stream=True, timeout=(15, 90),
                              headers={"User-Agent": USER_AGENT}) as response:
                response.raise_for_status()
                content_type = response.headers.get("Content-Type", "").lower()
                if suffix == ".tif" and not any(x in content_type for x in ("tiff", "octet-stream")):
                    raise ValueError("USGS response is not a TIFF")
                expected = response.headers.get("Content-Length")
                with partial.open("wb") as dest:
                    for chunk in response.iter_content(1024 * 1024):
                        if chunk:
                            dest.write(chunk)
                if expected and partial.stat().st_size != int(expected):
                    raise ValueError("Truncated USGS download")
                with partial.open("rb") as data:
                    head = data.read(4)
                if suffix == ".tif" and head not in (b"II*\x00", b"MM\x00*"):
                    raise ValueError("Response has no TIFF signature")
                if suffix == ".xml" and not head.startswith(b"<?xm"):
                    raise ValueError("Response has no XML signature")
                partial.replace(path)
                return {"status": "downloaded", "bytes": path.stat().st_size,
                        "retrieved_utc": now_utc(),
                        "http_last_modified": response.headers.get("Last-Modified", "")}
        except (requests.RequestException, ValueError, OSError):
            partial.unlink(missing_ok=True)
            if attempt == 2:
                raise
            time.sleep(attempt + 1)
    raise AssertionError("Unreachable downloader state")


def load_sources(data_dir: Path, offline: bool) -> tuple[Path, dict, dict, dict]:
    raw = data_dir / "raw/dem"
    states = {suffix[1:]: fetch_source(raw / (STEM + suffix), suffix, offline)
              for suffix in (".xml", ".tif")}
    xml = inspect_xml(raw / (STEM + ".xml"))
    tags = inspect_tiff(raw / (STEM + ".tif"))
    receipt = raw / "source_receipt.json"
    if receipt.exists():
        original = json.loads(receipt.read_text(encoding="utf-8"))
        if original.get("product_title") != xml["title"]:
            raise ValueError("DEM source pair differs from stored product title")
    elif offline:
        raise FileNotFoundError("Offline 3DEP build requires cached source receipt")
    else:
        original = {
            "product_title": xml["title"], "first_recorded_utc": now_utc(),
            "source_urls": {s[1:]: URL + s for s in (".xml", ".tif")},
            "first_record_file_status": states,
            "source_bytes": {s[1:]: (raw / (STEM + s)).stat().st_size
                             for s in (".xml", ".tif")},
            "limitations": "Already cached input has no verified GET timestamp; USGS current URL is mutable.",
        }
        receipt.write_text(json.dumps(original, indent=2) + "\n", encoding="utf-8")
    for suffix in (".xml", ".tif"):
        actual = (raw / (STEM + suffix)).stat().st_size
        if original["source_bytes"][suffix[1:]] != actual:
            raise ValueError("3DEP source length differs from acquisition record")
    return raw / (STEM + ".tif"), xml, tags, {"record": original, "run": states}


def read_buffer(data_dir: Path):
    path = data_dir / "processed/tiger2024/berkeley_oakland_units.gpkg"
    if not path.is_file():
        raise FileNotFoundError(f"Run TIGER stage first: {path}")
    areas = gpd.read_file(path, layer="study_area")
    if areas.crs is None or "zone" not in areas:
        raise ValueError("Study area lacks an explicit CRS or zone")
    selected = areas.to_crs(epsg=26910).loc[lambda f: f.zone == "routing_buffer"]
    if len(selected) != 1 or selected.geometry.iloc[0].is_empty or not selected.geometry.iloc[0].is_valid:
        raise ValueError("Expected one valid 5-km routing buffer polygon")
    return selected.geometry.iloc[0]


def projected_centres(bounds, cell_m: float = CELL_M, halo: int = 2):
    """Aligned 30-metre UTM target pixel centres (y descending)."""
    if not math.isfinite(cell_m) or cell_m <= 0 or not 0 <= halo <= 10:
        raise ValueError("Invalid output grid specification")
    xmin, ymin, xmax, ymax = bounds
    if not (xmin < xmax and ymin < ymax):
        raise ValueError("Invalid buffer bounds")
    left = (math.floor(xmin / cell_m) - halo) * cell_m
    right = (math.ceil(xmax / cell_m) + halo) * cell_m
    bottom = (math.floor(ymin / cell_m) - halo) * cell_m
    top = (math.ceil(ymax / cell_m) + halo) * cell_m
    x = left + (np.arange(round((right - left) / cell_m)) + 0.5) * cell_m
    y = top - (np.arange(round((top - bottom) / cell_m)) + 0.5) * cell_m
    return x, y


def sample_source(elev: np.ndarray, tags: dict, lon, lat) -> np.ndarray:
    """Bilinear geographic sampling; outside/NoData never clamped or filled."""
    if elev.shape != (tags["height"], tags["width"]):
        raise ValueError("GeoTIFF dimensions disagree with source array")
    cols = (np.asarray(lon) - tags["left_lon"]) / tags["step_lon"]
    rows = (tags["top_lat"] - np.asarray(lat)) / tags["step_lat"]
    finite = np.isfinite(rows) & np.isfinite(cols)
    valid = (finite & (cols >= 0) & (cols <= tags["width"] - 1)
             & (rows >= 0) & (rows <= tags["height"] - 1))
    # Explicit weighted interpolation avoids the NaN * 0 contamination in
    # generic resamplers at a valid pixel adjacent to a NoData neighbour.
    c0 = np.floor(np.where(finite, cols, 0)).astype(np.int64)
    r0 = np.floor(np.where(finite, rows, 0)).astype(np.int64)
    dx = np.clip(cols - c0, 0, 1)
    dy = np.clip(rows - r0, 0, 1)
    c0 = np.clip(c0, 0, tags["width"] - 1)
    r0 = np.clip(r0, 0, tags["height"] - 1)
    c1 = np.minimum(c0 + 1, tags["width"] - 1)
    r1 = np.minimum(r0 + 1, tags["height"] - 1)
    out = np.zeros_like(cols, dtype=np.float32)
    for rr, cc, weight in (
        (r0, c0, (1 - dx) * (1 - dy)),
        (r0, c1, dx * (1 - dy)),
        (r1, c0, (1 - dx) * dy),
        (r1, c1, dx * dy),
    ):
        values = elev[rr, cc]
        usable = np.isfinite(values)
        valid &= usable | (weight <= 1e-12)
        out += np.where(usable, values, 0) * weight
    return np.where(valid, out, np.nan).astype(np.float32)


def slope_degrees(elev: np.ndarray, cell_m: float) -> np.ndarray:
    """Finite differences over *metres*, not source longitude/latitude degrees."""
    if elev.ndim != 2 or min(elev.shape) < 3 or not math.isfinite(cell_m) or cell_m <= 0:
        raise ValueError("Slope requires a 2D elevation array and positive metre spacing")
    dzdy, dzdx = np.gradient(elev.astype(np.float64), cell_m)
    return np.degrees(np.arctan(np.hypot(dzdx, dzdy))).astype(np.float32)


def terrain_grid(source: np.ndarray, tags: dict, buffer, cell_m: float = CELL_M):
    """Transform study-buffer centres, interpolate DEM, then mask slopes."""
    x, y = projected_centres(buffer.bounds, cell_m)
    xx, yy = np.meshgrid(x, y)
    lon, lat = Transformer.from_crs(26910, 4269, always_xy=True).transform(xx, yy)
    cols = (lon - tags["left_lon"]) / tags["step_lon"]
    rows = (tags["top_lat"] - lat) / tags["step_lat"]
    # Keep a one-pixel source margin for interpolation and derivative halos.
    if not (np.all((cols >= 1) & (cols <= tags["width"] - 2))
            and np.all((rows >= 1) & (rows <= tags["height"] - 2))):
        raise ValueError("Requested buffer plus halo extends outside 3DEP tile")
    elevation = sample_source(source, tags, lon, lat)
    slope = slope_degrees(elevation, cell_m)
    inside = contains_xy(buffer, xx, yy)
    valid = inside & np.isfinite(elevation) & np.isfinite(slope)
    if not inside.any() or not valid.any():
        raise ValueError("No valid elevation/slope in routing buffer")
    elevation[~inside] = np.nan
    slope[~inside] = np.nan
    return x, y, elevation, slope, inside, valid


def build(data_dir: Path, offline: bool = False) -> dict:
    tif, xml, tags, acquisition = load_sources(data_dir, offline)
    area = read_buffer(data_dir)
    with Image.open(tif) as im:
        original = np.asarray(im, dtype=np.float32).copy()
    original[original == tags["nodata"]] = np.nan
    x, y, elevation, slope, inside, valid = terrain_grid(original, tags, area)
    del original
    qc = {
        "shape_rows_cols": [len(y), len(x)], "resolution_m": CELL_M,
        "inside_cell_count": int(inside.sum()), "valid_inside_cell_count": int(valid.sum()),
        "valid_inside_fraction": round(float(valid.sum() / inside.sum()), 8),
        "invalid_inside_cell_count": int(inside.sum() - valid.sum()),
        "median_slope_degrees": round(float(np.median(slope[valid])), 5),
        "p95_slope_degrees": round(float(np.percentile(slope[valid], 95)), 5),
        "maximum_slope_degrees": round(float(np.max(slope[valid])), 5),
    }
    if not 0 <= qc["maximum_slope_degrees"] < 90:
        raise ValueError("Implausible slope range")
    dest = data_dir / "processed/dem"
    dest.mkdir(parents=True, exist_ok=True)
    outfile = dest / "berkeley_oakland_dem_slope_30m.npz"
    partial = dest / (outfile.name + ".partial")
    try:
        with partial.open("wb") as stream:
            np.savez_compressed(stream, elevation_m=elevation, slope_deg=slope,
                                within_buffer=inside, first_x_center_m=x[0],
                                first_y_center_m=y[0], cell_size_m=CELL_M,
                                crs_epsg=26910)
        partial.replace(outfile)
    finally:
        partial.unlink(missing_ok=True)
    receipt = {
        "stage": "L0-b-USGS-3DEP-DEM", "generated_at_utc": now_utc(),
        "product_title": xml["title"], "source_urls": acquisition["record"]["source_urls"],
        "source_first_recorded_utc": acquisition["record"]["first_recorded_utc"],
        "source_file_status_this_run": acquisition["run"],
        "source_xml": xml, "source_geotiff": tags,
        "source_horizontal_crs": "NAD83 geographic EPSG:4269",
        "source_vertical_crs": "NAVD88; metres",
        "derived_crs": "NAD83 UTM zone 10N EPSG:26910",
        "method": "Bilinear native DEM to UTM centres; 30 m finite differences; 2-cell halo; strict NoData mask",
        "output": outfile.name, "qc": qc,
        "limitations": "Terrain input only: no simulated wildfire, evacuation, or real-world outcome",
    }
    (dest / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return receipt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="Never use HTTP; require cached TIFF, XML and receipt")
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parents[1] / "data")
    args = parser.parse_args()
    started = time.perf_counter()
    receipt = build(args.data_dir, offline=args.offline)
    print(json.dumps({"source": receipt["product_title"], "qc": receipt["qc"],
                      "elapsed_seconds": round(time.perf_counter() - started, 2)}, indent=2))


if __name__ == "__main__":
    main()
