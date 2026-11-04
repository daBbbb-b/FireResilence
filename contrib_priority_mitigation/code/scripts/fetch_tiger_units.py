"""Retrieve 2024 Census geography and construct Berkeley/Oakland study units.

Only geography is produced in this stage, **not** estimates of population or
evacuation outcomes. The complete source archives are cached under data/raw/;
analysis uses only the overlapping block groups in data/processed/.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import geopandas as gpd
import requests


TIGER_URLS = {
    "place": "https://www2.census.gov/geo/tiger/TIGER2024/PLACE/tl_2024_06_place.zip",
    "bg": "https://www2.census.gov/geo/tiger/TIGER2024/BG/tl_2024_06_bg.zip",
}
TARGET_CITIES = ("Berkeley", "Oakland")
SOURCE_CRS = "EPSG:4269"  # TIGER/Line 2024 NAD83 longitude/latitude
ANALYSIS_CRS = "EPSG:26910"  # metres; NAD83 UTM zone 10N
USER_AGENT = "CE263H-Wildfire-Egress-Research/0.1 (public-data academic research)"


def validate_archive(path: Path) -> None:
    """Fail rather than using an HTML error page or truncated download as ZIP."""
    try:
        with ZipFile(path) as zf:
            names = zf.namelist()
            if not any(name.lower().endswith(".shp") for name in names):
                raise ValueError(f"No .shp in Census archive: {path}")
            if zf.testzip() is not None:
                raise ValueError(f"Damaged ZIP member in {path}")
    except BadZipFile as exc:
        raise ValueError(f"Not a ZIP archive: {path}") from exc


def fetch_archive(url: str, destination: Path, *, offline: bool) -> str:
    """Use cached official TIGER ZIP or download atomically, with bounded retries."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_file():
        validate_archive(destination)
        return "cached"
    if offline:
        raise FileNotFoundError(f"Offline mode requires existing archive: {destination}")

    import time

    temporary = destination.with_suffix(destination.suffix + ".partial")
    for attempt in range(1, 4):
        try:
            with requests.get(
                url,
                headers={"User-Agent": USER_AGENT},
                stream=True,
                timeout=(15, 90),
            ) as response:
                response.raise_for_status()
                if "zip" not in response.headers.get("Content-Type", "").lower():
                    raise ValueError(f"Expected ZIP from {url}, got {response.headers.get('Content-Type')}")
                with temporary.open("wb") as output:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            output.write(chunk)
            validate_archive(temporary)
            temporary.replace(destination)
            return "downloaded"
        except (requests.RequestException, ValueError, OSError) as exc:
            temporary.unlink(missing_ok=True)
            if attempt == 3:
                raise RuntimeError(f"Failed {url} after {attempt} attempts") from exc
            time.sleep(attempt)
    raise AssertionError("unreachable")


def construct_study_units(
    places: gpd.GeoDataFrame,
    block_groups: gpd.GeoDataFrame,
    *,
    buffer_m: float = 5000,
) -> tuple[gpd.GeoDataFrame, gpd.GeoDataFrame, gpd.GeoDataFrame]:
    """Select full BG geometries intersecting city union or routing buffer.

    Only BGs with positive-area overlap count as study-area units. Buffer
    BGs are contextual units (for later routing) and are NOT study population.
    """
    if buffer_m <= 0:
        raise ValueError("buffer_m must be positive (metres)")
    if places.crs is None or block_groups.crs is None:
        raise ValueError("Census layers must include an explicit source CRS")

    city = places.loc[places["NAME"].isin(TARGET_CITIES)].copy()
    if set(city["NAME"]) != set(TARGET_CITIES) or len(city) != len(TARGET_CITIES):
        raise ValueError("Expected exactly one Berkeley and one Oakland place polygon")
    city = city.to_crs(ANALYSIS_CRS)
    selected_places = city[["NAME", "geometry"]].sort_values("NAME").reset_index(drop=True)
    city_union = selected_places.geometry.union_all()
    city_buffer = city_union.buffer(buffer_m)

    bg = block_groups.to_crs(ANALYSIS_CRS)
    if "GEOID" not in bg.columns or bg["GEOID"].isna().any():
        raise ValueError("TIGER block groups must have non-null GEOID")
    bg = bg.loc[bg.geometry.intersects(city_buffer), ["GEOID", "geometry"]].copy()
    if bg.empty:
        raise ValueError("No block groups intersect the city plus routing buffer")
    bg["GEOID"] = bg["GEOID"].astype(str).str.zfill(12)
    if (bg["GEOID"].str.len() != 12).any() or bg["GEOID"].duplicated().any():
        raise ValueError("Expected distinct 12-digit block-group GEOIDs")

    # An outer-boundary-only touch has zero area, and should not become a unit.
    area = bg.geometry.area
    if (area <= 0).any():
        raise ValueError("Empty/zero-area block group geometry")
    bg["core_overlap_fraction"] = bg.geometry.intersection(city_union).area / area
    bg["is_core"] = bg["core_overlap_fraction"] > 0
    bg = bg.sort_values("GEOID").reset_index(drop=True)
    if not bg["is_core"].any():
        raise ValueError("No positive-area block groups overlap Berkeley/Oakland")

    study_area = gpd.GeoDataFrame(
        {"zone": ["cities", "routing_buffer"], "geometry": [city_union, city_buffer]},
        crs=ANALYSIS_CRS,
    )
    return selected_places, bg, study_area


def build(data_root: Path, *, offline: bool = False, buffer_m: float = 5000) -> dict:
    raw = data_root / "raw" / "tiger2024"
    receipts: dict[str, dict] = {}
    for key, url in TIGER_URLS.items():
        archive = raw / url.rsplit("/", 1)[1]
        status = fetch_archive(url, archive, offline=offline)
        receipts[key] = {"url": url, "archive": str(archive), "status": status, "bytes": archive.stat().st_size}

    # GeoPandas / GDAL can open shapefile-in-ZIP without unpacking a 52+ MB archive.
    places = gpd.read_file(raw / "tl_2024_06_place.zip")
    block_groups = gpd.read_file(raw / "tl_2024_06_bg.zip")
    city, bg, study_area = construct_study_units(places, block_groups, buffer_m=buffer_m)

    out = data_root / "processed" / "tiger2024"
    out.mkdir(parents=True, exist_ok=True)
    target = out / "berkeley_oakland_units.gpkg"
    target.unlink(missing_ok=True)  # output is fully reproducible; avoid stale layers
    city.to_file(target, layer="places", driver="GPKG")
    bg.to_file(target, layer="block_groups", driver="GPKG")
    study_area.to_file(target, layer="study_area", driver="GPKG")
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source_release": "TIGER/Line 2024",
        "original_crs": SOURCE_CRS,
        "processed_crs": ANALYSIS_CRS,
        "cities": list(TARGET_CITIES),
        "routing_buffer_m": buffer_m,
        "core_unit_definition": "2024 block group with positive polygon-area overlap with Berkeley or Oakland",
        "core_block_groups": int(bg.is_core.sum()),
        "routing_context_block_groups": int((~bg.is_core).sum()),
        "archive_receipts": receipts,
        "population_estimates_included": False,
        "warning": "Not fire spread, evacuation outcome, or population allocation estimates",
    }
    (out / "receipt.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=Path(__file__).resolve().parents[1] / "data")
    parser.add_argument("--offline", action="store_true", help="Require pre-existing valid source ZIPs")
    parser.add_argument("--buffer-m", type=float, default=5000, help="Routing context buffer (metres)")
    args = parser.parse_args()
    print(json.dumps(build(args.data_root, offline=args.offline, buffer_m=args.buffer_m), indent=2))


if __name__ == "__main__":
    main()
