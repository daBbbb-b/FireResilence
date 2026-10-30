"""Download authoritative Census and CAL FIRE data, with local provenance."""
from __future__ import annotations

import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import requests
import shapely
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from .common import atomic_json, file_sha256, log, path, utc_now

TIGER = "https://tigerweb.geo.census.gov/arcgis/rest/services/TIGERweb/tigerWMS_ACS2024/MapServer"
CALFIRE = "https://services1.arcgis.com/jUJYIo9tSA7EHvfZ/arcgis/rest/services"
FHSZ = {
    "LRA_2025": f"{CALFIRE}/FHSALRA25_v1_All/FeatureServer/0",
    "SRA_2024": f"{CALFIRE}/FHSZSRA_23_3/FeatureServer/0",
}


def session() -> requests.Session:
    s = requests.Session()
    s.headers["User-Agent"] = "Berkeley-Oakland academic wildfire minimum example"
    s.mount("https://", HTTPAdapter(max_retries=Retry(total=4, backoff_factor=1,
            status_forcelist=[429, 500, 502, 503, 504])))
    return s


def download(url: str, target: Path) -> Path:
    if target.exists() and target.with_suffix(target.suffix + ".source.json").exists():
        return target
    log(f"Downloading {target.name}")
    s = session()
    with s.get(url, timeout=(20, 180), stream=True) as r:
        r.raise_for_status()
        if "text/html" in r.headers.get("Content-Type", ""):
            raise RuntimeError(f"Expected data, got HTML from {url}")
        tmp = path(f"temp/{target.name}.download")
        with tmp.open("wb") as f:
            for chunk in r.iter_content(1024 * 1024):
                f.write(chunk)
        tmp.replace(target)
    atomic_json(target.with_suffix(target.suffix + ".source.json"), {
        "url": url, "retrieved_utc": utc_now(), "sha256": file_sha256(target),
        "bytes": target.stat().st_size})
    return target


def get_json(s, url, params):
    r = s.get(url, params=params, timeout=(20, 180))
    r.raise_for_status()
    j = r.json()
    if "error" in j:
        raise RuntimeError(f"ArcGIS error at {url}: {j['error']}")
    return j


def arcgis(url: str, target: Path, where="1=1", bbox=None) -> gpd.GeoDataFrame:
    """ID-based paging avoids truncation even when result-offset paging is unsupported."""
    if target.exists() and target.with_suffix(".source.json").exists():
        return gpd.read_file(target)
    s = session()
    meta = get_json(s, url, {"f": "json"})
    atomic_json(target.with_suffix(".metadata.json"), meta)
    params = {"f": "json", "where": where, "returnIdsOnly": "true"}
    if bbox is not None:
        params.update(geometry=",".join(map(str, bbox)), geometryType="esriGeometryEnvelope",
                      inSR=4326, spatialRel="esriSpatialRelIntersects")
    ids = sorted(get_json(s, url + "/query", params).get("objectIds") or [])
    features = []
    for start in range(0, len(ids), 100):
        chunk = get_json(s, url + "/query", {
            "f": "geojson", "objectIds": ",".join(map(str, ids[start:start + 100])),
            "outFields": "*", "outSR": 4326, "returnGeometry": "true"})
        if chunk.get("exceededTransferLimit") or len(chunk.get("features", [])) != len(ids[start:start + 100]):
            raise RuntimeError(f"Incomplete ArcGIS chunk at {url}")
        features.extend(chunk["features"])
    atomic_json(target, {"type": "FeatureCollection", "features": features})
    atomic_json(target.with_suffix(".source.json"), {
        "url": url, "where": where, "bbox": list(bbox) if bbox is not None else None,
        "retrieved_utc": utc_now(), "feature_count": len(features), "sha256": file_sha256(target)})
    if not features:
        return gpd.GeoDataFrame({"geometry": []}, crs=4326)
    return gpd.GeoDataFrame.from_features(features, crs=4326)


def acs_table(table: str, cfg: dict) -> pd.DataFrame:
    year = cfg["acs_year"]
    url = (f"https://www2.census.gov/programs-surveys/acs/summary_file/{year}/"
           f"table-based-SF/data/5YRData/acsdt5y{year}-{table.lower()}.dat")
    raw = download(url, path(f"data/raw/acs/acsdt5y{year}-{table.lower()}.dat"))
    frame = pd.read_csv(raw, sep="|", dtype=str)
    prefix = tuple("1500000US" + cfg["state_fips"] + county
                   for county in cfg.get("source_counties", [cfg["county_fips"]]))
    frame = frame.loc[frame.GEO_ID.str.startswith(prefix)].copy()
    frame["GEOID"] = frame.GEO_ID.str.split("US").str[-1]
    return frame


def prepare_block_groups(cfg: dict) -> gpd.GeoDataFrame:
    target = path("data/processed/communities/communities.parquet")
    # Prepared inputs are versioned by the run manifest; run --rebuild-data after source changes.
    if target.exists():
        return gpd.read_parquet(target)
    if cfg["acs_year"] != 2024:
        raise ValueError("This release pins full-resolution TIGERweb boundaries to ACS 2024")
    places = arcgis(TIGER + "/28", path("data/raw/census/cities_2024.geojson"),
                    "STATE='06' AND BASENAME IN ('Berkeley','Oakland')").to_crs(cfg["crs"])
    if len(places) != 2:
        raise RuntimeError("Expected exactly Berkeley and Oakland")
    blocks = arcgis(TIGER + "/10", path("data/raw/census/block_groups_2024.geojson"),
                    "STATE='06' AND COUNTY='001'").to_crs(cfg["crs"])
    blocks["geometry"] = shapely.make_valid(blocks.geometry.array)
    water_file = download("https://www2.census.gov/geo/tiger/TIGER2024/AREAWATER/tl_2024_06001_areawater.zip",
                          path("data/raw/census/tl_2024_06001_areawater.zip"))
    water = gpd.read_file(water_file).to_crs(cfg["crs"])
    water_union = shapely.union_all(shapely.make_valid(water.geometry.array))
    blocks["land_geometry"] = gpd.GeoSeries(
        shapely.difference(blocks.geometry.array, water_union), index=blocks.index, crs=cfg["crs"])
    blocks["land_area_m2"] = blocks.land_geometry.area
    # Selection uses positive land area, not boundary touching or offshore water overlap.
    memberships = []
    fractions = []
    for _, b in blocks.iterrows():
        overlap = {str(c.BASENAME): float(b.land_geometry.intersection(c.geometry).area)
                   for _, c in places.iterrows()}
        memberships.append(";".join(k for k, v in overlap.items() if v > 0.01))
        fractions.append({k: v / b.land_area_m2 if b.land_area_m2 > 0 else 0 for k, v in overlap.items()})
    blocks["cities"] = memberships
    blocks["city_fraction_berkeley"] = [f["Berkeley"] for f in fractions]
    blocks["city_fraction_oakland"] = [f["Oakland"] for f in fractions]
    blocks = blocks.loc[(blocks.cities != "") & (blocks.land_area_m2 > 0)].copy()
    blocks["city_fraction_total"] = blocks.city_fraction_berkeley + blocks.city_fraction_oakland
    blocks["partial_city_overlap"] = blocks.city_fraction_total < 0.999
    blocks["census_land_area_m2"] = pd.to_numeric(blocks.AREALAND)
    # Geometric land denominator matches exactly the land used for grids and damage.
    for table, label in [("B01003", "population"), ("B19013", "income")]:
        acs = acs_table(table, cfg).set_index("GEOID")
        for suffix, kind in [("E001", "estimate"), ("M001", "moe")]:
            values = pd.to_numeric(blocks.GEOID.map(acs[f"{table}_{suffix}"]), errors="coerce")
            blocks[f"{label}_{kind}"] = values.where(values >= 0)
            blocks[f"{label}_{kind}_raw"] = blocks.GEOID.map(acs[f"{table}_{suffix}"])
        blocks[f"{label}_missing"] = blocks[f"{label}_estimate"].isna()
    blocks["population_density_km2"] = blocks.population_estimate / (blocks.land_area_m2 / 1e6)
    blocks["acs_year"] = cfg["acs_year"]
    blocks["income_definition"] = "Median household income, 2024 inflation-adjusted USD"
    blocks = blocks.sort_values("GEOID").reset_index(drop=True)
    blocks.to_parquet(target, index=False)
    places.to_parquet(path("data/processed/communities/cities.parquet"), index=False)
    places.to_crs(4326).to_file(path("data/processed/communities/cities.geojson"), driver="GeoJSON")
    blocks.drop(columns=["geometry", "land_geometry"]).to_csv(
        path("data/processed/communities/static_attributes.csv"), index=False)
    log(f"Prepared {len(blocks)} communities; {blocks.partial_city_overlap.sum()} cross city boundaries")
    return blocks


def hazards(cfg: dict, communities: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    target = path("data/processed/grid1500/units/hazards.parquet")
    if target.exists():
        return gpd.read_parquet(target)
    bbox = communities.to_crs(4326).total_bounds
    parts = []
    for label, url in FHSZ.items():
        h = arcgis(url, path(f"data/raw/fhsz/grid1500/{label}.geojson"), bbox=bbox)
        if len(h):
            h = h.to_crs(cfg["crs"])
            h["source_version"] = label
            h["hazard_class"] = h.FHSZ_Description.astype(str).str.strip()
            known = {"Moderate", "High", "Very High", "NonWildland"}
            if not set(h.hazard_class).issubset(known):
                raise RuntimeError(f"Unrecognized FHSZ classes: {set(h.hazard_class) - known}")
            h["geometry"] = shapely.make_valid(h.geometry.array)
            parts.append(h[["source_version", "hazard_class", "geometry"]])
    if not parts:
        raise RuntimeError("Both official hazard queries returned zero polygons; inspect coverage")
    h = gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), crs=cfg["crs"])
    h.to_parquet(target, index=False)
    h.to_crs(4326).to_file(path("data/processed/grid1500/units/hazards.geojson"), driver="GeoJSON")
    log(f"Prepared {len(h)} official FHSZ polygons")
    return h
