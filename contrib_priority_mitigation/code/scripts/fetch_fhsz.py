"""Acquire CAL FIRE FHSZ releases and build *separate* LRA and SRA map layers.

These static hazard classifications are not measured fire spread, road failure,
burn probabilities, evacuation outcomes or designated safe destinations.
An offline rebuild never contacts the live ArcGIS feature services.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path
import time

import geopandas as gpd
import requests
import shapely


ANALYSIS_CRS = "EPSG:26910"
RESPONSE_CRS = "EPSG:4326"
USER_AGENT = "CE263H-Wildfire-Egress-Research/0.1 (public-data academic research)"
FIELDS = "OBJECTID,SRA,FHSZ,FHSZ_Description"
CLASS_CODES = {
    (1, "Moderate"),
    (2, "High"),
    (3, "Very High"),
}
SOURCES = {
    "lra": {
        "url": "https://services2.arcgis.com/jeEP9c9zZoQQwtck/ArcGIS/rest/services/FHSZ_LRA_2025/FeatureServer/0",
        "item_id": "27cb8488d8b140c5bda9de103963eb6a",
        "native_epsg": 6420,
        "map_date": "2025-03-24",
        "legal_status": "CAL FIRE recommendation; local adoption not established",
        "jurisdiction": "LRA",
        "layer": "lra_2025_recommended",
    },
    "sra": {
        "url": "https://services.arcgis.com/UHg8l1wC48WQyDSO/ArcGIS/rest/services/CalFire_FHSZSRA_2024/FeatureServer/0",
        "item_id": "052f99b571ad4d68b7b9b083f2d57ba6",
        "native_epsg": 2226,
        "map_date": "2024-04-01",
        "legal_status": "effective in State Responsibility Area from 2024-04-01",
        "jurisdiction": "SRA",
        "layer": "sra_2024_effective",
    },
}


def _request_json(session: requests.Session, url: str, params: dict) -> dict:
    """Download bounded ArcGIS JSON with retry and explicit service-error checks."""
    for attempt in range(3):
        try:
            response = session.get(
                url, params=params, headers={"User-Agent": USER_AGENT}, timeout=(15, 90)
            )
            response.raise_for_status()
            payload = response.json()
            if not isinstance(payload, dict) or "error" in payload:
                raise ValueError(f"ArcGIS error at {url}: {str(payload)[:250]}")
            return payload
        except (requests.RequestException, ValueError) as exc:
            if attempt == 2:
                raise RuntimeError(f"Unable to retrieve valid ArcGIS JSON from {url}") from exc
            time.sleep(attempt + 1)
    raise AssertionError("unreachable")


def _bbox(study_file: Path) -> tuple[float, ...]:
    if not study_file.exists():
        raise FileNotFoundError(f"Generate TIGER study-area file first: {study_file}")
    study = gpd.read_file(study_file, layer="study_area")
    buffer = study.loc[study["zone"] == "routing_buffer"]
    if len(buffer) != 1 or buffer.crs is None:
        raise ValueError("Expected exactly one CRS-labelled TIGER routing_buffer polygon")
    return tuple(float(x) for x in buffer.to_crs(RESPONSE_CRS).total_bounds)


def _read_snapshot(raw_path: Path, metadata_path: Path, source: dict, bbox: tuple) -> tuple[dict, dict]:
    with gzip.open(raw_path, "rt", encoding="utf-8") as handle:
        data = json.load(handle)
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    if metadata.get("source_url") != source["url"] or metadata.get("bbox_wgs84") != list(bbox):
        raise ValueError("Cached FHSZ source or query bbox changed; do not silently reuse a stale extract")
    if (metadata.get("native_crs") != f"EPSG:{source['native_epsg']}"
            or metadata.get("map_date") != source["map_date"]
            or metadata.get("legal_status") != source["legal_status"]
            or metadata.get("geometry_response_crs") != RESPONSE_CRS):
        raise ValueError("Cached FHSZ CRS, release date or legal status does not match source registry")
    ids = validate_features(data, source["jurisdiction"])
    if ids != metadata.get("object_ids") or len(ids) != metadata.get("source_feature_count"):
        raise ValueError("Cached FHSZ data and source receipt disagree")
    return data, metadata


def validate_features(data: dict, jurisdiction: str) -> list[int]:
    """Require known hazard categories; LRA -3 is *unclassified*, not safe."""
    if data.get("type") != "FeatureCollection" or not isinstance(data.get("features"), list):
        raise ValueError("Expected an ArcGIS GeoJSON FeatureCollection")
    seen = set()
    for feature in data["features"]:
        properties = feature.get("properties") or {}
        oid = properties.get("OBJECTID")
        if isinstance(oid, bool) or not isinstance(oid, int) or oid in seen:
            raise ValueError("Missing, noninteger or duplicate FHSZ OBJECTID")
        seen.add(oid)
        if properties.get("SRA") != jurisdiction:
            raise ValueError("FHSZ jurisdiction differs from the requested layer")
        category = (properties.get("FHSZ"), properties.get("FHSZ_Description"))
        allowed = CLASS_CODES | ({(-3, "NonWildland")} if jurisdiction == "LRA" else set())
        if category not in allowed:
            raise ValueError(f"Unknown {jurisdiction} FHSZ class/code pair: {category}")
        geom = feature.get("geometry")
        if not isinstance(geom, dict) or geom.get("type") not in ("Polygon", "MultiPolygon"):
            raise ValueError(f"Missing or nonpolygon geometry for FHSZ OBJECTID {oid}")
    if not seen:
        raise ValueError("No feature geometries in FHSZ snapshot")
    return sorted(seen)


def _download_snapshot(
    session: requests.Session,
    source: dict,
    bbox: tuple[float, ...],
    raw_path: Path,
    metadata_path: Path,
) -> None:
    url = source["url"]
    info = _request_json(session, url, {"f": "json"})
    native = info.get("extent", {}).get("spatialReference", {})
    native_wkid = native.get("latestWkid", native.get("wkid"))
    field_names = {field.get("name") for field in info.get("fields", [])}
    if native_wkid != source["native_epsg"] or not set(FIELDS.split(",")).issubset(field_names):
        raise ValueError("Unexpected source CRS or missing CAL FIRE class fields")
    spatial_query = {
        "f": "json",
        "where": "1=1",
        "returnIdsOnly": "true",
        "geometry": ",".join(str(x) for x in bbox),
        "geometryType": "esriGeometryEnvelope",
        "spatialRel": "esriSpatialRelIntersects",
        "inSR": "4326",
    }
    ids = _request_json(session, url + "/query", spatial_query).get("objectIds")
    if not isinstance(ids, list) or not ids:
        raise ValueError("No FHSZ OBJECTIDs found in the buffered study extent")
    if len(set(ids)) != len(ids):
        raise ValueError("Feature service returned duplicate OBJECTIDs")

    features = []
    # Request uncut source polygons by ID and clip locally, preserving originals.
    for offset in range(0, len(ids), 20):
        batch = sorted(ids)[offset : offset + 20]
        result = _request_json(
            session,
            url + "/query",
            {
                "f": "geojson",
                "objectIds": ",".join(map(str, batch)),
                "outFields": FIELDS,
                "returnGeometry": "true",
                "outSR": "4326",
                "geometryPrecision": "7",
            },
        )
        if result.get("type") != "FeatureCollection" or result.get("exceededTransferLimit"):
            raise ValueError("Partial or invalid GeoJSON service response")
        batch_features = result.get("features", [])
        received_ids = {f.get("properties", {}).get("OBJECTID") for f in batch_features}
        if received_ids != set(batch) or len(batch_features) != len(batch):
            raise ValueError("Feature-service batch omitted or duplicated requested object IDs")
        features.extend(batch_features)

    result = {"type": "FeatureCollection", "features": sorted(features, key=lambda f: f["properties"]["OBJECTID"])}
    actual = validate_features(result, source["jurisdiction"])
    if actual != sorted(ids):
        raise ValueError("Not all advertised source features were retrieved")
    receipt = {
        "source_url": url,
        "arcgis_item_id": source["item_id"],
        "source_layer_name": info.get("name"),
        "native_crs": f"EPSG:{native_wkid}",
        "geometry_response_crs": RESPONSE_CRS,
        "geometry_precision_decimal_places": 7,
        "map_date": source["map_date"],
        "legal_status": source["legal_status"],
        "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        "service_last_edit_epoch_ms": info.get("editingInfo", {}).get("lastEditDate"),
        "bbox_wgs84": list(bbox),
        "query_method": "ArcGIS envelope intersection -> OBJECTIDs -> complete GeoJSON polygons in batches of 20",
        "source_feature_count": len(actual),
        "object_ids": actual,
        "classes": "1=Moderate; 2=High; 3=Very High; LRA -3=NonWildland (unclassified)",
        "attribution": "CAL FIRE / Office of the State Fire Marshal; source ArcGIS service; California Open Data (CC BY)",
    }
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    temp_raw = raw_path.with_suffix(raw_path.suffix + ".partial")
    temp_meta = metadata_path.with_suffix(metadata_path.suffix + ".partial")
    try:
        with gzip.open(temp_raw, "wt", encoding="utf-8") as handle:
            json.dump(result, handle, separators=(",", ":"))
        temp_meta.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        temp_raw.replace(raw_path)
        temp_meta.replace(metadata_path)
    finally:
        temp_raw.unlink(missing_ok=True)
        temp_meta.unlink(missing_ok=True)


def _polygonal_geometry(geometry):
    """Keep only polygonal parts if GEOS makes a GeometryCollection."""
    if geometry.geom_type == "Polygon":
        return geometry
    if geometry.geom_type in ("MultiPolygon", "GeometryCollection"):
        polygons = [_polygonal_geometry(piece) for piece in geometry.geoms]
        polygons = [part for part in polygons if part is not None and not part.is_empty]
        return shapely.union_all(polygons) if polygons else None
    return None


def clip_features(
    data: dict, jurisdiction: str, buffer: gpd.GeoSeries, *, repair_log: list[dict] | None = None
) -> gpd.GeoDataFrame:
    validate_features(data, jurisdiction)
    if buffer.crs is None:
        raise ValueError("Study buffer CRS must be known")
    vector = gpd.GeoDataFrame.from_features(data["features"], crs=RESPONSE_CRS)
    # The SRA service advertises 3D polygons; height is not used in 2D zoning.
    vector.geometry = shapely.force_2d(vector.geometry.array)
    vector = vector.to_crs(ANALYSIS_CRS)
    mask = buffer.to_crs(ANALYSIS_CRS).union_all()
    invalid = vector.loc[~vector.geometry.is_valid]
    for idx, row in invalid.iterrows():
        before = row.geometry
        reason = shapely.is_valid_reason(before)
        after = _polygonal_geometry(shapely.make_valid(before))
        if after is None or after.is_empty or not after.is_valid:
            raise ValueError(f"Unable to make valid FHSZ source OBJECTID {row.OBJECTID}")
        # buffer(0) gives a materially different interpretation of some invalid
        # polygons; record its in-area difference as a geometry sensitivity.
        alternate = _polygonal_geometry(before.buffer(0))
        local_disagreement = (
            after.intersection(mask).symmetric_difference(alternate.intersection(mask)).area / 1e6
            if alternate is not None else None
        )
        if repair_log is not None:
            repair_log.append({
                "object_id": int(row.OBJECTID),
                "category": str(row.FHSZ_Description),
                "invalid_reason": reason,
                "policy": "GEOS make_valid; preserve unaltered raw GeoJSON; polygonal parts only",
                "before_source_area_sqkm_noncanonical": round(before.area / 1e6, 6),
                "after_source_area_sqkm": round(after.area / 1e6, 6),
                "local_disagreement_with_buffer0_sqkm": round(local_disagreement, 6) if local_disagreement is not None else None,
            })
        vector.at[idx, "geometry"] = after
    if not vector.geometry.is_valid.all():
        raise ValueError("Source FHSZ polygon validity failed after explicit repair")
    clipped = gpd.clip(vector, mask, keep_geom_type=True)
    clipped = clipped.loc[clipped.geometry.area > 0].copy()
    clipped["jurisdiction"] = jurisdiction
    clipped["is_classified_hazard"] = clipped["FHSZ"].isin([1, 2, 3])
    clipped = clipped.sort_values("OBJECTID").reset_index(drop=True)
    if not clipped.geometry.is_valid.all():
        raise ValueError("Invalid geometry after FHSZ spatial clip")
    return clipped


def build(data_root: Path, *, offline: bool = False) -> dict:
    study_file = data_root / "processed" / "tiger2024" / "berkeley_oakland_units.gpkg"
    bbox = _bbox(study_file)
    study = gpd.read_file(study_file, layer="study_area")
    buffer = study.loc[study["zone"] == "routing_buffer", "geometry"]
    source_receipts = {}
    clipped_layers = {}
    for name, source in SOURCES.items():
        root = data_root / "raw" / "fhsz"
        raw_path = root / (source["layer"] + ".geojson.gz")
        metadata_path = root / (source["layer"] + ".json")
        if raw_path.exists() != metadata_path.exists():
            raise ValueError("Incomplete FHSZ snapshot: both GeoJSON and source receipt are required")
        status = "cached"
        if not raw_path.exists():
            if offline:
                raise FileNotFoundError(f"Offline mode requires complete FHSZ source snapshot: {raw_path}")
            with requests.Session() as session:
                _download_snapshot(session, source, bbox, raw_path, metadata_path)
            status = "downloaded"
        data, meta = _read_snapshot(raw_path, metadata_path, source, bbox)
        repairs: list[dict] = []
        clipped_layers[name] = clip_features(data, source["jurisdiction"], buffer, repair_log=repairs)
        classes = clipped_layers[name]["FHSZ_Description"].value_counts().sort_index().to_dict()
        source_receipts[name] = {
            **meta,
            "cache_status": status,
            "cached_geojson_gzip_bytes": raw_path.stat().st_size,
            "processed_feature_count": len(clipped_layers[name]),
            "repaired_source_feature_count": len(repairs),
            "geometry_repairs": repairs,
            "processed_classes": {str(k): int(v) for k, v in classes.items()},
            "processed_covered_sqkm": round(clipped_layers[name].geometry.union_all().area / 1e6, 4),
        }

    dest = data_root / "processed" / "fhsz"
    dest.mkdir(parents=True, exist_ok=True)
    gpkg = dest / "berkeley_oakland_fhsz.gpkg"
    temporary = dest / "berkeley_oakland_fhsz.partial.gpkg"
    temporary.unlink(missing_ok=True)
    try:
        for name, source in SOURCES.items():
            clipped_layers[name].to_file(temporary, layer=source["layer"], driver="GPKG")
        temporary.replace(gpkg)
    finally:
        temporary.unlink(missing_ok=True)

    lra = clipped_layers["lra"].geometry.union_all()
    sra = clipped_layers["sra"].geometry.union_all()
    receipt = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "study_source": str(study_file),
        "study_scope": "Berkeley + Oakland and their TIGER-derived 5-km routing buffer",
        "bbox_wgs84": list(bbox),
        "output_crs": ANALYSIS_CRS,
        "layers": {name: src["layer"] for name, src in SOURCES.items()},
        "sources": source_receipts,
        "lra_sra_spatial_overlap_sqkm": round(lra.intersection(sra).area / 1e6, 6),
        "not_a_safe_exit_or_fire_arrival_model": True,
        "caveat": "LRA is recommended, not verified adopted. FHSZ NonWildland/unmapped is not equivalent to fire-safe. SRA is effective. Neither is a burn-probability surface.",
    }
    (dest / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return receipt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=Path(__file__).resolve().parents[1] / "data")
    parser.add_argument("--offline", action="store_true", help="Use only previously cached GeoJSON snapshots")
    args = parser.parse_args()
    print(json.dumps(build(args.data_root, offline=args.offline), indent=2))


if __name__ == "__main__":
    main()
