"""Lightweight offline Census boundaries and official FHSZ hazard polygons."""
from __future__ import annotations

import json
import geopandas as gpd
import shapely

from .common import atomic_json, path


def svg_path(geometry):
    if geometry is None or geometry.is_empty:
        return ""
    kind = geometry.geom_type
    if kind in ("MultiPolygon", "MultiLineString", "GeometryCollection"):
        return "".join(svg_path(g) for g in geometry.geoms)
    def ring(coords):
        return "M" + "L".join(f"{x:.1f},{-y:.1f}" for x, y, *_ in coords)
    if kind == "Polygon":
        return ring(geometry.exterior.coords) + "Z" + "".join(ring(r.coords) + "Z" for r in geometry.interiors)
    if kind in ("LineString", "LinearRing"):
        return ring(geometry.coords)
    return ""


def write_basemap(units):
    bounds = units.total_bounds
    extent = shapely.box(*bounds).buffer(1000)
    census = gpd.read_parquet(path("data/processed/grid1500/units/census_sources.parquet"))
    census = census.to_crs(units.crs)
    census = census.iloc[census.sindex.query(extent, predicate="intersects")].copy()
    census.geometry = census.geometry.intersection(extent).simplify(5, preserve_topology=True)
    census.geometry = shapely.set_precision(census.geometry.array, 0.1)
    hazard = gpd.read_parquet(path("data/processed/grid1500/units/hazards.parquet")).to_crs(units.crs)
    hazard = hazard.iloc[hazard.sindex.query(extent, predicate="intersects")].copy()
    layers = []
    colors = {"NonWildland": "#d9dfe3", "Moderate": "#f9d65c", "High": "#f39435", "Very High": "#c93030"}
    for label, color in colors.items():
        selected = hazard.loc[hazard.hazard_class == label]
        # Display-only dissolve/simplification: analytical risk geometry stays intact.
        geom = shapely.union_all(selected.geometry.array).intersection(extent).simplify(8, preserve_topology=True)
        layers.append({"hazard_class": label, "color": color,
                       "path": svg_path(shapely.set_precision(geom, 0.1))})
    data = {"census_path": "".join(svg_path(g) for g in census.geometry),
            "hazard_layers": layers, "census_block_groups": len(census),
            "census_geoids": census.GEOID.astype(str).tolist(), "crs": str(units.crs),
            "hazard_sources": sorted(hazard.source_version.unique().tolist()),
            "attribution": "Census: U.S. Census Bureau, ACS 2024 geography; FHSZ: CAL FIRE LRA 2025 / SRA 2024",
            "note": "No background road network. FHSZ is a static hazard layer, separate from simulated fire footprints."}
    target = path("output/grid1500/maps/assets/basemap.js")
    target.write_text("window.basemapData=" + json.dumps(data, separators=(",", ":")) + ";", encoding="utf-8")
    atomic_json(path("output/grid1500/maps/basemap_metadata.json"), {
        **{k: v for k, v in data.items() if k not in ("hazard_layers", "census_path")},
        "background_roads": False, "hazard_classes": list(colors),
        "hazard_polygon_count": len(hazard)})
    return target
