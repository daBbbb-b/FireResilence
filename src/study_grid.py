"""Full 1.5 km square study units with auditable Census land-area weights."""
from __future__ import annotations

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from .acquire import TIGER, acs_table, arcgis, download
from .common import atomic_json, fingerprint, log, path


def square_units(city_land, step=1500):
    """Global UTM-origin lattice. Keep full squares intersecting city land (>1 m²)."""
    x0, y0, x1, y1 = city_land.bounds
    rows = []
    shapely.prepare(city_land)
    for iy in range(int(np.floor(y0 / step)), int(np.ceil(y1 / step))):
        for ix in range(int(np.floor(x0 / step)), int(np.ceil(x1 / step))):
            square = shapely.box(ix * step, iy * step, (ix + 1) * step, (iy + 1) * step)
            if not city_land.intersects(square):
                continue
            overlap = city_land.intersection(square)
            if overlap.area > 1.0:
                rows.append({"GEOID": f"G1500_{ix}_{iy}", "grid_id": f"G1500_{ix}_{iy}",
                             "grid_col": ix, "grid_row": iy, "square_area_m2": step**2,
                             "city_land_area_m2": overlap.area, "geometry": square})
    return rows


def area_weighted(values, areas):
    values, areas = np.asarray(values, float), np.asarray(areas, float)
    valid = np.isfinite(values) & (areas > 0)
    covered = float(areas[valid].sum())
    total = float(areas.sum())
    return (float(np.dot(values[valid], areas[valid]) / covered) if covered else np.nan,
            covered / total if total else 0.0)


def prepare(cfg):
    folder = path("data/processed/grid1500/units")
    target = folder / "units.parquet"
    key = fingerprint({k: cfg[k] for k in ["acs_year", "crs", "study_grid_m", "source_counties"]})
    meta = folder / "definition.json"
    if target.exists() and meta.exists():
        import json
        if json.loads(meta.read_text(encoding="utf-8"))["static_config_key"] == key:
            return gpd.read_parquet(target)
    places = gpd.read_file(path("data/raw/census/cities_2024.geojson")).to_crs(cfg["crs"])
    water_parts = []
    for county in cfg["source_counties"]:
        name = f"tl_2024_06{county}_areawater.zip"
        water_file = download(f"https://www2.census.gov/geo/tiger/TIGER2024/AREAWATER/{name}",
                              path(f"data/raw/census/{name}"))
        water_parts.append(gpd.read_file(water_file).to_crs(cfg["crs"]))
    water_union = shapely.union_all(shapely.make_valid(pd.concat(water_parts).geometry.array))
    city_land = shapely.union_all(places.geometry.array).difference(water_union)
    units = gpd.GeoDataFrame(square_units(city_land, cfg["study_grid_m"]), crs=cfg["crs"])
    bbox = units.to_crs(4326).total_bounds
    where = "STATE='06' AND COUNTY IN (" + ",".join(f"'{c}'" for c in cfg["source_counties"]) + ")"
    blocks = arcgis(TIGER + "/10", path("data/raw/census/grid1500_source_block_groups.geojson"),
                    where=where, bbox=bbox).to_crs(cfg["crs"])
    blocks["geometry"] = shapely.make_valid(blocks.geometry.array)
    blocks["land_geometry"] = gpd.GeoSeries(shapely.difference(blocks.geometry.array, water_union),
                                            index=blocks.index, crs=cfg["crs"])
    blocks["land_area_m2"] = blocks.land_geometry.area
    blocks = blocks.loc[blocks.land_area_m2 > 0].copy()
    for table, label in [("B01003", "population"), ("B19013", "income")]:
        acs = acs_table(table, cfg).set_index("GEOID")
        for suffix, kind in [("E001", "estimate"), ("M001", "moe")]:
            raw = blocks.GEOID.map(acs[f"{table}_{suffix}"])
            values = pd.to_numeric(raw, errors="coerce")
            blocks[f"{label}_{kind}"] = values.where(values >= 0)
            blocks[f"{label}_{kind}_raw"] = raw
    blocks["population_density_km2"] = blocks.population_estimate / blocks.land_area_m2 * 1e6
    blocks.to_parquet(folder / "census_sources.parquet", index=False)
    block_land = blocks.set_geometry("land_geometry")
    all_weights, result = [], []
    for _, unit in units.iterrows():
        indices = block_land.sindex.query(unit.geometry, predicate="intersects")
        selected = blocks.iloc[indices].copy()
        intersections = shapely.intersection(selected.land_geometry.array, unit.geometry)
        areas = shapely.area(intersections)
        keep = areas > 1e-8
        selected, intersections, areas = selected.loc[keep], intersections[keep], areas[keep]
        land = shapely.union_all(intersections)
        if land.area <= 0:
            raise RuntimeError(f"No Census land coverage for {unit.GEOID}")
        density, pop_coverage = area_weighted(selected.population_density_km2, areas)
        income, income_coverage = area_weighted(selected.income_estimate, areas)
        # Missing population cannot silently become zero through normalization.
        if pop_coverage < 1 - 1e-8:
            density = np.nan
        population = density * land.area / 1e6
        city_overlaps = {str(c.BASENAME): land.intersection(c.geometry).area for _, c in places.iterrows()}
        record = unit.to_dict()
        record.update(land_geometry=land, land_area_m2=land.area,
                      cities=";".join(k for k, v in city_overlaps.items() if v > 1),
                      population_density_km2=density, population_estimate=population,
                      income_estimate=income, population_coverage=pop_coverage,
                      income_coverage=income_coverage, population_missing=not np.isfinite(density),
                      income_missing=not np.isfinite(income), acs_year=cfg["acs_year"],
                      income_definition="Land-area-weighted ACS block-group median household income proxy",
                      city_fraction_total=sum(city_overlaps.values()) / land.area,
                      partial_city_overlap=sum(city_overlaps.values()) / land.area < .999,
                      source_block_group_count=len(selected))
        result.append(record)
        for j, (_, source) in enumerate(selected.iterrows()):
            all_weights.append({"grid_id": unit.GEOID, "source_geoid": source.GEOID,
                                "intersection_land_m2": float(areas[j]),
                                "source_land_area_m2": source.land_area_m2,
                                "area_weight": float(areas[j] / areas.sum()),
                                "population_fraction": float(areas[j] / source.land_area_m2),
                                "source_density_km2": source.population_density_km2,
                                "source_population": source.population_estimate,
                                "source_income": source.income_estimate,
                                "source_population_moe": source.population_moe,
                                "source_income_moe": source.income_moe})
    out = gpd.GeoDataFrame(result, geometry="geometry", crs=cfg["crs"])
    out["land_geometry"] = gpd.GeoSeries(out.land_geometry, index=out.index, crs=cfg["crs"])
    out.to_parquet(target, index=False)
    out.drop(columns=["geometry", "land_geometry"]).to_csv(folder / "static_attributes.csv", index=False)
    out[["grid_id", "geometry"]].to_crs(4326).to_file(folder / "study_grid.geojson", driver="GeoJSON")
    pd.DataFrame(all_weights).to_parquet(folder / "census_area_weights.parquet", index=False)
    atomic_json(meta, {"static_config_key": key, "unit": "Full 1500 x 1500 m UTM squares",
                       "lattice_origin": [0, 0], "selection": "City land overlap > 1 m2",
                       "boundary_policy": "Full squares retained; population includes all covered Census land",
                       "density_formula": "sum(source_density * intersection_land_area) / sum(intersection_land_area)",
                       "income": "Area-weighted median-income proxy, not a pooled household median",
                       "unit_count": len(out)})
    log(f"Prepared {len(out)} full 1500 m study squares")
    return out
