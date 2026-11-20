"""Building footprints on the 30 m fire grid, without any footprint threshold.

    python fetch_buildings.py --grid COMMON/grid.json --out DIR [--release 2026-10-21.0]

Downloads the Overture Maps buildings of the grid's bounding box once (public S3, anonymous) into
DIR/overture_buildings.parquet and writes DIR/building_cells.npz with, for every grid cell,

    foot_area     m2 of the cell covered by footprints
    count         number of buildings that overlap the cell
    area_sum      sum of the whole plan areas of those buildings, m2
    sep_min       smallest distance from one of those buildings to its nearest other building, m (999 if none in 100 m)
    centroids     number of building centroids inside the cell

The preparation of the fire inputs (`build_urban_inputs.py`) decides which cells count as building cells.
Needs duckdb, shapely 2, pyproj, numpy (the ELMFIRE python environment has them). Input preparation only.
"""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

import duckdb
import numpy as np
from pyproj import Transformer
import shapely
from shapely import STRtree

CELL = 30.0


def download(release, bbox, target):
    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs; SET s3_region='us-west-2';")
    xmin, ymin, xmax, ymax = bbox
    url = f"s3://overturemaps-us-west-2/release/{release}/theme=buildings/type=building/*"
    con.execute(
        f"COPY (SELECT id, geometry, height, num_floors, subtype, class FROM read_parquet('{url}', hive_partitioning=1) "
        f"WHERE bbox.xmin <= {xmax} AND bbox.xmax >= {xmin} AND bbox.ymin <= {ymax} AND bbox.ymax >= {ymin}) "
        f"TO '{target}' (FORMAT PARQUET)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--release", default="2026-10-21.0")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    grid = json.loads(args.grid.read_text())
    gt, nx, ny = grid["geotransform"], grid["nx"], grid["ny"]
    x0, y_top = gt[0], gt[3]
    x1, y_bottom = x0 + nx * CELL, y_top - ny * CELL

    to_ll = Transformer.from_crs(26910, 4326, always_xy=True)
    corners = [to_ll.transform(x, y) for x in (x0, x1) for y in (y_bottom, y_top)]
    bbox = (min(c[0] for c in corners), min(c[1] for c in corners), max(c[0] for c in corners), max(c[1] for c in corners))
    raw = args.out / "overture_buildings.parquet"
    if not raw.is_file():
        download(args.release, bbox, raw)
    rows = duckdb.connect().execute(f"SELECT geometry FROM read_parquet('{raw}')").fetchall()
    geoms = shapely.from_wkb(np.array([bytes(r[0]) for r in rows], dtype=object))
    downloaded = len(geoms)
    to_utm = Transformer.from_crs(4326, 26910, always_xy=True)
    geoms = shapely.transform(geoms, lambda c: np.column_stack(to_utm.transform(c[:, 0], c[:, 1])))
    geoms = shapely.make_valid(geoms[~shapely.is_empty(geoms)])
    geoms = geoms[shapely.intersects(geoms, shapely.box(x0, y_bottom, x1, y_top))]
    area = shapely.area(geoms)
    geoms, area = geoms[area >= 4.0], area[area >= 4.0]      # drop slivers and sheds under 4 m2
    n = len(geoms)

    query, nearest = STRtree(geoms).query_nearest(geoms, max_distance=100.0, exclusive=True, all_matches=False)
    separation = np.full(n, 999.0)
    np.minimum.at(separation, query, shapely.distance(geoms[query], geoms[nearest]))

    bounds = shapely.bounds(geoms)
    ix0 = np.clip(np.floor((bounds[:, 0] - x0) / CELL).astype(int), 0, nx - 1)
    ix1 = np.clip(np.floor((bounds[:, 2] - x0) / CELL).astype(int), 0, nx - 1)
    iy0 = np.clip(np.floor((y_top - bounds[:, 3]) / CELL).astype(int), 0, ny - 1)
    iy1 = np.clip(np.floor((y_top - bounds[:, 1]) / CELL).astype(int), 0, ny - 1)
    width, pairs = ix1 - ix0 + 1, (ix1 - ix0 + 1) * (iy1 - iy0 + 1)
    building = np.repeat(np.arange(n), pairs)
    offset = np.arange(pairs.sum()) - np.repeat(np.cumsum(pairs) - pairs, pairs)
    col = ix0[building] + offset % width[building]
    row = iy0[building] + offset // width[building]
    boxes = shapely.box(x0 + col * CELL, y_top - (row + 1) * CELL, x0 + (col + 1) * CELL, y_top - row * CELL)
    overlap = shapely.area(shapely.intersection(geoms[building], boxes))
    hit = overlap > 0
    building, flat, overlap = building[hit], (row * nx + col)[hit], overlap[hit]

    size = nx * ny
    foot_area = np.bincount(flat, weights=overlap, minlength=size)
    count = np.bincount(flat, minlength=size)
    area_sum = np.bincount(flat, weights=area[building], minlength=size)
    sep_min = np.full(size, 999.0)
    np.minimum.at(sep_min, flat, separation[building])
    centre = shapely.get_coordinates(shapely.centroid(geoms))
    c_col = np.floor((centre[:, 0] - x0) / CELL).astype(int)
    c_row = np.floor((y_top - centre[:, 1]) / CELL).astype(int)
    inside = (c_col >= 0) & (c_col < nx) & (c_row >= 0) & (c_row < ny)
    centroids = np.bincount((c_row * nx + c_col)[inside], minlength=size)

    shape = (ny, nx)
    np.savez_compressed(args.out / "building_cells.npz", foot_area=foot_area.reshape(shape).astype(np.float32),
                        count=count.reshape(shape).astype(np.int16), area_sum=area_sum.reshape(shape).astype(np.float32),
                        sep_min=sep_min.reshape(shape).astype(np.float32), centroids=centroids.reshape(shape).astype(np.int16))
    fraction = np.clip(foot_area / (CELL * CELL), 0, 1)
    receipt = {
        "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "source": f"Overture Maps buildings, release {args.release}",
        "footprints_downloaded": int(downloaded), "buildings_in_grid": int(n),
        "total_plan_area_km2": float(area.sum() / 1e6), "rasterized_footprint_km2": float(foot_area.sum() / 1e6),
        "cells_with_any_footprint": int((fraction > 0).sum()),
        "cells_footprint_fraction_at_least_0.10": int((fraction >= 0.10).sum()),
        "cells_footprint_fraction_below_0.10": int(((fraction > 0) & (fraction < 0.10)).sum()),
        "centroids_in_cells_below_0.10": int(centroids[((fraction > 0) & (fraction < 0.10))].sum()),
        "centroids_in_grid": int(centroids.sum()),
    }
    (args.out / "building_cells_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps(receipt, indent=1))


if __name__ == "__main__":
    main()
