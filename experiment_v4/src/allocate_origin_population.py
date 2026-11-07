"""Allocate native EPA pixels to the nearest origin within each square."""
import argparse
import csv
import json
import subprocess
from collections import defaultdict, deque
from pathlib import Path
from tempfile import TemporaryDirectory

import geopandas as gpd
import numpy as np
import shapely
from pyproj import Transformer
from shapely.ops import transform

from src.line_b import load_v2_square


def reachable_nodes(edges, exits):
    reverse = defaultdict(list)
    for edge in edges.itertuples(index=False):
        reverse[edge.v].append(edge.u)
    seen = {a["u"] for e in exits for a in e["approaches"]}
    queue = deque(seen)
    while queue:
        for node in reverse[queue.popleft()]:
            if node not in seen:
                seen.add(node)
                queue.append(node)
    return seen


def read_population(path, gdal_bin, temp):
    meta = json.loads(subprocess.check_output([gdal_bin / "gdalinfo", "-json", path]))
    raw = temp / "population.bin"
    subprocess.run([gdal_bin / "gdal_translate", "-q", "-of", "ENVI", "-ot", "Float32",
                    path, raw], check=True)
    width, height = meta["size"]
    values = np.fromfile(raw, dtype="<f4").reshape(height, width)
    nodata = meta["bands"][0].get("noDataValue")
    if nodata is not None:
        values[values == nodata] = np.nan
    if np.any(values[np.isfinite(values)] < 0):
        raise ValueError("Unexpected negative population")
    return values, meta


def allocate(square, groups, values, meta, project):
    native = transform(project, square)
    x, dx, rx, y, ry, dy = meta["geoTransform"]
    if (dx, rx, ry, dy) != (30, 0, 0, -30):
        raise ValueError("Expected native north-up 30 m raster")
    xmin, ymin, xmax, ymax = native.bounds
    r0, r1 = int(np.floor((y-ymax)/30)), int(np.ceil((y-ymin)/30))
    c0, c1 = int(np.floor((xmin-x)/30)), int(np.ceil((xmax-x)/30))
    if not (0 <= r0 < r1 <= values.shape[0] and 0 <= c0 < c1 <= values.shape[1]):
        raise ValueError("Raster does not cover study square")
    rows, cols = np.mgrid[r0:r1, c0:c1]
    left, top = x+30*cols.ravel(), y-30*rows.ravel()
    pixels = shapely.box(left, top-30, left+30, top)
    pop = values[r0:r1,c0:c1].ravel()
    valid = np.isfinite(pop)
    square_areas = shapely.area(shapely.intersection(pixels,native))
    total = np.dot(square_areas[valid]/900,pop[valid])
    nodata_area = square_areas[~valid].sum()
    if not groups:
        return [], float(total), float(nodata_area)
    if len(groups) == 1:
        cells = [square]
    else:
        sites = shapely.MultiPoint(list(groups))
        regions = shapely.get_parts(shapely.voronoi_polygons(sites, extend_to=square))
        tree = shapely.STRtree(regions)
        cells = [regions[tree.query(point, predicate="within").item()] for point in sites.geoms]
    selected = valid & (pop > 0) & (square_areas > 0)
    pixels, pop = pixels[selected], pop[selected]
    tree = shapely.STRtree(pixels)
    weights = []
    for cell in cells:
        polygon = transform(project, cell.intersection(square))
        idx = tree.query(polygon,predicate="intersects")
        area = shapely.area(shapely.intersection(pixels[idx],polygon))
        weights.append(float(np.dot(area/900,pop[idx])))
    return weights, float(total), float(nodata_area)


def write_csv(path, records):
    with path.open("w",newline="",encoding="utf-8") as f:
        writer = csv.DictWriter(f,fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def main():
    root = Path(__file__).resolve().parents[1] / "data"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gateways", type=Path, required=True)
    parser.add_argument("--gdal-bin", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    road = root / "roads/osm_drive_5km.gpkg"
    nodes = gpd.read_file(road,layer="nodes").to_crs(26910)
    edges = gpd.read_file(road,layer="edges",columns=["u","v"],ignore_geometry=True)
    with (root/"fires/scenarios_120min.csv").open() as f:
        main_grids = {row["grid_id"] for row in csv.DictReader(f)}
    gateways = {r["grid_id"]:r["exits"] for r in json.loads(args.gateways.read_text())}
    assigned = set()
    node_rows, grid_rows = [], []
    with TemporaryDirectory(dir=root.parent/"temp") as temp:
        values, meta = read_population(root/"population/berkeley_oakland_population_2020.tif",
                                       args.gdal_bin,Path(temp))
        project = Transformer.from_crs(26910,meta["coordinateSystem"]["wkt"],always_xy=True).transform
        for grid_id in sorted(main_grids):
            square = load_v2_square(root/"squares"/f"{grid_id}.js")
            groups = defaultdict(list)
            for i in nodes.sindex.query(square,predicate="covers"):
                n = nodes.iloc[i]
                if n.osmid not in assigned:
                    groups[(n.geometry.x,n.geometry.y)].append(int(n.osmid))
                    assigned.add(n.osmid)
            weights,total,nodata_area = allocate(square,groups,values,meta,project)
            reachable = reachable_nodes(edges,gateways[grid_id])
            unserved = 0.0
            for ids,pop in zip(groups.values(),weights):
                for node_id in sorted(ids):
                    share = pop/len(ids)
                    can_exit = node_id in reachable
                    node_rows.append(dict(grid_id=grid_id,node_id=node_id,population=share,
                                          baseline_can_exit=can_exit))
                    if not can_exit:
                        unserved += share
            error = sum(weights)-total
            if groups and abs(error) > max(0.02,total*1e-5):
                raise ValueError(f"{grid_id}: population mismatch {error}")
            grid_rows.append(dict(grid_id=grid_id,origin_count=sum(map(len,groups.values())),
                                  raster_population=total,assigned_population=sum(weights),
                                  allocation_error=error,nodata_area_m2=nodata_area,
                                  baseline_unserved_population=unserved))
    args.out.mkdir(parents=True,exist_ok=True)
    write_csv(args.out/"node_population.csv",node_rows)
    write_csv(args.out/"grid_population_audit.csv",grid_rows)
    print(len(grid_rows), len(node_rows), sum(r["assigned_population"] for r in grid_rows),
          max(abs(r["allocation_error"]) for r in grid_rows),
          sum(r["nodata_area_m2"] for r in grid_rows),
          sum(r["baseline_unserved_population"] for r in grid_rows))


if __name__ == "__main__":
    main()

