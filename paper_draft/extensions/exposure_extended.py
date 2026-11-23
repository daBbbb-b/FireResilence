"""Residents inside the burned footprint at several horizons.

Same computation as the exposure block of experiment_v4/src/build_square_profiles.py (EPA 30 m population
pixels intersected with burned 30 m fire cells inside the square), with the horizon, wind set and fire folder as
arguments. At 120 minutes with the V4 fires it reproduces square_profile/exposed_population_by_fire.csv.

    python paper_draft/extensions/exposure_extended.py --draws OUT/ignition_draws.csv --horizons 120,180,240 \
        --gdal-bin GDAL_BIN_DIR --out exposure.csv
"""
import argparse
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import shapely
from pyproj import Transformer

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "experiment_v4"))
from src.allocate_origin_population import read_population  # noqa: E402
from src.line_b import load_v2_square  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=REPO / "experiment_v4/data")
    p.add_argument("--arrivals", type=Path)
    p.add_argument("--suffix", default="W")
    p.add_argument("--winds", default="diablo,onshore")
    p.add_argument("--draws", type=Path, required=True)
    p.add_argument("--horizons", default="120")
    p.add_argument("--gdal-bin", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    root = args.data
    arrivals = args.arrivals or root / "fires/arrivals"
    winds = args.winds.split(",")
    horizons = [int(h) for h in args.horizons.split(",")]
    draws = pd.read_csv(args.draws)
    grid = json.loads((root / "fires/grid.json").read_text())
    fx, step, _, fy, _, _ = grid["geotransform"]
    records = []
    with TemporaryDirectory(dir=args.out.parent) as tmp:
        values, meta = read_population(root / "population/berkeley_oakland_population_2020.tif", args.gdal_bin, Path(tmp))
    project = Transformer.from_crs(26910, meta["coordinateSystem"]["wkt"], always_xy=True)
    px, dx, _, py, _, dy = meta["geoTransform"]
    for gid in sorted(draws.grid_id.unique()):
        square = load_v2_square(root / "squares" / f"{gid}.js")
        a, b, c, d = square.bounds
        r0, r1 = max(0, int(np.floor((fy - d) / step))), min(grid["ny"], int(np.ceil((fy - b) / step)))
        c0, c1 = max(0, int(np.floor((a - fx) / step))), min(grid["nx"], int(np.ceil((c - fx) / step)))
        rr, cc = np.mgrid[r0:r1, c0:c1]
        left, top = fx + cc.ravel() * step, fy - rr.ravel() * step
        cells = shapely.intersection(shapely.box(left, top - step, left + step, top), square)
        areas = shapely.area(cells)
        native = shapely.transform(cells, project.transform, interleaved=False)
        a, b, c, d = shapely.total_bounds(native)
        ir0, ir1 = int(np.floor((d - py) / dy)), int(np.ceil((b - py) / dy))
        ic0, ic1 = int(np.floor((a - px) / dx)), int(np.ceil((c - px) / dx))
        ir, ic = np.mgrid[ir0:ir1, ic0:ic1]
        pl, pt = px + ic.ravel() * dx, py + ir.ravel() * dy
        pixels = shapely.box(pl, pt + dy, pl + dx, pt)
        population = values[ir, ic].ravel()
        good = np.isfinite(population) & (population > 0)
        pixels, population = pixels[good], population[good]
        i, j = shapely.STRtree(pixels).query(native, predicate="intersects")
        overlap = shapely.area(shapely.intersection(native[i], pixels[j]))
        weights = np.bincount(i, weights=overlap * population[j] / abs(dx * dy), minlength=len(cells))
        cache = {}
        for draw in draws.loc[draws.grid_id == gid].itertuples():
            for wind in winds:
                key = (draw.source_ignition_rank, wind)
                if key not in cache:
                    with np.load(arrivals / f"{gid}_r{key[0]:02d}_{wind}_{args.suffix}.npz") as fire:
                        z = fire["arrival_min"][r0:r1, c0:c1].ravel()
                    cache[key] = [(weights[(z >= 0) & (z <= h)].sum(), areas[(z >= 0) & (z <= h)].sum()) for h in horizons]
                for h, (people, area) in zip(horizons, cache[key]):
                    records.append((gid, draw.ignition_rank, draw.source_ignition_rank, wind, h, people, area))
        print(gid, flush=True)
    table = pd.DataFrame(records, columns=["grid_id", "ignition_rank", "source_ignition_rank", "wind", "horizon",
                                           "exposed_population", "burned_area_m2"])
    table.to_csv(args.out, index=False, float_format="%.8g")
    print(f"[OK] {len(table)} rows")


if __name__ == "__main__":
    main()
