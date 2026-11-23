"""Where fires start: a density of recorded ignitions over the candidate ignition cells, and its use as weights.

    python ignition_density.py --fpafod FPA_FOD_20260615.gpkg --candidates paper_draft/inputs/regional/ignition_manifest.json \
        --grid WORK/common/grid.json --koak OUT/events/koak_hourly.csv --out OUT/ignitions [--per-city 1024]

Ignitions: the Fire Program Analysis fire-occurrence database (Short 2026, FPA_FOD_20260615, 1992-2024, points of
origin of wildland fires reported by federal, state and local agencies). Candidate cells: every traversable fuel
cell within 1 km of Berkeley or Oakland, the cells from which the regional fires were started (2,048 per city, a
uniform random permutation per city).

Density: a Gaussian kernel (sigma --bandwidth m) over the recorded points of origin, mixed with a uniform density
(--floor) so that no candidate cell gets zero weight, normalised over the candidates of both cities together.
Writes
  weights_regional.csv  importance weight of each regional fire ignition (unit, rank, row, col, weight), so that a
                        weighted mean over the fires of one wind equals the mean over ignitions drawn from the density;
  manifest_events.json  --per-city new ignitions per city drawn from the density (run_fires.py format, units
                        LH_Berkeley and LH_Oakland), with the probability mass of each city. The cells are drawn
                        without replacement, which takes the densest cells less often than the density says (Berkeley:
                        1,024 of 7,856 cells). Each ignition carries "weight" = p / pi, its density over its inclusion
                        probability (Rosen's approximation pi = 1 - exp(-p t), sum pi = n), which annual_burn.py
                        uses as a Hajek weight;
  ignitions_in_domain.csv  the recorded points inside the candidate area, with the KOAK Diablo flag of their hour;
  summary.json          counts per year and the share that started in Diablo hours.
"""
import argparse
import json
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.ndimage import gaussian_filter, binary_dilation
from scipy.optimize import brentq

NX_STORED = 1085


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fpafod", type=Path, required=True)
    p.add_argument("--candidates", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--koak", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--bandwidth", type=float, default=500.0)
    p.add_argument("--floor", type=float, default=0.2, help="share of the density that is uniform over the candidates")
    p.add_argument("--per-city", type=int, default=1024)
    p.add_argument("--regional-per-city", type=int, default=2048)
    p.add_argument("--seed", type=int, default=20261120)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    grid = json.loads(args.grid.read_text())
    x0, dx, _, y0, _, dy = grid["geotransform"]
    nx, ny = grid["nx"], grid["ny"]
    assert nx == NX_STORED
    source = json.loads(args.candidates.read_text())
    cities = ("Berkeley", "Oakland")
    cand = {c: np.asarray(source["candidate_row_major_flat_indices"][c], dtype=np.int64) for c in cities}

    to_ll = Transformer.from_crs(26910, 4326, always_xy=True)
    lon, lat = to_ll.transform([x0, x0 + dx * nx], [y0 + dy * ny, y0])
    con = sqlite3.connect(args.fpafod)
    fires = pd.read_sql(f"select FOD_ID, FIRE_YEAR, DISCOVERY_DATE, DISCOVERY_TIME, FIRE_SIZE, NWCG_GENERAL_CAUSE, "
                        f"LATITUDE, LONGITUDE, SOURCE_SYSTEM_TYPE, SOURCE_REPORTING_UNIT_NAME from Fires "
                        f"where LATITUDE between {min(lat)} and {max(lat)} and LONGITUDE between {min(lon)} and {max(lon)}", con)
    to_utm = Transformer.from_crs(4326, 26910, always_xy=True)
    fx, fy = to_utm.transform(fires.LONGITUDE.values, fires.LATITUDE.values)
    fires["row"] = np.floor((fy - y0) / dy).astype(int)
    fires["col"] = np.floor((fx - x0) / dx).astype(int)
    fires = fires[(fires.row >= 0) & (fires.row < ny) & (fires.col >= 0) & (fires.col < nx)].copy()

    domain = np.zeros(ny * nx, bool)
    city_of = np.full(ny * nx, -1, np.int8)
    for k, c in enumerate(cities):
        domain[cand[c]] = True
        city_of[cand[c]] = k
    domain2 = domain.reshape(ny, nx)
    near = binary_dilation(domain2, iterations=3)            # points of origin within 90 m of a candidate cell
    fires["in_domain"] = near[fires.row, fires.col]
    counts = np.zeros((ny, nx))
    np.add.at(counts, (fires.row.values, fires.col.values), 1.0)
    kde = gaussian_filter(counts, args.bandwidth / dx, mode="constant").ravel()
    flat = np.flatnonzero(domain)
    kde_c = kde[flat] / kde[flat].sum()
    density = np.zeros(ny * nx)
    density[flat] = (1 - args.floor) * kde_c + args.floor / len(flat)

    mass = {c: float(density[cand[c]].sum()) for c in cities}
    children = np.random.SeedSequence(source["entropy"]).spawn(4)
    rows = []
    for c, child in zip(cities, children[:2]):
        order = np.random.Generator(np.random.PCG64(child)).permutation(cand[c])[:args.regional_per_city]
        proposal = 0.5 / len(cand[c])           # half of the regional fires per city, uniform over its candidates
        for rank, f in enumerate(order.tolist(), start=1):
            rows.append({"unit": f"LA_{c}", "rank": rank, "row": f // nx, "col": f % nx,
                         "weight": density[f] / proposal})
    w = pd.DataFrame(rows)
    w.to_csv(args.out / "weights_regional.csv", index=False)

    rng = np.random.default_rng(args.seed)
    manifest = {"ignitions": {}, "city_mass": mass, "bandwidth_m": args.bandwidth, "floor": args.floor}
    for c in cities:
        pr = density[cand[c]] / mass[c]
        pick = rng.choice(cand[c], size=args.per_city, replace=False, p=pr)
        t = brentq(lambda t: (1 - np.exp(-pr * t)).sum() - args.per_city, 1e-9, 1e12)
        weight = dict(zip(cand[c].tolist(), (pr / (1 - np.exp(-pr * t))).tolist()))
        manifest["ignitions"][f"LH_{c}"] = [{"rank": r, "row": int(f) // nx, "col": int(f) % nx, "flat_cell_index": int(f),
                                              "weight": weight[int(f)]}
                                             for r, f in enumerate(pick.tolist(), start=1)]
    (args.out / "manifest_events.json").write_text(json.dumps(manifest))
    with (args.out / "units_events.csv").open("w") as f:
        f.write("grid_id\nLH_Berkeley\nLH_Oakland\n")

    koak = pd.read_csv(args.koak, usecols=["time_utc", "diablo"], parse_dates=["time_utc"]).set_index("time_utc").diablo
    inside = fires[fires.in_domain].copy()
    raw = inside.DISCOVERY_TIME.astype("string").str.strip().str.replace(r"\.0$", "", regex=True)
    valid = raw.str.fullmatch(r"\d{1,4}").fillna(False)
    t = raw.where(valid).str.zfill(4)
    hh, mm = pd.to_numeric(t.str[:2], errors="coerce"), pd.to_numeric(t.str[2:], errors="coerce")
    valid &= (hh < 24) & (mm < 60)
    local = pd.to_datetime(inside.DISCOVERY_DATE.str[:10]) + pd.to_timedelta(hh.where(valid), unit="h") \
        + pd.to_timedelta(mm.where(valid), unit="min")                      # missing time stays NaT
    inside["time_utc"] = local.dt.tz_localize("America/Los_Angeles", ambiguous="NaT", nonexistent="NaT") \
        .dt.tz_convert("UTC").dt.tz_localize(None).dt.round("h")
    inside["has_time"] = valid.astype(bool)
    inside["diablo_hour"] = inside.time_utc.map(koak).fillna(False).astype(bool)
    noon = (pd.to_datetime(inside.DISCOVERY_DATE.str[:10]) + pd.Timedelta(hours=12)).dt.tz_localize(
        "America/Los_Angeles").dt.tz_convert("UTC").dt.tz_localize(None)             # day of a fire without a time
    inside["diablo_day"] = inside.time_utc.fillna(noon).dt.floor("D").map(koak.groupby(koak.index.floor("D")).any()).fillna(False).astype(bool)
    inside.drop(columns=["row", "col"]).to_csv(args.out / "ignitions_in_domain.csv", index=False)
    per_year = inside.groupby("FIRE_YEAR").size()
    summary = {"points_in_grid": int(len(fires)), "points_in_domain": int(len(inside)),
               "per_year": {int(k): int(v) for k, v in per_year.items()},
               "with_time": int(inside.has_time.sum()), "in_diablo_hour": int(inside.diablo_hour.sum()),
               "on_diablo_day": int(inside.diablo_day.sum()),
               "size_acres_quantiles": {q: float(inside.FIRE_SIZE.quantile(q)) for q in (0.5, 0.9, 0.99)},
               "largest": inside.nlargest(8, "FIRE_SIZE")[["FIRE_YEAR", "FIRE_SIZE", "NWCG_GENERAL_CAUSE"]].values.tolist(),
               "city_mass": mass, "candidate_cells": {c: int(len(cand[c])) for c in cities},
               "weight_range_regional": [float(w.weight.min()), float(w.weight.max())]}
    (args.out / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
    print(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    main()
