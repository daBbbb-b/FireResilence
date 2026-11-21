"""Annual burn probability of every cell: simulated fires scaled to the recorded fire history of the hills.

    python annual_burn.py --events-arrivals WORK_EVENTS/arrivals --events OUT/events/diablo_events_top.json \
        --ignitions OUT/ignitions --regional-arrivals WORK/regional240/arrivals --history east_bay_hills_fires.csv \
        --landscape WORK/common/landscape_wui.tif --buildings building_cells.npz --out OUT/annual

Two kinds of fire weather, each with fires started from the recorded-ignition density (ignition_density.py):
  Diablo   the fires of event_winds.py / run_fires.py --events: 8 historical offshore events at Oakland airport,
           evenly spaced in the severity ranking of the 57 fire-season events of 1973-2025, start hour drawn from
           the event's Diablo hours, 480 min, 1,024 ignitions per city drawn from the density without replacement.
           The event average weights the two cities by their share of the density and, within a city, each fire by
           its ignition's density over inclusion probability (Hajek weight, "weight" in manifest_events.json).
  onshore  the regional fires under the 12 mph west wind (240 min, 2,048 uniform ignitions per city), weighted by
           weights_regional.csv so that they stand for ignitions drawn from the density.
For each kind, p(cell) is the chance that one such fire reaches the cell and q the chance that it grows to at least
--large-acres. The record of the hills (east_bay_hills_fires.csv, 1923-2025) gives the yearly number of large fires
of each kind, n/years; the yearly rate of Diablo fires is r_D = n_D / years / q_D, scaling simulated ignitions to observed large-fire
frequency. For onshore fires, the rate is the smaller of n_N / years / q_N and the rate matching historical
home losses; the uncapped version is written as annual_burn_upper.npz. The annual burn probability is P = r_D p_D + r_N p_N. The Diablo rate
gives the expected number of buildings burned per year, compared with the buildings destroyed in the record (not used
in the fit): single-family homes plus the buildings that held destroyed apartments (1991: 456 units in 7 buildings).
Buildings are counted by footprint centroid (Overture, one per building).
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import re

import numpy as np
import rasterio
from scipy.stats import chi2

FBFM = 3
ACRE_CELLS = 4046.86 / 900.0


def load_fires(paths, weights, centroids):
    """Weighted burn counts over the grid, and per fire: weight, cells burned, buildings burned."""
    total = None
    stats = []
    for path, w in zip(paths, weights):
        with np.load(path) as z:
            burned = np.isfinite(z["arrival_min"])
        total = burned * np.float32(w) if total is None else total + burned * np.float32(w)
        stats.append((w, int(burned.sum()), int(centroids[burned].sum())))
    return total, stats


def accumulate(paths, weights, centroids, workers):
    chunks = [(paths[i::workers], weights[i::workers]) for i in range(workers)]
    with ProcessPoolExecutor(workers) as ex:
        parts = list(ex.map(load_fires, *zip(*chunks), [centroids] * workers))
    total = sum(p[0] for p in parts if p[0] is not None)
    stats = np.array([s for p in parts for s in p[1]], dtype=np.float64)
    order = np.concatenate([np.arange(len(paths))[i::workers] for i in range(workers)])
    return total, stats[np.argsort(order)]          # back to the order of paths


def kind_summary(prob_sum, weight_sum, stats, large_cells):
    w, cells, bldg = stats[:, 0], stats[:, 1], stats[:, 2]
    return {"p": prob_sum / weight_sum,
            "q_large": float((w * (cells >= large_cells)).sum() / w.sum()),
            "mean_buildings": float((w * bldg).sum() / w.sum()),
            "mean_cells": float((w * cells).sum() / w.sum()),
            "fires": int(len(w))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--events-arrivals", type=Path, required=True)
    p.add_argument("--events", type=Path, required=True)
    p.add_argument("--ignitions", type=Path, required=True)
    p.add_argument("--regional-arrivals", type=Path, required=True)
    p.add_argument("--history", type=Path, required=True)
    p.add_argument("--landscape", type=Path, required=True)
    p.add_argument("--buildings", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--large-acres", type=float, default=100.0)
    p.add_argument("--first-year", type=int, default=1923)
    p.add_argument("--last-year", type=int, default=2025)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with np.load(args.buildings) as b:
        centroids = b["centroids"].astype(np.float64)
    with rasterio.open(args.landscape) as ds:
        building = ds.read(FBFM + 1) == 91
        gt = np.array(ds.transform.to_gdal())
    large = args.large_acres * ACRE_CELLS

    manifest = json.loads((args.ignitions / "manifest_events.json").read_text())
    mass = manifest["city_mass"]
    hajek = {(u[3:], e["rank"]): e.get("weight", 1.0) for u, ig in manifest["ignitions"].items() for e in ig}
    events = [e["event"] for e in json.loads(args.events.read_text())]
    pattern = re.compile(r"LH_(Berkeley|Oakland)_r(\d+)_(E\d+)_W\.npz")
    files = {}
    for f in args.events_arrivals.iterdir():
        m = pattern.fullmatch(f.name)
        if m and m.group(3) in events:
            files.setdefault((m.group(3), m.group(1)), []).append((f, hajek[(m.group(1), int(m.group(2)))]))
    paths, weights = [], []
    for (event, city), fs in files.items():
        total = sum(h for _, h in fs)
        for f, h in fs:         # each event 1/len(events); each city its density share, split over its fires by the
            paths.append(f)     # Hajek weights of the ignitions (sampling without replacement, ignition_density.py)
            weights.append(mass[city] * h / total / len(events))
    d_sum, d_stats = accumulate(paths, weights, centroids, args.workers)
    diablo = kind_summary(d_sum, sum(weights), d_stats, large)
    per_event = {}
    for event in events:
        sel = [i for i, f in enumerate(paths) if f"_{event}_" in f.name]
        s = d_stats[sel]
        per_event[event] = {"fires": len(sel), "q_large": float((s[:, 0] * (s[:, 1] >= large)).sum() / s[:, 0].sum()),
                            "mean_cells": float((s[:, 0] * s[:, 1]).sum() / s[:, 0].sum()),
                            "mean_buildings": float((s[:, 0] * s[:, 2]).sum() / s[:, 0].sum())}

    wr = {(r["unit"], int(r["rank"])): float(r["weight"]) for r in csv.DictReader(open(args.ignitions / "weights_regional.csv"))}
    rpat = re.compile(r"(LA_(?:Berkeley|Oakland))_r(\d+)_onshore_W\.npz")
    rpaths, rweights = [], []
    for f in sorted(args.regional_arrivals.iterdir()):
        m = rpat.fullmatch(f.name)
        if m and (m.group(1), int(m.group(2))) in wr:
            rpaths.append(f)
            rweights.append(wr[(m.group(1), int(m.group(2)))])
    n_sum, n_stats = accumulate(rpaths, rweights, centroids, args.workers)
    onshore = kind_summary(n_sum, sum(rweights), n_stats, large)

    years = args.last_year - args.first_year + 1
    hist = list(csv.DictReader(open(args.history)))
    big = [h for h in hist if float(h["acres"]) >= args.large_acres]
    n_d = sum(h["wind"] == "Diablo" for h in big)
    n_n = len(big) - n_d
    homes = sum(int(h["homes_destroyed"]) + int(h["apartments_destroyed"]) for h in hist)
    homes_single = sum(int(h["homes_destroyed"]) for h in hist)
    buildings = sum(int(h["homes_destroyed"]) + int(h["apartment_buildings_destroyed"]) for h in hist)  # unit of the model

    def poisson_ci(n, level=0.9):
        a = 1 - level
        return (chi2.ppf(a / 2, 2 * n) / 2 if n else 0.0, chi2.ppf(1 - a / 2, 2 * n + 2) / 2)

    homes_other = sum(int(h["homes_destroyed"]) + int(h["apartment_buildings_destroyed"]) for h in hist if h["wind"] != "Diablo")
    r_d = n_d / years / diablo["q_large"]
    # Onshore rate: minimum of the large-fire rate and the historical home-loss rate (4 homes in 103 years);
    # the uncapped rate is saved separately as an upper bound.
    r_n_large = n_n / years / onshore["q_large"]
    r_n_homes = max(homes_other, 1) / years / onshore["mean_buildings"]
    r_n = min(r_n_large, r_n_homes)
    annual = r_d * diablo["p"] + r_n * onshore["p"]
    annual_upper = r_d * diablo["p"] + r_n_large * onshore["p"]
    pred_bldg = r_d * diablo["mean_buildings"] + r_n * onshore["mean_buildings"]
    lo_d, hi_d = poisson_ci(n_d)
    summary = {
        "years": years, "large_acres": args.large_acres,
        "history": {"large_diablo": n_d, "large_other": n_n, "homes_and_apartments_destroyed": homes,
                    "single_family_homes_destroyed": homes_single, "homes_destroyed_other_winds": homes_other,
                    "homes_per_year": [homes_single / years, homes / years],
                    "buildings_destroyed": buildings, "buildings_per_year": buildings / years},
        "diablo": {k: v for k, v in diablo.items() if k != "p"}, "onshore": {k: v for k, v in onshore.items() if k != "p"},
        "per_event": per_event,
        "rate_per_year": {"diablo_fires": r_d, "onshore_fires": r_n, "onshore_fires_from_large_fires": r_n_large,
                          "onshore_fires_from_homes": r_n_homes,
                          "diablo_fires_90ci": [lo_d / years / diablo["q_large"], hi_d / years / diablo["q_large"]]},
        "predicted_buildings_burned_per_year": pred_bldg,
        "predicted_buildings_burned_per_year_diablo": r_d * diablo["mean_buildings"],
        "predicted_buildings_burned_per_year_onshore_uncapped": r_n_large * onshore["mean_buildings"],
        "annual_prob_building_cells": {"mean": float(annual[building].mean()),
                                       "p50_p90_p99_max": [float(np.quantile(annual[building], q)) for q in (0.5, 0.9, 0.99, 1.0)]},
    }
    np.savez_compressed(args.out / "annual_burn_upper.npz", p_annual=annual_upper.astype(np.float32),
                        p_diablo_fire=diablo["p"].astype(np.float32), p_onshore_fire=onshore["p"].astype(np.float32),
                        building=building, building_count=centroids.astype(np.int16), geotransform=gt)
    np.savez_compressed(args.out / "annual_burn.npz", p_annual=annual.astype(np.float32),
                        p_diablo_fire=diablo["p"].astype(np.float32), p_onshore_fire=onshore["p"].astype(np.float32),
                        building=building, building_count=centroids.astype(np.int16), geotransform=gt)
    (args.out / "annual_burn.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
