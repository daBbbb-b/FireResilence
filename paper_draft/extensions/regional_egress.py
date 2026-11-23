"""V4 indicators of every square under fires that started anywhere (regional evaluation).

V4 evaluates a fire only on the roads of the square it started in, although ELMFIRE spreads it over the whole
study area. This script evaluates each fire on every square whose roads it reaches within the horizon, with the
same strict-local networks, exits, 60 m contact rule and indicators as V4 (extended_egress.local_network and
fire_rows). It is used for two fire sets:

- the V4 fires themselves (ignitions inside each square), to measure spill-over into neighbouring squares;
- regional fires (city-stratified ignitions anywhere in Berkeley and Oakland, build_regional_manifest.py).

    python regional_egress.py --arrivals FIRES_DIR [--pattern 'LA_*_W.npz'] --horizon 120 --workers 32 --out OUT

Pass 1 loads every fire once and lists the squares whose road contact cells it reaches within the horizon.
Pass 2 evaluates, square by square, only those fires. A square a fire does not reach keeps its no-fire values;
they are written once per square to OUT/no_fire.csv. Output: OUT/hits.csv (fire, square) and OUT/<square>.csv
(one row per fire and snapshot), columns as extended_egress.COLUMNS plus fire, unit, rank, wind.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import re
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extended_egress import COLUMNS, REPO, load_context, local_network, fire_rows  # noqa: E402

NAME = re.compile(r"^(?P<unit>.+)_r(?P<rank>\d+)_(?P<wind>diablo_extreme|diablo|onshore)_W$")
NETS, ARGS = {}, None


def reached(path):
    with np.load(path) as fire:
        flat = fire["arrival_min"].ravel()
    return path.stem, [g for g, net in NETS.items() if (flat[net["pixels"]] <= ARGS.horizon).any()]


def evaluate(task):
    grid, paths = task
    net, snapshots = NETS[grid], range(0, ARGS.horizon + 1, ARGS.step)
    rows = [["fire", "unit", "rank", "wind", *COLUMNS]]
    for path in paths:
        m = NAME.match(path.stem)
        with np.load(path) as fire:
            flat = fire["arrival_min"].ravel()
        rows.extend([path.stem, m["unit"], int(m["rank"]), m["wind"], *row]
                    for row in fire_rows(net, flat, ARGS.horizon, snapshots))
    with (ARGS.out / f"{grid}.csv").open("w", newline="") as f:
        csv.writer(f).writerows(rows)
    return grid, len(paths)


def main():
    global ARGS
    p = argparse.ArgumentParser(description=__doc__)
    v4 = REPO / "experiment_v4"
    p.add_argument("--data", type=Path, default=v4 / "data")
    p.add_argument("--gateways", type=Path, default=v4 / "output/square_boundary_gateways/gateways.json")
    p.add_argument("--population", type=Path, default=v4 / "output/square_origin_population/node_population.csv")
    p.add_argument("--arrivals", type=Path, required=True)
    p.add_argument("--pattern", default="*_W.npz")
    p.add_argument("--winds", default="diablo,onshore")
    p.add_argument("--horizon", type=int, default=120)
    p.add_argument("--step", type=int, default=10)
    p.add_argument("--max-rank", type=int, default=10 ** 9, help="only fires with ignition rank up to this")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--out", type=Path, required=True)
    ARGS = p.parse_args()
    ARGS.out.mkdir(parents=True, exist_ok=True)
    winds = set(ARGS.winds.split(","))
    fires = sorted(f for f in ARGS.arrivals.glob(ARGS.pattern) if NAME.match(f.stem)
                   and NAME.match(f.stem)["wind"] in winds and int(NAME.match(f.stem)["rank"]) <= ARGS.max_rank)
    ctx = load_context(ARGS.data, ARGS.gateways, ARGS.population)
    for grid in sorted(ctx["populations"]):
        NETS[grid] = local_network(ctx, grid)
    print(f"[OK] {len(NETS)} square networks, {len(fires)} fires", flush=True)

    # forked workers share NETS
    snapshots = range(0, ARGS.horizon + 1, ARGS.step)
    with np.load(fires[0]) as fire:
        unburned = np.full(fire["arrival_min"].size, np.inf)
    with (ARGS.out / "no_fire.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["grid_id", *COLUMNS])
        for grid, net in NETS.items():
            w.writerows([grid, *row] for row in fire_rows(net, unburned, ARGS.horizon, snapshots))

    with ProcessPoolExecutor(ARGS.workers) as pool:
        hits = list(pool.map(reached, fires, chunksize=16))
    with (ARGS.out / "hits.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["fire", "unit", "rank", "wind", "grid_id"])
        for stem, grids in hits:
            m = NAME.match(stem)
            w.writerows([stem, m["unit"], int(m["rank"]), m["wind"], g] for g in grids)
    by_square = {g: [] for g in NETS}
    for (stem, grids), path in zip(hits, fires):
        for g in grids:
            by_square[g].append(path)
    print(f"[OK] pass 1: {sum(map(len, by_square.values()))} fire-square pairs", flush=True)
    tasks = sorted(((g, v) for g, v in by_square.items() if v), key=lambda t: -len(t[1]))
    with ProcessPoolExecutor(ARGS.workers) as pool:
        for grid, n in pool.map(evaluate, tasks):
            print(f"{grid}: {n} fires", flush=True)
    print("[OK] finished", flush=True)


if __name__ == "__main__":
    main()
