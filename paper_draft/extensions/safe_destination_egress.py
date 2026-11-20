"""Egress to a safe place on the whole street network, instead of to the edge of the square.

The V4 indicators treat every square as its own network: a resident has left once a street crosses the square
boundary, even if that street leads into the fire, and nobody may detour through the next square. This script
evaluates the same fires on the whole street network (the 5 km OpenStreetMap extract of V4).

For one fire, a node is safe if it lies at least --safe-distance metres from every cell the fire reaches within
the horizon. An origin that is itself safe does not have to leave. Every other origin has to reach some safe node;
links and nodes close by the same 60 m rule and at the same times as in the V4 indicators, everywhere on the network.

For the origins of a square that have to leave, Safety, Connectivity, Reliability and Efficiency are the V4
definitions with the set of safe nodes as the only destination (functions imported from experiment_v4). The value
reported for the square is that value times the share of its origins that have to leave (share of residents for
Efficiency) plus 1 times the rest, so a square nobody has to leave keeps 1, as without fire.

    python safe_destination_egress.py --arrivals FIRES_DIR --winds diablo,onshore --horizon 120 --workers 30 --out OUT

Output as regional_egress.py: OUT/<square>.csv (one row per fire and snapshot, only for fires that make someone in
the square leave), OUT/no_fire.csv (all ones), so summarize_regional.py reduces both in the same way.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.ndimage import distance_transform_edt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extended_egress import COLUMNS, REPO, closure, load_context  # noqa: E402
from src.run_dynamic_egress import contacts, distances, latest_departures, measures  # noqa: E402

NAME = re.compile(r"^(?P<unit>.+)_r(?P<rank>\d+)_(?P<wind>diablo_extreme|diablo|onshore)_W$")
EXTRA = ["n_leaving", "pop_leaving"]
G, ARGS = {}, None


def setup(ctx, grid_json):
    idx, u0, v0 = ctx["idx"], ctx["u0"], ctx["v0"]
    n = len(idx.node_ids)
    gt = json.loads(grid_json.read_text())
    x0, cell, y_top = gt["geotransform"][0], gt["geotransform"][1], gt["geotransform"][3]
    points = ctx["points"].loc[[int(i) for i in idx.node_ids]]
    col = np.clip(((points.x.to_numpy() - x0) // cell).astype(int), 0, gt["nx"] - 1)
    row = np.clip(((y_top - points.y.to_numpy()) // cell).astype(int), 0, gt["ny"] - 1)
    incoming = [[] for _ in range(n + 1)]
    for i, node in enumerate(v0):
        incoming[node].append(i)
    squares = {}
    for grid, members in ctx["populations"].items():
        nodes, pop = map(np.array, zip(*members))
        squares[grid] = (np.array([ctx["ni"][int(k)] for k in nodes]), pop.astype(float))
    G.update(n=n, u0=u0, v0=v0, travel0=ctx["travel0"], incoming=incoming, squares=squares,
             node_cell=(row, col), shape=(gt["ny"], gt["nx"]), cell=cell,
             ec=contacts([idx.edge_cell_indices[i] for i in range(len(u0))]),
             nc=contacts([idx.node_cell_indices[i] for i in range(n)]))


def fire(path):
    """Rows per square for one fire: {square: [[minute, S, C, R, E, ...], ...]}."""
    horizon, snapshots = ARGS.horizon, range(0, ARGS.horizon + 1, ARGS.step)
    with np.load(path) as f:
        arrival = f["arrival_min"]
    burned = arrival <= horizon
    if not burned.any():
        return path.stem, {}
    n, u0, v0 = G["n"], G["u0"], G["v0"]
    safe = (distance_transform_edt(~burned) * G["cell"])[G["node_cell"]] >= ARGS.safe_distance
    todo = {g: ~safe[o] for g, (o, _) in G["squares"].items() if not safe[o].all()}
    if not todo:
        return path.stem, {}
    flat = arrival.ravel()
    refuge = np.flatnonzero(safe)
    u = np.r_[u0, refuge]
    v = np.r_[v0, np.full(len(refuge), n)]
    travel = np.r_[G["travel0"], np.full(len(refuge), 1e-9)]
    edge_close = np.r_[closure(flat, G["ec"], horizon), np.full(len(refuge), np.inf)]
    node_close = np.r_[closure(flat, G["nc"], horizon), np.inf]
    incoming = G["incoming"][:n] + [list(range(len(u0), len(u)))]
    sink = np.array([n])
    everything = np.ones(len(u), dtype=bool)
    base = distances(u, v, travel, everything, sink, n + 1)[0]
    latest = latest_departures(u, v, travel, edge_close, node_close, sink, incoming)
    current = {0: base}
    for t in snapshots:
        if t:
            current[t] = distances(u, v, travel, (edge_close > t) & (node_close[u] > t) & (node_close[v] > t),
                                   sink, n + 1)[0]
    out = {}
    for grid, leave in todo.items():
        origins, pop = G["squares"][grid]
        o, p = origins[leave], pop[leave]
        share, pop_share = leave.mean(), (p.sum() / pop.sum() if pop.sum() > 0 else 0.0)
        base_g = base[o][None, :]
        rows = []
        for t in snapshots:
            cur = current[t][o][None, :]
            c, r, e = measures(base_g, cur, p)
            ok = np.isfinite(base[o]) if t == 0 else latest[o] > t
            closed = node_close[o] <= t
            blend = lambda value, w: 1.0 if w == 0 else w * value + (1 - w)
            rows.append([t, blend(ok.mean(), share), blend(c, share), blend(r, share), blend(e, pop_share),
                         len(origins), int(np.isfinite(base[o]).sum()), pop.sum(), p[closed].sum(), p[~ok].sum(),
                         int(closed.sum()), int((~ok).sum()), int(leave.sum()), p.sum()])
        out[grid] = rows
    return path.stem, out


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
    p.add_argument("--max-rank", type=int, default=10 ** 9)
    p.add_argument("--safe-distance", type=float, default=1500.0, help="metres from every burned cell")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--out", type=Path, required=True)
    ARGS = p.parse_args()
    ARGS.out.mkdir(parents=True, exist_ok=True)
    winds = set(ARGS.winds.split(","))
    fires = sorted(f for f in ARGS.arrivals.glob(ARGS.pattern) if NAME.match(f.stem)
                   and NAME.match(f.stem)["wind"] in winds and int(NAME.match(f.stem)["rank"]) <= ARGS.max_rank)
    setup(load_context(ARGS.data, ARGS.gateways, ARGS.population), ARGS.data / "fires/grid.json")
    print(f"[OK] {G['n']} nodes, {len(G['u0'])} links, {len(G['squares'])} squares, {len(fires)} fires", flush=True)
    header = ["fire", "unit", "rank", "wind", *COLUMNS, *EXTRA]
    with (ARGS.out / "no_fire.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["grid_id", *COLUMNS, *EXTRA])
        for grid, (origins, pop) in G["squares"].items():
            for t in range(0, ARGS.horizon + 1, ARGS.step):
                w.writerow([grid, t, 1.0, 1.0, 1.0, 1.0, len(origins), len(origins), pop.sum(), 0.0, 0.0, 0, 0, 0, 0.0])
    files, pairs = {}, 0
    with ProcessPoolExecutor(ARGS.workers) as pool:              # forked workers share G
        for k, (stem, result) in enumerate(pool.map(fire, fires, chunksize=4)):
            m = NAME.match(stem)
            for grid, rows in result.items():
                if grid not in files:
                    files[grid] = (ARGS.out / f"{grid}.csv").open("w", newline="")
                    csv.writer(files[grid]).writerow(header)
                csv.writer(files[grid]).writerows([stem, m["unit"], int(m["rank"]), m["wind"], *row] for row in rows)
                pairs += 1
            if (k + 1) % 500 == 0:
                print(f"{k + 1} fires, {pairs} fire-square pairs", flush=True)
    for f in files.values():
        f.close()
    print(f"[OK] finished: {pairs} fire-square pairs in {len(files)} squares", flush=True)


if __name__ == "__main__":
    main()
