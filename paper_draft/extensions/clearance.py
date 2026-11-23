"""Capacity-limited clearance: how many vehicles can leave a square before fire closes their way out.

The four V4 indicators use free-flow travel times, so a street carries any number of vehicles until fire closes it.
This script adds road capacity. For one square and one fire it builds a time-expanded network (one copy of the
square's street network per time step) and solves a maximum flow:

- every origin node holds vehicles = residents x --vehicles-per-resident; they are ready to leave at minute 0, or,
  with --departure-minutes M, in equal shares during the steps of the first M minutes (vehicles whose node has
  closed by then never leave);
- during a step a link carries at most lanes x capacity per lane x step length, and only if neither the link nor its
  end nodes close before the end of the step (same 60 m closure rule and closure times as the V4 indicators);
- vehicles may wait at a node from one step to the next as long as the node is open;
- vehicles that reach an exit of the square have left.

The maximum flow assumes full driver information and unrestricted downstream capacity. Intra-square travel time is
small relative to the 10-minute step and is omitted. A link that closes inside a step loses that step's whole
capacity, so the result depends on the step length and is not a strict upper bound (review of 2026-11-21: with
5-minute steps one of three re-examined fires lets 79 more vehicles out).

Lanes per direction come from the OpenStreetMap `lanes` tag (two-way streets: half the tagged lanes, at least one);
where the tag is missing, the median of the tagged links of the same road class is used. Capacity per lane by road
class is set in CAPACITY below.

    python paper_draft/extensions/clearance.py --arrivals DIR --winds diablo,onshore --out clearance.csv --workers 8
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import re
import sys

import geopandas as gpd
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extended_egress import closure, load_context, local_network  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
# vehicles per hour and lane
CAPACITY = {"motorway": 1900, "motorway_link": 1500, "trunk": 1500, "trunk_link": 1200, "primary": 1000,
            "primary_link": 900, "secondary": 900, "secondary_link": 800, "tertiary": 800, "tertiary_link": 700,
            "unclassified": 600, "residential": 600, "living_street": 300, "busway": 600}
SCALE = 1000          # flows are solved in thousandths of a vehicle (integer capacities)
BIG = 2 ** 30
CTX = {}


def first_number(value, pick=min):
    numbers = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", str(value))]
    return pick(numbers) if numbers else np.nan


def edge_capacity(root, edge_ids):
    """Vehicles per hour for every directed link of the contact index."""
    roads = gpd.read_file(root / "roads/osm_drive_5km.gpkg", layer="edges",
                          ignore_geometry=True).set_index(["u", "v", "key"]).loc[list(edge_ids)]
    road_class = roads.highway.map(lambda h: re.findall(r"[a-z_]+", str(h))[0])
    lanes = roads.lanes.map(first_number)
    one_way = roads.oneway.astype(str).str.lower().eq("true")
    per_direction = np.where(one_way, lanes, np.maximum(lanes / 2, 1.0))
    per_direction = np.maximum(np.floor(per_direction), 1.0)
    known = np.isfinite(per_direction)
    typical = {c: np.median(per_direction[known & (road_class == c).to_numpy()]) if (known & (road_class == c).to_numpy()).any() else 1.0
               for c in road_class.unique()}
    per_direction = np.where(known, per_direction, road_class.map(typical).to_numpy())
    per_lane = road_class.map(CAPACITY).fillna(600).to_numpy()
    return per_direction * per_lane, per_direction, road_class.to_numpy()


def cumulative_exits(net, capacity, vehicles, edge_close, node_close, steps, step_minutes, departure_minutes=0):
    """Vehicles (not scaled) that can have left by the end of each step: one maximum flow per horizon."""
    n_origin, n_sink = len(net["origins"]), net["n_sinks"]
    n = n_origin + n_sink
    u, v = net["u_l"], net["v_l"]
    node_close = np.r_[node_close, np.full(n_sink, np.inf)]
    per_step = np.maximum((capacity * step_minutes / 60 * SCALE).astype(np.int64), 1)
    supply = np.round(vehicles * SCALE).astype(np.int64)
    source, sink = n * steps, n * steps + 1
    waves = max(1, int(round(departure_minutes / step_minutes)))          # steps over which vehicles become ready
    rows, cols, caps = [], [], []
    for k in range(min(waves, steps)):
        part = supply // waves + (supply % waves if k == 0 else 0)
        rows.append(np.full(n_origin, source)); cols.append(k * n + np.arange(n_origin)); caps.append(part)
    for k in range(steps):
        end = (k + 1) * step_minutes
        usable = (edge_close >= end) & (node_close[u] >= end) & (node_close[v] >= end)
        rows.append(k * n + u[usable]); cols.append(k * n + v[usable]); caps.append(per_step[usable])
        rows.append(k * n + n_origin + np.arange(n_sink)); cols.append(np.full(n_sink, sink)); caps.append(np.full(n_sink, BIG))
        if k + 1 < steps:
            waiting = np.flatnonzero(node_close[:n_origin] > end)
            rows.append(k * n + waiting); cols.append((k + 1) * n + waiting); caps.append(np.full(len(waiting), BIG))
    rows, cols, caps = np.concatenate(rows), np.concatenate(cols), np.concatenate(caps)
    out = []
    for horizon in range(1, steps + 1):                 # arcs of later steps removed: flow by the end of this step
        keep = (rows == source) | (rows < horizon * n)
        graph = csr_matrix((caps[keep], (rows[keep], cols[keep])), shape=(n * steps + 2, n * steps + 2), dtype=np.int32)
        out.append(maximum_flow(graph, source, sink).flow_value / SCALE)
    return np.array(out)


def init(root, gateways, population):
    CTX.update(load_context(root, gateways, population))
    CTX["capacity"], CTX["lanes"], CTX["class"] = edge_capacity(root, CTX["idx"].edge_ids)


def square(task):
    grid, fires, vehicles_per_resident, horizon, step, departure = task
    net = local_network(CTX, grid)
    capacity = CTX["capacity"][net["original_ids"]]
    vehicles = net["pop"] * vehicles_per_resident
    steps = horizon // step
    never_e, never_n = np.full(len(net["u_l"]), np.inf), np.full(len(net["origins"]), np.inf)
    base = cumulative_exits(net, capacity, vehicles, never_e, never_n, steps, step, departure)
    exit_lanes = CTX["lanes"][net["original_ids"]][np.isin(net["v_l"], net["local_sinks"])].sum()
    exit_capacity = capacity[np.isin(net["v_l"], net["local_sinks"])].sum()
    rows = [[grid, 0, "none", vehicles.sum(), exit_lanes, exit_capacity, *base]]
    for rank, wind, path in fires:
        with np.load(path) as f:
            flat = f["arrival_min"].ravel()
        e, nd = closure(flat, net["ec"], horizon), closure(flat, net["nc"], horizon)
        if not np.isfinite(e).any() and not np.isfinite(nd).any():
            rows.append([grid, rank, wind, vehicles.sum(), exit_lanes, exit_capacity, *base])
        else:
            rows.append([grid, rank, wind, vehicles.sum(), exit_lanes, exit_capacity,
                         *cumulative_exits(net, capacity, vehicles, e, nd, steps, step, departure)])
    return rows


def main():
    v4 = REPO / "experiment_v4"
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=v4 / "data")
    p.add_argument("--gateways", type=Path, default=v4 / "output/square_boundary_gateways/gateways.json")
    p.add_argument("--population", type=Path, default=v4 / "output/square_origin_population/node_population.csv")
    p.add_argument("--draws", type=Path, default=v4 / "output/strict_local_v2_resampled/ignition_draws.csv")
    p.add_argument("--arrivals", type=Path, required=True)
    p.add_argument("--suffix", default="W")
    p.add_argument("--winds", default="diablo,onshore")
    p.add_argument("--horizon", type=int, default=120)
    p.add_argument("--step", type=int, default=10)
    p.add_argument("--vehicles-per-resident", type=float, default=0.6)
    p.add_argument("--departure-minutes", type=int, default=0, help="vehicles become ready in equal shares over this time")
    p.add_argument("--grids", default="")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    with args.draws.open(newline="") as f:
        draws = list(csv.DictReader(f))
    grids = sorted({r["grid_id"] for r in draws})
    if args.grids:
        grids = [g for g in grids if g in set(args.grids.split(","))]
    tasks = []
    for grid in grids:
        fires = []
        for r in draws:
            if r["grid_id"] == grid:
                for wind in args.winds.split(","):
                    path = args.arrivals / f"{grid}_r{int(r['source_ignition_rank']):02d}_{wind}_{args.suffix}.npz"
                    fires.append((int(r["ignition_rank"]), wind, str(path)))
        tasks.append((grid, fires, args.vehicles_per_resident, args.horizon, args.step, args.departure_minutes))
    minutes = list(range(args.step, args.horizon + 1, args.step))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(args.workers, initializer=init, initargs=(args.data, args.gateways, args.population)) as pool, \
            args.out.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["grid_id", "ignition_rank", "wind", "vehicles", "exit_lanes", "exit_capacity_vph"] + [f"left_{m}" for m in minutes])
        for rows in pool.map(square, tasks):
            w.writerows([[*r[:3], *(f"{x:.6g}" for x in r[3:])] for r in rows])
            print(rows[0][0], len(rows) - 1, "fires", flush=True)
    print(json.dumps({"squares": len(tasks), "vehicles_per_resident": args.vehicles_per_resident,
                      "departure_minutes": args.departure_minutes}))


if __name__ == "__main__":
    main()
