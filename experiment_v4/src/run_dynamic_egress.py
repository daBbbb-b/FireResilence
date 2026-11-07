"""Evaluate time-resolved egress for complete 32-ignition, two-wind squares."""
import argparse
import csv
import heapq
import gzip
import json
import re
from pathlib import Path

import geopandas as gpd
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from src.road_exposure import load_road_exposure_index
from src.dynamic_network import centrality, gini, ratio, edge_robustness
from src.line_b import load_v2_square
from shapely.geometry import Point
from shapely.ops import substring
from shapely import reverse

WINDS = ("diablo", "onshore")


def speed(value):
    text = str(value)
    matches = re.findall(r"\b(\d+(?:\.\d+)?)(?:\s*(mph|km/h|kph))?\b", text)
    values = [float(v) * (1.609344 if unit == "mph" else 1) for v, unit in matches if float(v)>0]
    return min(values, default=np.nan)


def contacts(groups):
    sizes = np.array([len(g) for g in groups],dtype=int)
    return np.repeat(np.arange(len(groups)), sizes), np.concatenate(groups) if len(groups) else np.empty(0,dtype=int), len(groups)


def closure(flat, lookup):
    rows, pixels, size = lookup
    result = np.full(size, np.inf)
    np.minimum.at(result, rows, flat[pixels])
    result[result > 120] = np.inf
    return result


def distances(u, v, travel, available, sinks, count):
    # Parallel arcs are reduced by minimum, not summed by the sparse constructor.
    start, end, weight = v[available], u[available], travel[available]
    order = np.lexsort((weight, end, start))
    start, end, weight = start[order], end[order], weight[order]
    keep = np.ones(len(start), dtype=bool)
    keep[1:] = (start[1:] != start[:-1]) | (end[1:] != end[:-1])
    graph = csr_matrix((weight[keep], (start[keep], end[keep])), shape=(count,count))
    return dijkstra(graph, indices=sinks, directed=True)


def latest_departures(u, v, travel, deadlines, node_close, sinks, incoming):
    latest = np.full(len(node_close), -np.inf)
    latest[sinks] = node_close[sinks]
    queue = [(-latest[q], q) for q in sinks]
    heapq.heapify(queue)
    while queue:
        negative, node = heapq.heappop(queue)
        if -negative != latest[node]:
            continue
        for i in incoming[node]:
            origin = u[i]
            bound = min(node_close[origin], min(latest[node], deadlines[i])-travel[i])
            if bound > latest[origin]:
                latest[origin] = bound
                heapq.heappush(queue, (-bound, origin))
    return latest


def measures(base, current, pop):
    valid = np.isfinite(base)
    fastest0, fastest = base.min(axis=0), current.min(axis=0)
    cohort = np.isfinite(fastest0)
    inverse0 = np.divide(1,base,out=np.zeros_like(base),where=valid)
    inverse = np.divide(1,current,out=np.zeros_like(current),where=np.isfinite(current))
    totals = inverse0.sum(axis=0)
    demand = inverse0 * np.divide(pop,totals,out=np.zeros_like(pop),where=totals>0)
    eta0 = np.sum(demand*inverse0)
    return (np.isfinite(current[valid]).mean() if valid.any() else np.nan,
            np.mean(fastest0[cohort]/fastest[cohort]) if cohort.any() else np.nan,
            np.sum(demand*inverse)/eta0 if eta0 else np.nan)


def save(path, rows):
    partial = path.with_suffix(".part")
    with partial.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerows(rows)
    partial.replace(path)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gateways",type=Path)
    p.add_argument("--population",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--grid")
    p.add_argument("--baseline-gini-only", action="store_true")
    p.add_argument("--baseline-robustness-only", action="store_true")
    p.add_argument("--resample-missing", action="store_true")
    args = p.parse_args()
    if not args.baseline_robustness_only and args.gateways is None:
        p.error("--gateways is required for egress and Gini")
    baseline_only = args.baseline_gini_only or args.baseline_robustness_only
    root = Path(__file__).resolve().parents[1] / "data"
    args.out.mkdir(parents=True,exist_ok=True)
    with args.population.open() as f:
        populations = {}
        for row in csv.DictReader(f):
            populations.setdefault(row["grid_id"], []).append((int(row["node_id"]),float(row["population"])))
    gateways = {} if args.baseline_robustness_only else {r["grid_id"]:r["exits"] for r in json.loads(args.gateways.read_text())}
    arrivals = root/"fires/arrivals"
    files = {}
    missing = [["grid_id","ignition_rank","wind","file"]]
    rng = np.random.default_rng(20261106)
    draws = [["grid_id","ignition_rank","source_ignition_rank","resampled"]]
    for grid in sorted(populations):
        cases = [(rank,wind,arrivals/f"{grid}_r{rank:02d}_{wind}_W.npz")
                 for rank in range(1,33) for wind in WINDS]
        absent = [(grid,r,w,p.name) for r,w,p in cases if not p.is_file()]
        missing.extend(absent)
        if args.resample_missing and not baseline_only:
            paired = [r for r in range(1,33) if all(p.is_file() for rank,w,p in cases if rank==r)]
            if not paired:
                raise ValueError(f"{grid}: no complete two-wind ignition pair")
            source = {r: r if r in paired else int(rng.choice(paired)) for r in range(1,33)}
            lookup = {(r,w):p for r,w,p in cases}
            files[grid] = [(r,w,lookup[source[r],w]) for r,w,_ in cases]
            draws.extend((grid,r,original,r!=original) for r,original in source.items())
        elif not absent or baseline_only:
            files[grid] = cases
    if args.resample_missing and not baseline_only:
        save(args.out/"ignition_draws.csv",draws)
    if not baseline_only:
        save(args.out/"missing_fires.csv",missing)
    if not baseline_only:
        print(f"{len(files)} complete squares; {len(missing)-1} missing fires",flush=True)
    idx = load_road_exposure_index(root/"roads/fire_contacts_60m.npz")
    roads = gpd.read_file(root/"roads/osm_drive_5km.gpkg",layer="edges",
                          ignore_geometry=True).set_index(["u","v","key"]).loc[list(idx.edge_ids)]
    velocity = roads.maxspeed.map(speed)
    velocity = velocity.fillna(velocity.groupby(roads.highway).transform("median")).fillna(velocity.median())
    travel0 = np.maximum(roads.length.to_numpy() * .06 / velocity.to_numpy(), 1e-8)
    ni = {int(n):i for i,n in enumerate(idx.node_ids)}
    ei = {tuple(map(int,e)):i for i,e in enumerate(idx.edge_ids)}
    u0,v0 = (np.array([ni[int(e[j])] for e in idx.edge_ids]) for j in (0,1))
    geometry = gpd.read_file(root/"roads/osm_drive_5km.gpkg",
                             layer="edges").to_crs(26910).set_index(["u","v","key"]).geometry
    geometry = geometry.loc[list(idx.edge_ids)]
    points = gpd.read_file(root/"roads/osm_drive_5km.gpkg",
                           layer="nodes").to_crs(26910).set_index("osmid").geometry
    gini_rows = [["grid_id","edge_gini_population","edge_bc_sum_population","exit_reachable_population_share","edge_count"]]
    robustness_rows = []
    for grid,cases in files.items():
        if args.grid and grid != args.grid:
            continue
        target = args.out/f"{grid}.csv"
        if target.exists() and not baseline_only:
            continue
        origins,pop = map(np.array,zip(*populations[grid]))
        origins = np.array([ni[int(n)] for n in origins])
        exits = gateways.get(grid, [])
        sinks = np.arange(len(ni),len(ni)+len(exits))
        extra = [(ei[a["u"],a["v"],a["key"]],q,a["fraction_from_u"])
                 for q,e in zip(sinks,exits) for a in e["approaches"]]
        edge = np.array([i for i,_,_ in extra],dtype=int)
        u = np.r_[u0,u0[edge]]
        v = np.r_[v0,[q for _,q,_ in extra]].astype(int)
        travel = np.r_[travel0,np.maximum(1e-8,travel0[edge]*[f for _,_,f in extra])]

        square = load_v2_square(root/"squares"/f"{grid}.js")
        local = {node:i for i,node in enumerate(origins)}
        candidate = np.flatnonzero(np.isin(u0,origins) & np.isin(v0,origins))
        strict = candidate[geometry.iloc[candidate].covered_by(square).to_numpy()]
        prefixes = []
        for j,(e,q,fraction) in enumerate(extra):
            if u0[e] not in local:
                continue
            line = geometry.iloc[e]
            a = points.loc[int(idx.edge_ids[e][0])]
            if Point(line.coords[-1]).distance(a) < Point(line.coords[0]).distance(a):
                line = reverse(line)
            prefix = substring(line,0,fraction,normalized=True)
            if square.buffer(1e-6).covers(prefix):
                prefixes.append(len(u0)+j)
        local_edges = np.r_[strict,np.array(prefixes,dtype=int)]
        local_u = np.array([local[u[i]] for i in local_edges],dtype=int)
        local_v = np.array([local[v[i]] if v[i] in local else len(origins)+v[i]-len(ni)
                            for i in local_edges],dtype=int)
        local_sinks = np.arange(len(origins),len(origins)+len(sinks))
        original_ids = np.r_[strict,edge[np.array(prefixes,dtype=int)-len(u0)]]
        _, edge_groups = np.unique(original_ids,return_inverse=True)
        ns = len(strict)
        if args.baseline_robustness_only:
            result, curves = edge_robustness(local_u[:ns], local_v[:ns], travel[strict], pop)
            robustness_rows.append([grid,*result.values()])
            with gzip.open(args.out/f"{grid}_curves.csv.gz","wt",newline="",encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow(["strategy","weight","repeat","removed","c","s"])
                writer.writerows(curves)
            continue
        if args.baseline_gini_only:
            _, scores, served = centrality(
                local_u,local_v,travel[local_edges],np.ones(len(origins)+len(sinks),bool),
                np.ones(len(local_edges),bool),pop,local_sinks)
            weighted = np.bincount(edge_groups,weights=scores[1])
            gini_rows.append([grid,gini(weighted),weighted.sum(),
                              ratio(served,pop.sum()),len(weighted)])
            continue
        u,v,travel = local_u,local_v,travel[local_edges]
        sinks = local_sinks
        count = len(origins)+len(sinks)
        incoming = [[] for _ in range(count)]
        for i,node in enumerate(v):
            incoming[node].append(i)
        sources = np.arange(len(origins))
        ec = contacts([idx.edge_cell_indices[i] for i in original_ids])
        nc = contacts([idx.node_cell_indices[i] for i in origins])
        baseline = distances(u,v,travel,np.ones(len(u),dtype=bool),sinks,count)[:,sources]
        rows = [["grid_id","ignition_rank","wind","minute","safety","connectivity","reliability",
                 "efficiency","safety_beyond_horizon","origin_count","baseline_od_count",
                 "undefined_metrics"]]
        completed = {}
        for rank,wind,path in cases:
            if path in completed:
                rows.extend([grid,rank,wind,*row[3:]] for row in completed[path])
                continue
            start = len(rows)
            with np.load(path) as fire:
                flat = fire["arrival_min"].ravel()
            edge_close,node_close = closure(flat,ec),closure(flat,nc)
            deadline = edge_close
            node_close = np.r_[node_close,np.full(len(sinks),np.inf)]
            latest = latest_departures(u,v,travel,deadline,node_close,sinks,incoming)[sources]
            observed = latest_departures(u,v,travel,deadline,np.minimum(node_close,np.nextafter(120,np.inf)),
                                         sinks,incoming)[sources]
            cached = {}
            for t in range(0,121,10):
                if t == 0:
                    current = baseline
                    safe = np.isfinite(baseline).any(axis=0)
                    beyond = 0
                else:
                    available = (deadline>t)&(node_close[u]>t)&(node_close[v]>t)
                    key = int(available.sum())
                    if key not in cached:
                        cached[key] = distances(u,v,travel,available,sinks,count)[:,sources]
                    current = cached[key]
                    safe = latest>t
                    beyond = int(np.count_nonzero(safe & ~(observed>t)))
                scores = measures(baseline,current,pop)
                labels = ("connectivity:no_baseline_od","reliability:no_baseline_origin",
                          "efficiency:zero_baseline_efficiency")
                undefined = ";".join(label for label,value in zip(labels,scores)
                                     if not np.isfinite(value))
                rows.append([grid,rank,wind,t,safe.mean(),*scores,beyond,len(origins),
                             np.isfinite(baseline).sum(),undefined])
            completed[path] = rows[start:]
        save(target,rows)
        print(f"{grid}: {len(rows)-1} rows",flush=True)


    if args.baseline_gini_only:
        save(args.out/"baseline_population_exit_gini.csv",gini_rows)
        print(f"Baseline Gini: {len(gini_rows)-1} squares",flush=True)

    if args.baseline_robustness_only:
        save(args.out/"baseline_edge_robustness_auc.csv",[["grid_id",*result],*robustness_rows])

if __name__ == "__main__":
    main()



