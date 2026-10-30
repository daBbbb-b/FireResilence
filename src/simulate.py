"""Independent weighted ignitions, radial fire, fixed-OD metrics, and checkpoints."""
from __future__ import annotations

import hashlib
import json

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from .common import atomic_json, fingerprint, log, path, utc_now
from .network import distance_matrix, local_network, sparse_graph

METRICS = ["connectivity", "efficiency", "affected_area_m2", "affected_area_fraction",
           "affected_people_est", "affected_people_fraction"]


def ignition_seed(seed: int, geoid: str, scenario: int) -> int:
    return int.from_bytes(hashlib.sha256(f"{seed}:{geoid}:{scenario}".encode()).digest()[:8], "big")


def grid(cfg, community, hazards):
    target = path(f"data/processed/grid1500/grids/{community.GEOID}.parquet")
    geom = community.land_geometry
    step = cfg["grid_m"]
    x0, y0, x1, y1 = geom.bounds
    xs = np.arange(np.floor(x0 / step) * step + step / 2, x1, step)
    ys = np.arange(np.floor(y0 / step) * step + step / 2, y1, step)
    x, y = np.meshgrid(xs, ys)
    points = shapely.points(x.ravel(), y.ravel())
    points = points[shapely.covers(geom, points)]
    g = gpd.GeoDataFrame({"cell_id": np.arange(len(points), dtype=int),
                          "GEOID": community.GEOID}, geometry=points, crs=cfg["crs"])
    g["hazard_class"] = "Outside mapped zones"
    g["source_version"] = "unmapped"
    # Highest class wins at any polygon overlap. Unmapped is explicitly distinct.
    for label in ["NonWildland", "Moderate", "High", "Very High"]:
        h = hazards.loc[hazards.hazard_class == label]
        for _, polygon in h.iterrows():
            indices = g.sindex.query(polygon.geometry, predicate="intersects")
            g.loc[indices, "hazard_class"] = label
            g.loc[indices, "source_version"] = polygon.source_version
    g["hazard_mapped"] = g.source_version != "unmapped"
    g["weight"] = g.hazard_class.map(cfg["hazard_weights"]).astype(float)
    if len(g):
        g["sampling_probability"] = g.weight / g.weight.sum()
    else:
        g["sampling_probability"] = pd.Series(dtype=float)
    g.to_parquet(target, index=False)
    return g


def metrics(baseline, current):
    eligible = np.isfinite(baseline) & (baseline > 0)
    count = int(eligible.sum())
    if not count:
        return np.nan, np.nan, 0, 0
    connected = eligible & np.isfinite(current)
    ratios = np.zeros_like(baseline)
    np.divide(baseline, current, out=ratios, where=connected & (current > 0))
    if np.any(ratios[eligible] > 1 + 1e-8):
        raise AssertionError("Deletion-only fire produced a shorter path")
    return float(connected.sum() / count), float(ratios[eligible].mean()), count, int(connected.sum())


def simulate_community(cfg, community, hazards, master_nodes, master_edges, run_fingerprint):
    geoid = str(community.GEOID)
    out = path(f"output/grid1500/simulations/{geoid}")
    out.mkdir(exist_ok=True)
    complete = out / "complete.json"
    if complete.exists():
        checkpoint = json.loads(complete.read_text(encoding="utf-8"))
        if checkpoint["run_fingerprint"] == run_fingerprint and all((out / x).exists() for x in checkpoint["files"]):
            log(f"Reuse {geoid}")
            return pd.read_parquet(out / "metrics.parquet")
    nodes, edges, origins, destinations, baseline = local_network(cfg, community, master_nodes, master_edges)
    g = grid(cfg, community, hazards)
    _, lookup = sparse_graph(nodes, edges)
    oi = [lookup[int(n)] for n in origins]
    qi = [lookup[int(n)] for n in destinations]
    count = int(np.isfinite(baseline).sum())
    reason = ("no_ignition_grid_centers" if not len(g) else "fewer_than_two_internal_intersections" if len(origins) < 2
              else "no_baseline_reachable_internal_od" if not count else "")
    rows, fires, ignitions, failures, origin_rows = [], [], [], [], []
    population = float(community.population_estimate)
    area = float(community.land_area_m2)
    for scenario in range(cfg["scenarios"]):
        seed = ignition_seed(cfg["seed"], geoid, scenario)
        if len(g):
            selected = g.iloc[np.random.default_rng(seed).choice(len(g), p=g.sampling_probability.to_numpy())]
            ignition = selected.geometry
            ignitions.append({"GEOID": geoid, "scenario_id": scenario, "seed": str(seed),
                              "cell_id": int(selected.cell_id), "hazard_class": selected.hazard_class,
                              "hazard_mapped": bool(selected.hazard_mapped), "geometry": ignition})
            edge_distance = shapely.distance(edges.geometry.array, ignition)
            node_distance = shapely.distance(nodes.geometry.array, ignition)
        else:
            ignition = None
        for t in cfg["times_min"]:
            radius = cfg["spread_m_per_min"] * t
            fire = ignition.buffer(radius, quad_segs=128) if ignition is not None and t > 0 else shapely.Polygon()
            affected = min(float(community.land_geometry.intersection(fire).area), area) if ignition is not None else np.nan
            fraction = affected / area
            people = min(population, fraction * population) if np.isfinite(population) and np.isfinite(fraction) else np.nan
            people_fraction = fraction if np.isfinite(population) and population > 0 else np.nan
            if ignition is not None:
                bad_nodes = node_distance <= radius if t else np.zeros(len(nodes), dtype=bool)
                bad_edges = edge_distance <= radius if t else np.zeros(len(edges), dtype=bool)
                bad_ids = set(nodes.index[bad_nodes])
                bad_edges |= edges.u.isin(bad_ids).to_numpy() | edges.v.isin(bad_ids).to_numpy()
            else:
                bad_nodes, bad_edges = np.zeros(len(nodes), dtype=bool), np.zeros(len(edges), dtype=bool)
            if not reason:
                if t == 0:
                    current = baseline.copy()
                else:
                    matrix, _ = sparse_graph(nodes, edges, bad_nodes, bad_edges)
                    current = distance_matrix(matrix, oi, qi, cfg["dijkstra_chunk_size"])
                    # Removed endpoints remain in the fixed evaluation set.
                    current[np.isin(origins, nodes.index[bad_nodes]), :] = np.inf
                    current[:, np.isin(destinations, nodes.index[bad_nodes])] = np.inf
                c, e, n_od, reachable = metrics(baseline, current)
                for i, origin in enumerate(origins):
                    c0, e0, n0, n1 = metrics(baseline[i:i+1], current[i:i+1])
                    origin_rows.append({"GEOID": geoid, "scenario_id": scenario, "time_min": t,
                                        "origin_id": int(origin), "baseline_od_count": n0,
                                        "reachable_od_count": n1, "connectivity": c0, "efficiency": e0})
            else:
                c, e, n_od, reachable = np.nan, np.nan, count, 0
            rows.append({"GEOID": geoid, "grid_id": geoid, "scenario_id": scenario, "time_min": t,
                         "status": "invalid" if reason else "ok", "reason": reason,
                         "connectivity": c, "efficiency": e, "baseline_od_count": n_od,
                         "reachable_od_count": reachable, "failed_nodes": int(bad_nodes.sum()),
                         "failed_edges": int(bad_edges.sum()), "affected_area_m2": affected,
                         "affected_area_fraction": fraction, "affected_people_est": people,
                         "affected_people_fraction": people_fraction})
            fires.append({"GEOID": geoid, "scenario_id": scenario, "time_min": t,
                          "radius_m": radius, "geometry": fire})
            failures.append({"GEOID": geoid, "scenario_id": scenario, "time_min": t,
                             "node_ids": [int(n) for n in nodes.index[bad_nodes]],
                             "edge_ids": edges.loc[bad_edges, "edge_id"].tolist()})
    results = pd.DataFrame(rows)
    results.to_parquet(out / "metrics.parquet", index=False)
    results.to_csv(out / "metrics.csv", index=False)
    pd.DataFrame(origin_rows, columns=["GEOID", "scenario_id", "time_min", "origin_id", "baseline_od_count",
                                      "reachable_od_count", "connectivity", "efficiency"]).to_parquet(out / "origin_metrics.parquet", index=False)
    gpd.GeoDataFrame(fires, geometry="geometry", crs=cfg["crs"]).to_parquet(out / "fires.parquet", index=False)
    if ignitions:
        ig = gpd.GeoDataFrame(ignitions, geometry="geometry", crs=cfg["crs"])
    else:
        ig = gpd.GeoDataFrame({"GEOID": [], "scenario_id": [], "geometry": []}, crs=cfg["crs"])
    ig.to_parquet(out / "ignitions.parquet", index=False)
    pd.DataFrame(failures).to_parquet(out / "failures.parquet", index=False)
    files = ["metrics.parquet", "metrics.csv", "origin_metrics.parquet", "fires.parquet", "ignitions.parquet", "failures.parquet"]
    atomic_json(complete, {"GEOID": geoid, "run_fingerprint": run_fingerprint,
                           "completed_utc": utc_now(), "status": "invalid" if reason else "ok",
                           "reason": reason, "files": files})
    log(f"Completed {geoid}: origins={len(origins)}, destinations={len(destinations)}, baseline OD={count}, status={reason or 'ok'}")
    return results


def summarize(cfg, communities, run_fingerprint):
    frames, missing, invalid = [], [], []
    for geoid in communities.GEOID:
        checkpoint = path(f"output/grid1500/simulations/{geoid}/complete.json")
        if not checkpoint.exists():
            missing.append(str(geoid))
            continue
        info = json.loads(checkpoint.read_text(encoding="utf-8"))
        if info["run_fingerprint"] != run_fingerprint:
            missing.append(str(geoid))
            continue
        frames.append(pd.read_parquet(checkpoint.parent / "metrics.parquet"))
        if info["status"] != "ok":
            invalid.append({"GEOID": str(geoid), "reason": info["reason"]})
    if not frames:
        raise RuntimeError("No completed communities to summarize")
    raw = pd.concat(frames, ignore_index=True)
    raw.to_parquet(path("output/grid1500/summaries/all_metrics.parquet"), index=False)
    raw.to_csv(path("output/grid1500/summaries/all_metrics.csv"), index=False)
    summary = raw.groupby(["GEOID", "time_min"])[METRICS].agg(["mean", "std", "min", "max", "count"])
    summary.columns = ["_".join(c) for c in summary.columns]
    summary = summary.reset_index()
    summary.insert(1, "grid_id", summary.GEOID)
    summary.to_csv(path("output/grid1500/summaries/monte_carlo_summary.csv"), index=False)
    summary.to_parquet(path("output/grid1500/summaries/monte_carlo_summary.parquet"), index=False)
    report = {"run_fingerprint": run_fingerprint, "expected_communities": len(communities),
              "completed_communities": len(frames), "valid_communities": len(frames) - len(invalid),
              "invalid_communities": invalid, "missing_communities": missing,
              "rows": len(raw), "expected_rows": len(communities) * cfg["scenarios"] * len(cfg["times_min"]),
              "scenarios_per_community": cfg["scenarios"], "times_min": cfg["times_min"],
              "updated_utc": utc_now()}
    atomic_json(path("output/grid1500/summaries/run_report.json"), report)
    return raw, summary, report
