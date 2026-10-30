"""Acceptance checks against saved outputs, including source/geometry consistency."""
from __future__ import annotations

import json
import numpy as np
import pandas as pd
import geopandas as gpd
import shapely

from .common import atomic_json, log, path, utc_now
from .simulate import METRICS, ignition_seed


def validate(cfg, communities, require_all=True):
    raw = pd.read_parquet(path("output/grid1500/summaries/all_metrics.parquet"))
    report = json.loads(path("output/grid1500/summaries/run_report.json").read_text(encoding="utf-8"))
    failures = []
    checks = []

    def check(name, condition):
        checks.append({"check": name, "passed": bool(condition)})
        if not condition:
            failures.append(name)

    check("unique community/scenario/time keys", not raw.duplicated(["GEOID", "scenario_id", "time_min"]).any())
    check("all completed communities have 10 x 5 configured rows",
          raw.groupby("GEOID").size().eq(cfg["scenarios"] * len(cfg["times_min"])).all())
    check("expected time set", set(raw.time_min) == set(cfg["times_min"]))
    if require_all:
        check("all requested communities completed", report["completed_communities"] == len(communities))
        check("no missing communities", not report["missing_communities"])
    good = raw.loc[raw.status == "ok"]
    for metric in ["connectivity", "efficiency"]:
        check(f"{metric} lies in [0,1]", good[metric].between(-1e-10, 1 + 1e-10).all())
        check(f"{metric} baseline equals 1", np.allclose(good.loc[good.time_min == 0, metric], 1))
        change = good.sort_values("time_min").groupby(["GEOID", "scenario_id"])[metric].diff().dropna()
        check(f"{metric} cannot increase with fire", (change <= 1e-10).all())
    change = raw.sort_values("time_min").groupby(["GEOID", "scenario_id"]).affected_area_m2.diff().dropna()
    check("affected area cannot decrease", (change >= -1e-6).all())
    check("zero baseline exposure", raw.loc[raw.time_min == 0, "affected_area_m2"].dropna().eq(0).all())
    check("affected fractions lie in [0,1]", raw.affected_area_fraction.dropna().between(0, 1 + 1e-9).all())
    static = communities.set_index("GEOID")
    pop = raw.GEOID.map(static.population_estimate)
    valid_pop = pop.notna() & raw.affected_people_est.notna()
    check("affected people never exceed population", (raw.loc[valid_pop, "affected_people_est"] <= pop[valid_pop] + 1e-6).all())
    expected_summary = raw.groupby(["GEOID", "time_min"])[METRICS].agg(["mean", "std", "min", "max", "count"])
    expected_summary.columns = ["_".join(c) for c in expected_summary.columns]
    saved = pd.read_parquet(path("output/grid1500/summaries/monte_carlo_summary.parquet")).set_index(["GEOID", "time_min"])
    check("saved Monte Carlo summaries match raw runs", np.allclose(
        expected_summary.sort_index().to_numpy(), saved[expected_summary.columns].sort_index().to_numpy(), equal_nan=True))
    reproducible = True
    hazard_weights_valid = True
    snapshot_valid = True
    fixed_od_valid = True
    internal_paths_valid = True
    internal_od_valid = True
    for position, geoid in enumerate(raw.GEOID.unique(), 1):
        folder = path(f"output/grid1500/simulations/{geoid}")
        ig = gpd.read_parquet(folder / "ignitions.parquet")
        grid = gpd.read_parquet(path(f"data/processed/grid1500/grids/{geoid}.parquet"))
        if len(grid):
            hazard_weights_valid &= bool(np.allclose(grid.weight, grid.hazard_class.map(cfg["hazard_weights"])))
            hazard_weights_valid &= bool(np.isclose(grid.sampling_probability.sum(), 1))
        for _, row in ig.iterrows():
            seed = ignition_seed(cfg["seed"], str(geoid), int(row.scenario_id))
            selected = grid.iloc[np.random.default_rng(seed).choice(len(grid), p=grid.sampling_probability.to_numpy())]
            reproducible &= bool(row.cell_id == selected.cell_id and row.geometry.equals(selected.geometry))
        fires = gpd.read_parquet(folder / "fires.parquet")
        snapshot_valid &= bool(np.allclose(fires.radius_m, fires.time_min * cfg["spread_m_per_min"]))
        damage = pd.read_parquet(folder / "failures.parquet")
        per = raw.loc[raw.GEOID == geoid].set_index(["scenario_id", "time_min"])
        for _, row in damage.iterrows():
            record = per.loc[(row.scenario_id, row.time_min)]
            snapshot_valid &= (len(row.node_ids) == record.failed_nodes and len(row.edge_ids) == record.failed_edges)
        baseline = np.load(path(f"data/processed/grid1500/baseline_od/{geoid}.npz"))
        fixed_od_valid &= bool(per.baseline_od_count.eq(baseline["baseline_reachable"].sum()).all())
        square = static.loc[geoid].geometry
        local = path(f"data/processed/grid1500/networks/{geoid}")
        nodes = gpd.read_parquet(local / "nodes.parquet")
        edges = gpd.read_parquet(local / "edges.parquet")
        internal_paths_valid &= bool(shapely.covered_by(edges.geometry.array, square).all())
        internal_od_valid &= bool(np.array_equal(baseline["origin_ids"], baseline["destination_ids"]))
        internal_od_valid &= bool(np.isinf(np.diag(baseline["distances_m"])).all())
        internal_od_valid &= bool(nodes.loc[nodes.is_origin].geometry.covered_by(square).all())
        if position % 100 == 0:
            log(f"Validating saved communities: {position}/{raw.GEOID.nunique()}")
    check("weighted grid probabilities match configured classes", hazard_weights_valid)
    check("all saved ignition draws reproduce exactly", reproducible)
    check("saved fire radii and failure counts match metrics", snapshot_valid)
    check("baseline OD denominator fixed across runs and times", fixed_od_valid)
    check("all routing edges stay completely inside their study square", internal_paths_valid)
    check("OD endpoints are internal and self pairs are excluded", internal_od_valid)
    check("every research object is a full 1500 x 1500 m square",
          np.allclose(communities.geometry.area, 1500**2))
    weights = pd.read_parquet(path("data/processed/grid1500/units/census_area_weights.parquet"))
    check("Census area weights sum to one in every square",
          np.allclose(weights.groupby("grid_id").area_weight.sum(), 1))
    recalculated = (weights.source_density_km2 * weights.area_weight).groupby(weights.grid_id).sum()
    check("grid density matches area-weighted source Census density",
          np.allclose(communities.set_index("grid_id").loc[recalculated.index].population_density_km2,
                      recalculated, equal_nan=True))
    atomic_json(path("output/grid1500/summaries/validation.json"), {"checked_utc": utc_now(),
                "passed": not failures, "require_all": require_all, "checks": checks, "failures": failures})
    log(f"Validation: {len(checks) - len(failures)}/{len(checks)} passed")
    if failures:
        raise AssertionError("; ".join(failures))
    return checks
