"""L4-METHOD-011 analysis: Line B stability, hypotheses and Line A/B comparison.

  python -m scripts.analyze_line_b

Reads results/line_b/fire_snapshot_metrics.csv (from scripts.run_line_b) and
the committed Line A outputs; writes tables and summaries into results/line_b/.
Conditional topological proxies only, not evacuation outcomes.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from scipy.stats import kendalltau, rankdata, spearmanr

from scripts.run_regional_panel import _atomic_csv, _atomic_json
from src.line_b import ENTROPY, K_PREFIXES, load_v2_square

ROOT = Path(__file__).resolve().parents[1]
V2_ASSETS = Path("D:/Projects/wildfire-grid1500-explorer/assets")
B_RESAMPLES = 2000
SPLITS = 200
PRIMARY_MIN = 120
SECONDARY_MIN = 60
TOP_FRACTION = 0.20
HIGH_CLASSES = ("High", "Very High")


def ignition_matrix(frame: pd.DataFrame, minute: int, column: str, k: int) -> dict[str, np.ndarray]:
    """Per unit: vector of ignition-level means (both winds paired) for ranks <= k."""
    sub = frame[(frame.snapshot_min == minute) & (frame.ignition_rank <= k)]
    out = {}
    for grid_id, g in sub.groupby("grid_id"):
        per = g.groupby("ignition_rank")[column].mean().sort_index()
        out[grid_id] = per.to_numpy(dtype=np.float64)
    return out


def scores_from(mats: dict[str, np.ndarray], units: list[str]) -> np.ndarray:
    return np.array([np.nanmean(mats[u]) for u in units])


def topk_set(score: np.ndarray, k: int) -> np.ndarray:
    order = np.lexsort((np.arange(len(score)), -score))  # ties by position, diagnostics only
    out = np.zeros(len(score), dtype=bool)
    out[order[:k]] = True
    return out


def spearman_vec(a: np.ndarray, b: np.ndarray) -> float:
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def stability(mats: dict[str, np.ndarray], units: list[str], rng: np.random.Generator) -> dict:
    n = len(units)
    k_top = math.ceil(TOP_FRACTION * n)
    full = scores_from(mats, units)
    full_top = topk_set(full, k_top)
    sorted_scores = np.sort(full)[::-1]
    boundary_tie = bool(k_top < n and sorted_scores[k_top - 1] == sorted_scores[k_top])
    n_pos = int((full > 0).sum())
    boot_s, boot_j = [], []
    freq = np.zeros(n)
    sizes = [len(mats[u]) for u in units]
    idx_cache = [rng.integers(0, s, size=(B_RESAMPLES, s)) for s in sizes]
    scores = np.empty((B_RESAMPLES, n))
    for i, u in enumerate(units):
        scores[:, i] = mats[u][idx_cache[i]].mean(axis=1)
    for b in range(B_RESAMPLES):
        boot_s.append(spearman_vec(scores[b], full))
        top = topk_set(scores[b], k_top)
        freq += top
        boot_j.append((top & full_top).sum() / (top | full_top).sum())
    freq /= B_RESAMPLES
    boot_s = np.array(boot_s)
    boot_j = np.array(boot_j)
    half_s, half_j = [], []
    for _ in range(SPLITS):
        a = np.empty(n)
        c = np.empty(n)
        for i, u in enumerate(units):
            perm = rng.permutation(len(mats[u]))
            h = max(1, len(perm) // 2)
            a[i] = mats[u][perm[:h]].mean()
            c[i] = mats[u][perm[h:2 * h] if len(perm) >= 2 * h else perm[h:]].mean() if len(perm) > 1 else a[i]
        half_s.append(spearman_vec(a, c))
        ta, tc = topk_set(a, k_top), topk_set(c, k_top)
        half_j.append((ta & tc).sum() / (ta | tc).sum())
    p = lambda x, q: float(np.nanpercentile(x, q))
    freq_ok = float((freq[full_top] >= 0.80).mean()) if full_top.any() else float("nan")
    gate = {
        "spearman_p10_ge_0.90": bool(p(boot_s, 10) >= 0.90),
        "topk_jaccard_p10_ge_0.75": bool(p(boot_j, 10) >= 0.75),
        "topk_freq_80pct_ge_0.80": bool(freq_ok >= 0.80),
        "positive_units_gt_k": bool(n_pos > k_top),
        "no_boundary_tie": not boundary_tie,
    }
    return {
        "n_units": n, "top_k": k_top, "n_positive": n_pos, "share_positive": n_pos / n,
        "boundary_tie": boundary_tie,
        "bootstrap_spearman_p10": p(boot_s, 10), "bootstrap_spearman_p50": p(boot_s, 50),
        "bootstrap_jaccard_p10": p(boot_j, 10), "bootstrap_jaccard_p50": p(boot_j, 50),
        "share_topk_with_freq_ge_0.80": freq_ok,
        "split_half_spearman_median": float(np.nanmedian(half_s)),
        "split_half_spearman_p10": p(half_s, 10),
        "split_half_jaccard_median": float(np.median(half_j)),
        "gate": gate, "gate_pass": bool(all(gate.values())),
    }


def variance_shares(frame: pd.DataFrame, minute: int, column: str, k: int) -> dict:
    sub = frame[(frame.snapshot_min == minute) & (frame.ignition_rank <= k)].dropna(subset=[column])
    if sub.empty:
        return {}
    total = ((sub[column] - sub[column].mean()) ** 2).sum()
    unit_mean = sub.groupby("grid_id")[column].transform("mean")
    within = ((sub[column] - unit_mean) ** 2).sum()
    ign_mean = sub.groupby(["grid_id", "ignition_rank"])[column].transform("mean")
    between_ign = ((ign_mean - unit_mean) ** 2).sum()
    return {
        "snapshot_min": minute, "k": k, "metric": column, "fires": int(len(sub)),
        "share_within_unit": float(within / total) if total > 0 else float("nan"),
        "share_between_units": float(1 - within / total) if total > 0 else float("nan"),
        "share_within_due_to_ignition": float(between_ign / within) if within > 0 else float("nan"),
    }


def load_squares(manifest: pd.DataFrame, assets: Path) -> gpd.GeoDataFrame:
    geoms = {g: load_v2_square(assets / f"{g}.js") for g in manifest.grid_id}
    return gpd.GeoDataFrame({"grid_id": list(geoms)}, geometry=list(geoms.values()), crs=26910)


def high_plus_union(data_root: Path):
    path = data_root / "processed/fhsz/berkeley_oakland_fhsz.gpkg"
    parts = []
    for layer in ("lra_2025_recommended", "sra_2024_effective"):
        frame = gpd.read_file(path, layer=layer).to_crs(26910)
        parts.append(frame[frame.FHSZ_Description.isin(HIGH_CLASSES)].geometry.union_all())
    return shapely.union_all(parts)


def line_a_bg_scores(results: Path) -> pd.DataFrame:
    s = np.load(results / "regional/scenario_bg_status.npz", allow_pickle=True)
    minutes = list(s["snapshot_minutes"])
    t = minutes.index(PRIMARY_MIN)
    status = s["status_codes"][:, t, :]
    base = s["baseline_accessible_mask"].astype(bool)
    lost = np.isin(status, (2, 3)) & base[None, :]
    cut = (status == 3) & base[None, :]
    frame = pd.DataFrame({
        "GEOID": [str(g) for g in s["geoids"]],
        "lineA_loss": np.where(base, lost.mean(axis=0), np.nan),
        "lineA_route_cut": np.where(base, cut.mean(axis=0), np.nan),
    })
    stress = pd.read_csv(results / "regional/standardized_stress_metrics.csv", dtype={"GEOID": str})
    stress = stress[(stress.nested_directions == 32) & (stress.snapshot_min == PRIMARY_MIN)
                    & (stress.status == "eligible")]
    frame = frame.merge(
        stress[["GEOID", "conditional_intact_route_cut_fraction", "origin_burned_fraction"]]
        .rename(columns={"conditional_intact_route_cut_fraction": "stress_route_cut",
                         "origin_burned_fraction": "stress_origin_burned"}),
        on="GEOID", how="left")
    return frame


def aggregate_to_squares(squares: gpd.GeoDataFrame, bgs: gpd.GeoDataFrame, scores: pd.DataFrame,
                         pop: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    rows = []
    bg = bgs.merge(scores, on="GEOID", how="left").merge(pop, on="GEOID", how="left")
    for _, sq in squares.iterrows():
        cover = 0.0
        acc = {c: [0.0, 0.0] for c in columns}
        population = 0.0
        for _, b in bg.iterrows():
            inter = shapely.intersection(sq.geometry, b.geometry)
            area = inter.area
            if area <= 0:
                continue
            cover += area
            population += float(b.population_full_bg) * area / b.geometry.area
            for c in columns:
                v = b[c]
                if np.isfinite(v):
                    acc[c][0] += area * v
                    acc[c][1] += area
        row = {"grid_id": sq.grid_id, "core_bg_coverage": cover / sq.geometry.area,
               "population_area_weighted": population}
        for c in columns:
            row[c] = acc[c][0] / acc[c][1] if acc[c][1] > 0 else float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


def compare(table: pd.DataFrame, columns: list[str], top_fraction: float) -> tuple[pd.DataFrame, dict]:
    sub = table.dropna(subset=columns).reset_index(drop=True)
    n = len(sub)
    k = math.ceil(top_fraction * n)
    rows = []
    tops = {c: topk_set(sub[c].to_numpy(), k) for c in columns}
    for i, a in enumerate(columns):
        for b in columns[i + 1:]:
            rho = spearmanr(sub[a], sub[b]).statistic
            tau = kendalltau(sub[a], sub[b]).statistic
            inter = int((tops[a] & tops[b]).sum())
            rows.append({"a": a, "b": b, "n_units": n, "spearman": rho, "kendall": tau,
                         "top_k": k, "top_k_overlap": inter,
                         "top_k_jaccard": inter / int((tops[a] | tops[b]).sum())})
    zero = {c: float((sub[c] == 0).mean()) for c in columns}
    return pd.DataFrame(rows), {"n_units": n, "top_k": k, "zero_share": zero}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--results-root", type=Path, default=ROOT / "results")
    parser.add_argument("--out", type=Path, default=ROOT / "results/line_b")
    parser.add_argument("--assets", type=Path, default=V2_ASSETS)
    args = parser.parse_args()
    out = args.out
    metrics = pd.read_csv(out / "fire_snapshot_metrics.csv")
    manifest = pd.read_csv(out / "unit_manifest.csv")
    metrics = metrics[metrics.n_baseline_accessible > 0]
    units = sorted(metrics.grid_id.unique())
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([ENTROPY, 99])))
    summary: dict = {"entropy": ENTROPY, "units_total_squares": int(len(manifest)),
                     "units_with_eligible_cells": int((manifest.eligible_cells > 0).sum()),
                     "units_supported": len(units)}

    # unit table at the primary snapshot
    rows = []
    for grid_id, g in metrics.groupby("grid_id"):
        row = {"grid_id": grid_id, "ignitions": int(g.ignition_rank.nunique()),
               "n_unit_nodes": int(g.n_unit_nodes.iloc[0]),
               "n_baseline_accessible": int(g.n_baseline_accessible.iloc[0])}
        for minute in (SECONDARY_MIN, PRIMARY_MIN):
            h = g[g.snapshot_min == minute]
            for k in K_PREFIXES:
                hk = h[h.ignition_rank <= k]
                row[f"loss_{minute}_k{k}"] = hk.loss_frac.mean()
            h32 = h
            row[f"burn_{minute}"] = h32.burn_frac.mean()
            row[f"cut_{minute}"] = h32.cut_frac.mean()
            row[f"cut_given_intact_{minute}"] = h32.cut_given_intact.mean()
            row[f"exit_ratio_{minute}"] = h32.exit_ratio_mean.mean()
            row[f"share_far_or_cut_{minute}"] = h32.share_far_or_cut.mean()
            row[f"strict_connectivity_{minute}"] = h32.strict_connectivity.mean()
            row[f"strict_efficiency_{minute}"] = h32.strict_efficiency.mean()
        row["exit_d0_mean_m"] = g.exit_d0_mean_m.iloc[0]
        rows.append(row)
    unit_table = pd.DataFrame(rows)

    # rank stability by K and snapshot
    stab = {}
    for minute, ks in ((PRIMARY_MIN, K_PREFIXES), (SECONDARY_MIN, (32,))):
        for k in ks:
            mats = ignition_matrix(metrics, minute, "loss_frac", k)
            stab[f"{minute}min_k{k}"] = stability(mats, units, rng)
    summary["rank_stability"] = stab
    passing = [k for k in K_PREFIXES if stab[f"{PRIMARY_MIN}min_k{k}"]["gate_pass"]]
    summary["smallest_passing_k"] = passing[0] if passing else None

    # resilience-only (intact-origin route cut) stability, K=32, 120 min; units with data only
    mats_cut = ignition_matrix(metrics, PRIMARY_MIN, "cut_frac", 32)
    summary["rank_stability_route_cut_only_k32_120"] = stability(mats_cut, units, rng)

    # variance decomposition (V2-audit style)
    var_rows = []
    for k in (10, 32):
        for minute in (30, 60, 90, 120):
            for column in ("loss_frac", "strict_connectivity", "burn_frac"):
                v = variance_shares(metrics, minute, column, k)
                if v:
                    var_rows.append(v)
    variance = pd.DataFrame(var_rows)

    # hypotheses
    h120 = metrics[(metrics.snapshot_min == PRIMARY_MIN)]
    loss_by_unit = h120.groupby("grid_id").loss_frac.mean()
    burn_total = h120.burn_frac.sum()
    cut_total = h120.cut_frac.sum()
    unit_table["one_minus_strict_connectivity_120"] = 1 - unit_table.strict_connectivity_120
    rho_c = spearmanr(unit_table.one_minus_strict_connectivity_120, unit_table.loss_120_k32,
                      nan_policy="omit").statistic
    summary["hypotheses"] = {
        "H-B1_positive_units_share_k32_120": float((loss_by_unit > 0).mean()),
        "H-B1_lineA_reference_positive_bg_share": 29 / 453,
        "H-B2_burn_share_of_modeled_loss_120": float(burn_total / (burn_total + cut_total))
        if burn_total + cut_total > 0 else None,
        "H-B3_spearman_strict_loss_vs_regional_loss_k32_120": float(rho_c),
        "H-B3_below_0.9": bool(rho_c < 0.9),
    }
    summary["exit_distance_120"] = {
        "mean_exit_d0_m": float(unit_table.exit_d0_mean_m.mean()),
        "median_unit_mean_ratio_among_reachable": float(unit_table.exit_ratio_120.median()),
        "median_share_far_or_cut": float(unit_table.share_far_or_cut_120.median()),
        "units_with_any_far_or_cut": int((unit_table.share_far_or_cut_120 > 0).sum()),
    }

    # line comparison on common squares
    squares = load_squares(manifest, args.assets)
    bgs = gpd.read_file(args.data_root / "processed/tiger2024/berkeley_oakland_units.gpkg",
                        layer="block_groups")
    bgs = bgs[bgs.is_core].merge(
        pd.read_csv(args.results_root / "regional/origin_access.csv", dtype={"GEOID": str})
        [["GEOID", "population_full_bg"]], on="GEOID")
    scores = line_a_bg_scores(args.results_root)
    agg = aggregate_to_squares(squares, bgs[["GEOID", "geometry"]],
                               scores, bgs[["GEOID", "population_full_bg"]],
                               ["lineA_loss", "lineA_route_cut", "stress_route_cut"])
    high = high_plus_union(args.data_root)
    agg["fhsz_high_plus_share"] = [
        shapely.intersection(g, high).area / g.area for g in squares.geometry]
    table = agg.merge(unit_table[["grid_id", "loss_120_k10", "loss_120_k32", "cut_given_intact_120",
                                  "share_far_or_cut_120", "strict_connectivity_120"]],
                      on="grid_id", how="left")
    table["lineB_strict_loss_120"] = 1 - table.strict_connectivity_120
    table = table.rename(columns={"loss_120_k10": "lineB_loss_k10", "loss_120_k32": "lineB_loss_k32",
                                  "cut_given_intact_120": "lineB_cut_given_intact"})
    table = table.drop(columns=["strict_connectivity_120"])
    common = table[table.core_bg_coverage >= 0.5]
    cols = ["lineB_loss_k32", "lineB_loss_k10", "lineA_loss", "stress_route_cut", "fhsz_high_plus_share"]
    comp, comp_meta = compare(common, cols, TOP_FRACTION)
    cols_strict = ["lineB_loss_k32", "lineB_strict_loss_120", "lineA_loss"]
    comp2, comp2_meta = compare(common, cols_strict, TOP_FRACTION)
    summary["line_comparison"] = {"common_units_core_coverage_ge_0.5": int(len(common)),
                                  "primary": comp_meta, "strict_reference": comp2_meta}
    # exploratory, decided after the registered results were seen: what do the Line B ranks track?
    expl = unit_table[["grid_id", "loss_120_k32", "cut_120", "exit_d0_mean_m"]].merge(
        table[["grid_id", "fhsz_high_plus_share"]], on="grid_id").merge(
        manifest[["grid_id", "eligible_cells", "square_area_m2"]], on="grid_id")
    expl["fuel_area_share"] = expl.eligible_cells * 900.0 / expl.square_area_m2
    summary["exploratory_post_result"] = {
        f"spearman_{y}_vs_{x}": float(spearmanr(expl[y], expl[x], nan_policy="omit").statistic)
        for y in ("loss_120_k32", "cut_120")
        for x in ("fuel_area_share", "fhsz_high_plus_share", "exit_d0_mean_m")
    }
    summary["exploratory_post_result"]["note"] = (
        "Decided after the registered results; exploratory, not part of L4-METHOD-011.")
    # line A stability on the same squares is not defined (BG level); report Line A BG gate for context
    summary["lineA_reference"] = {"bg_positive": 29, "bg_eligible": 453, "bg_gate_pass": False}

    _atomic_csv(out / "unit_summary.csv", unit_table)
    _atomic_csv(out / "variance_decomposition.csv", variance)
    _atomic_csv(out / "line_comparison_units.csv", table)
    _atomic_csv(out / "line_comparison_pairs.csv", pd.concat([comp.assign(set="primary"),
                                                              comp2.assign(set="strict_reference")]))
    _atomic_json(out / "line_b_summary.json", summary)
    print(json.dumps({k: summary[k] for k in ("units_supported", "smallest_passing_k", "hypotheses")}, indent=1))


if __name__ == "__main__":
    main()
