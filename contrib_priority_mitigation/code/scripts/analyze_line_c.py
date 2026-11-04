"""L5-METHOD-012 analysis: Line C (ELMFIRE) fire size, road contact, rank gate and hypotheses.

  python -m scripts.analyze_line_c --ranks 1-8

Reads results/line_c/fire_snapshot_metrics_W.csv (and _V.csv when present) from
scripts.run_line_c and the committed Line B outputs; writes tables and a summary
into results/line_c/. Conditional model output, not an evacuation result.
"""

from __future__ import annotations

import argparse
import json
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr

from scripts.analyze_line_b import ignition_matrix, scores_from, stability, variance_shares
from scripts.run_line_b import RATE_M_MIN
from scripts.run_regional_panel import _atomic_csv, _atomic_json, _load_regional_inputs
from src.fire_arrival import fire_arrival
from src.line_b import ENTROPY

ROOT = Path(__file__).resolve().parents[1]
MIN = 120
SETS = {  # name -> winds averaged per ignition (reference set matches Line B's pairing)
    "reference_pair": ["diablo", "onshore"],
    "diablo": ["diablo"],
    "onshore": ["onshore"],
    "stress_diablo_extreme": ["diablo_extreme"],
}
BOOT = 2000


_PX: dict = {}


def _proxy_one(task):
    grid_id, ign, wind = task
    inputs, grid = _PX["inputs"], _PX["grid"]
    fire = fire_arrival(
        inputs["elevation"], inputs["fuel"], inputs["inside"], int(ign["row"]), int(ign["col"]),
        wind_bearing_deg=float(wind["downwind_bearing_grid_deg"]), wind_k=float(wind["wind_k"]),
        reference_rate_m_min=RATE_M_MIN, first_x_center_m=float(grid["first_x_center_m"]),
        first_y_center_m=float(grid["first_y_center_m"]), cell_size_m=float(grid["cell_size_m"]),
        crs_epsg=int(grid["crs_epsg"]))
    return {"grid_id": grid_id, "ignition_rank": ign["rank"], "wind_profile": wind["name"],
            "proxy_cells_120": int((fire.arrival_minutes <= MIN).sum())}


def proxy_sizes(results: Path, data_root: Path, index: Path, ranks: set[int], cache: Path,
                workers: int = 1) -> pd.DataFrame:
    """Line A proxy burned-cell count at 120 min for the same ignitions and its two winds (cached per rank)."""
    have = pd.read_csv(cache) if cache.is_file() else pd.DataFrame(
        columns=["grid_id", "ignition_rank", "wind_profile", "proxy_cells_120"])
    missing = ranks - set(have.ignition_rank.unique())
    if not missing:
        return have
    inputs = _load_regional_inputs(data_root, results, index)
    manifest = json.loads((results / "line_b/ignition_manifest.json").read_text(encoding="utf-8"))
    winds = manifest["wind_profiles"]
    _PX.update(inputs=inputs, grid=inputs["grid"])
    tasks = [(g, ign, wind) for g, ignitions in manifest["ignitions"].items() for ign in ignitions
             if ign["rank"] in missing for wind in winds]
    if workers > 1:
        with Pool(workers) as pool:  # fork: the loaded inputs are inherited, not pickled
            rows = pool.map(_proxy_one, tasks, chunksize=20)
    else:
        rows = [_proxy_one(t) for t in tasks]
    frame = pd.concat([have, pd.DataFrame(rows)], ignore_index=True)
    _atomic_csv(cache, frame)
    return frame


def unit_scores(frame: pd.DataFrame, winds: list[str], column: str, k: int) -> tuple[list[str], dict, np.ndarray]:
    sub = frame[frame.wind_profile.isin(winds)]
    mats = ignition_matrix(sub, MIN, column, k)
    units = sorted(mats)
    return units, mats, scores_from(mats, units)


def paired_boot(values: np.ndarray, groups: np.ndarray, rng: np.random.Generator) -> list[float]:
    """Mean and 95% CI of fire-level values, resampling squares (the clustering unit)."""
    ids = np.unique(groups)
    per = [values[groups == g] for g in ids]
    means = []
    for _ in range(BOOT):
        pick = rng.integers(0, len(ids), len(ids))
        means.append(np.concatenate([per[i] for i in pick]).mean())
    return [float(values.mean()), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", type=Path, default=ROOT / "results")
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--index", type=Path, default=ROOT / "temp/road_exposure_index.npz")
    parser.add_argument("--out", type=Path, default=ROOT / "results/line_c")
    parser.add_argument("--ranks", default="1-8")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    lo, hi = args.ranks.split("-")
    ranks = set(range(int(lo), int(hi) + 1))
    k = int(hi)
    out = args.out
    w = pd.read_csv(out / "fire_snapshot_metrics_W.csv")
    w = w[w.ignition_rank.isin(ranks)]
    b = pd.read_csv(args.results_root / "line_b/fire_snapshot_metrics.csv")
    b = b[b.ignition_rank.isin(ranks)]
    proxy = proxy_sizes(args.results_root, args.data_root, args.index, ranks, out / "proxy_fire_size.csv", args.workers)
    summary: dict = {"method": "L5-METHOD-012", "primary_minute": MIN, "k": k, "ranks": sorted(ranks)}

    fires = w[w.snapshot_min == MIN].copy()
    keys = ["grid_id", "ignition_rank", "wind_profile"]
    fires = fires.merge(proxy, on=keys, how="left").merge(
        b[b.snapshot_min == MIN][keys + ["loss_frac", "burn_frac", "cut_frac"]].rename(
            columns={"loss_frac": "lineb_loss", "burn_frac": "lineb_burn", "cut_frac": "lineb_cut"}),
        on=keys, how="left")
    v_path = out / "fire_snapshot_metrics_V.csv"
    if v_path.is_file():
        v = pd.read_csv(v_path)
        v = v[(v.snapshot_min == MIN) & v.ignition_rank.isin(ranks)]
        fires = fires.merge(v[keys + ["loss_frac", "fire_cells_reached"]].rename(
            columns={"loss_frac": "v_loss", "fire_cells_reached": "v_cells"}), on=keys, how="left")
    l_path = out / "fire_snapshot_metrics_L.csv"
    if l_path.is_file():
        lf = pd.read_csv(l_path)
        lf = lf[(lf.snapshot_min == MIN) & lf.ignition_rank.isin(ranks)]
        fires = fires.merge(lf[keys + ["loss_frac", "fire_cells_reached"]].rename(
            columns={"loss_frac": "l_loss", "fire_cells_reached": "l_cells"}), on=keys, how="left")
    _atomic_csv(out / "fire_level_120.csv", fires, float_format="%.8f")

    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([ENTROPY, 12])))
    # fire size and contact by scenario
    sizes = {}
    for wind, g in fires.groupby("wind_profile"):
        entry = {
            "fires": int(len(g)), "not_ignited_share": float((~g.ignited).mean()),
            "cells_median": float(g.fire_cells_reached.median()), "cells_mean": float(g.fire_cells_reached.mean()),
            "cells_p90": float(g.fire_cells_reached.quantile(0.9)), "cells_max": int(g.fire_cells_reached.max()),
            "share_with_urban_cell": float((g.urban_cells_reached > 0).mean()),
            "urban_cells_mean": float(g.urban_cells_reached.mean()),
            "share_fires_loss_gt0": float((g.loss_frac > 0).mean()),
            "mean_loss": float(g.loss_frac.mean()), "mean_burn": float(g.burn_frac.mean()),
            "mean_cut": float(g.cut_frac.mean()), "mean_loss_old_index": float(g.old_loss_frac.mean()),
            "share_fires_loss_gt0_old_index": float((g.old_loss_frac > 0).mean()),
        }
        if "proxy_cells_120" in g and wind in ("diablo", "onshore"):
            m = g.dropna(subset=["proxy_cells_120"])
            entry["h_c1_share_elmfire_fewer_cells_than_proxy"] = float(
                (m.fire_cells_reached < m.proxy_cells_120).mean())
            entry["proxy_cells_median"] = float(m.proxy_cells_120.median())
            entry["lineb_mean_loss_same_fires"] = float(m.lineb_loss.mean())
        sizes[wind] = entry
    summary["fire_level"] = sizes

    # rank gate, positives and comparison with Line B
    sets = {}
    b_units, b_mats, b_scores = unit_scores(b, ["diablo", "onshore"], "loss_frac", k)
    b_pos = int((b_scores > 0).sum())
    for i, (name, winds) in enumerate(SETS.items()):
        units, mats, scores = unit_scores(w, winds, "loss_frac", k)
        if not units:
            continue
        gate = stability(mats, units, np.random.Generator(np.random.PCG64(np.random.SeedSequence([ENTROPY, 12, i]))))
        entry = {"winds": winds, "k": k, **gate, "variance": variance_shares(
            w[w.wind_profile.isin(winds)], MIN, "loss_frac", k)}
        common = sorted(set(units) & set(b_units))
        if len(common) > 2 and name in ("reference_pair", "diablo", "onshore"):
            _, _, bs = unit_scores(b, winds, "loss_frac", k)
            bu = dict(zip(sorted(ignition_matrix(b[b.wind_profile.isin(winds)], MIN, "loss_frac", k)), bs))
            cs = dict(zip(units, scores))
            x = np.array([cs[u] for u in common])
            y = np.array([bu[u] for u in common])
            rho = spearmanr(x, y)[0] if x.std() > 0 and y.std() > 0 else float("nan")
            tau = kendalltau(x, y)[0] if x.std() > 0 and y.std() > 0 else float("nan")
            entry["vs_line_b"] = {"units": len(common), "spearman": float(rho), "kendall": float(tau),
                                  "line_b_positive_units": int((y > 0).sum()),
                                  "line_c_positive_units": int((x > 0).sum())}
        sets[name] = entry
    summary["sets"] = sets
    summary["line_b_reference_positive_units_k"] = b_pos

    # H-C3: building model vs no building model, paired fires
    if "v_loss" in fires:
        pairs = {}
        for wind, g in fires.dropna(subset=["v_loss"]).groupby("wind_profile"):
            diff = (g.loss_frac - g.v_loss).to_numpy()
            pairs[wind] = {"fires": int(len(g)), "mean_diff_pp": [100 * v for v in
                                                                  paired_boot(diff, g.grid_id.to_numpy(), rng)],
                           "mean_cells_w": float(g.fire_cells_reached.mean()), "mean_cells_v": float(g.v_cells.mean())}
        summary["h_c3_w_minus_v"] = pairs
    if "l_loss" in fires:  # post-hoc decomposition of W-V: building model (W-L) and landscape/numerics (L-V)
        parts = {}
        for wind, g in fires.dropna(subset=["l_loss", "v_loss"]).groupby("wind_profile"):
            ids = g.grid_id.to_numpy()
            parts[wind] = {
                "fires": int(len(g)),
                "w_minus_l_pp": [100 * v for v in paired_boot((g.loss_frac - g.l_loss).to_numpy(), ids, rng)],
                "l_minus_v_pp": [100 * v for v in paired_boot((g.l_loss - g.v_loss).to_numpy(), ids, rng)],
                "mean_cells_w": float(g.fire_cells_reached.mean()), "mean_cells_l": float(g.l_cells.mean()),
                "mean_cells_v": float(g.v_cells.mean())}
        summary["h_c3_decomposition_post_hoc"] = parts
    _atomic_json(out / "line_c_summary.json", summary)

    # unit table for the report
    cols = {}
    for name, winds in SETS.items():
        units, _, scores = unit_scores(w, winds, "loss_frac", k)
        if units:
            cols[name] = pd.Series(scores, index=units)
    table = pd.DataFrame(cols)
    table["line_b_reference_pair"] = pd.Series(b_scores, index=b_units)
    _atomic_csv(out / "unit_scores_k.csv", table.rename_axis("grid_id").reset_index(), float_format="%.8f")
    print(json.dumps(summary, indent=2)[:6000])


if __name__ == "__main__":
    main()
