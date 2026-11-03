"""L5-EXPL-013: tier stability and what the square ranking tracks (exploratory, no new fires)."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
WINDS = ("diablo", "onshore")
TOP_FRACTION = 0.20
SEED = 20261103
A3_CUTS = (0.01, 0.05)
AGREE_BAR = 0.80
HOLD_BAR = 0.80
SPEARMAN_BAR = 0.90
JACCARD_BAR = 0.75


def load_fires(results_root: Path) -> pd.DataFrame:
    cols = ["grid_id", "ignition_rank", "wind_profile", "loss_frac", "cut_frac"]
    b = pd.read_csv(results_root / "line_b/fire_snapshot_metrics.csv", usecols=cols + ["snapshot_min"])
    b = b[b.snapshot_min == 120][cols].assign(engine="simple_fire")
    c = pd.read_csv(results_root / "line_c_k32/fire_level_120.csv", usecols=cols + ["variant"])
    c = c[c.variant == "W"][cols].assign(engine="elmfire")
    out = pd.concat([b, c], ignore_index=True)
    out = out[out.wind_profile.isin(WINDS)]
    return out.rename(columns={"wind_profile": "wind", "loss_frac": "loss", "cut_frac": "cut"})


def per_square(fires: pd.DataFrame, k: int, col: str, squares: list[str]) -> list[np.ndarray]:
    sub = fires[fires.ignition_rank <= k]
    per_ign = sub.groupby(["grid_id", "ignition_rank"])[col].mean()
    groups = {g: v.to_numpy(dtype=float) for g, v in per_ign.groupby(level=0)}
    return [groups[g] for g in squares]


def bootstrap(vectors: list[np.ndarray], boot: int, rng: np.random.Generator) -> np.ndarray:
    out = np.empty((boot, len(vectors)))
    for i, v in enumerate(vectors):
        out[:, i] = v[rng.integers(0, len(v), size=(boot, len(v)))].mean(axis=1)
    return out


def subsample(vectors: list[np.ndarray], k: int, draws: int, rng: np.random.Generator) -> np.ndarray:
    out = np.empty((draws, len(vectors)))
    for i, v in enumerate(vectors):
        if len(v) <= k:
            out[:, i] = v.mean()
            continue
        idx = np.argsort(rng.random((draws, len(v))), axis=1)[:, :k]
        out[:, i] = v[idx].mean(axis=1)
    return out


def t4_cuts(ref: np.ndarray) -> tuple[float, float]:
    pos = ref[ref > 0]
    c1, c2 = np.quantile(pos, [1 / 3, 2 / 3])
    return float(c1), float(c2)


def tier_t4(scores: np.ndarray, cuts: tuple[float, float]) -> np.ndarray:
    c1, c2 = cuts
    return np.where(scores > 0, 1 + (scores > c1) + (scores > c2), 0)


def tier_a3(scores: np.ndarray, cuts: tuple[float, float] = A3_CUTS) -> np.ndarray:
    return (scores >= cuts[0]).astype(int) + (scores >= cuts[1])


def tier_agreement(draw_tiers: np.ndarray, ref_tiers: np.ndarray) -> dict:
    same = draw_tiers == ref_tiers
    per_draw = same.mean(axis=1)
    hold = same.mean(axis=0)
    jump = (np.abs(draw_tiers - ref_tiers) >= 2).any(axis=1)
    res = {
        "tier_counts": {int(t): int((ref_tiers == t).sum()) for t in np.unique(ref_tiers)},
        "agreement_p10": float(np.percentile(per_draw, 10)),
        "agreement_median": float(np.median(per_draw)),
        "share_squares_hold_ge_0.80": float((hold >= HOLD_BAR).mean()),
        "share_draws_any_jump_ge_2": float(jump.mean()),
    }
    res["stable"] = bool(res["agreement_p10"] >= AGREE_BAR and res["share_squares_hold_ge_0.80"] >= HOLD_BAR)
    return res, hold


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def top_set(score: np.ndarray, size: int) -> np.ndarray:
    order = np.lexsort((np.arange(len(score)), -score))
    out = np.zeros(len(score), dtype=bool)
    out[order[:size]] = True
    return out


def jaccard(a: np.ndarray, b: np.ndarray) -> float:
    return float((a & b).sum() / (a | b).sum())


def rank_design(cov: pd.DataFrame) -> np.ndarray:
    return np.column_stack([np.ones(len(cov))] + [rankdata(cov[c]) for c in cov.columns])


def rank_residual(score: np.ndarray, design: np.ndarray) -> tuple[np.ndarray, float]:
    y = rankdata(score)
    beta, *_ = np.linalg.lstsq(design, y, rcond=None)
    resid = y - design @ beta
    r2 = 1 - (resid ** 2).sum() / ((y - y.mean()) ** 2).sum()
    return resid, float(r2)


def order_stability(draws: np.ndarray, ref: np.ndarray, size: int) -> dict:
    ref_top = top_set(ref, size)
    rho = np.array([spearman(d, ref) for d in draws])
    jac = np.array([jaccard(top_set(d, size), ref_top) for d in draws])
    return {"spearman_p10": float(np.nanpercentile(rho, 10)),
            "jaccard_p10": float(np.percentile(jac, 10)),
            "stable": bool(np.nanpercentile(rho, 10) >= SPEARMAN_BAR
                           and np.percentile(jac, 10) >= JACCARD_BAR)}


def covariates(results_root: Path, squares: list[str]) -> pd.DataFrame:
    man = pd.read_csv(results_root / "line_b/unit_manifest.csv").set_index("grid_id")
    units = pd.read_csv(results_root / "line_b/unit_summary.csv").set_index("grid_id")
    comp = pd.read_csv(results_root / "line_b/line_comparison_units.csv").set_index("grid_id")
    cov = pd.DataFrame(index=squares)
    cov["fuel_area_share"] = man.eligible_cells * 900.0 / man.square_area_m2
    cov["fhsz_high_plus_share"] = comp.fhsz_high_plus_share
    cov["exit_d0_mean_m"] = units.exit_d0_mean_m
    cov["log_origin_nodes"] = np.log(units.n_unit_nodes)
    if cov.isna().any().any():
        raise ValueError(f"missing covariates: {cov[cov.isna().any(axis=1)].index.tolist()}")
    return cov


def analyse_engine(fires: pd.DataFrame, cov: pd.DataFrame, ks: list[int], boot: int, seed: int) -> tuple[dict, pd.DataFrame]:
    squares = list(cov.index)
    size = math.ceil(TOP_FRACTION * len(squares))
    design_all = rank_design(cov)
    design_fuel = rank_design(cov[["fuel_area_share"]])
    out: dict = {"tiers": {}, "tiers_vs_k32": {}, "drivers": {}}
    holds = pd.DataFrame(index=squares)
    vec32 = {col: per_square(fires, 32, col, squares) for col in ("loss", "cut")}
    ref32 = np.array([v.mean() for v in vec32["loss"]])
    cuts32 = t4_cuts(ref32)
    holds["tier_t4_k32"] = tier_t4(ref32, cuts32)
    holds["tier_a3_k32"] = tier_a3(ref32)
    holds["score_k32"] = ref32
    for k in ks:
        rng = np.random.default_rng(seed)
        vec = per_square(fires, k, "loss", squares)
        ref = np.array([v.mean() for v in vec])
        draws = bootstrap(vec, boot, rng)
        cuts = t4_cuts(ref)
        t4, hold4 = tier_agreement(tier_t4(draws, cuts), tier_t4(ref, cuts))
        a3, hold3 = tier_agreement(tier_a3(draws), tier_a3(ref))
        out["tiers"][k] = {"t4_cuts": cuts, "T4": t4, "A3": a3,
                           "raw_order": order_stability(draws, ref, size)}
        holds[f"hold_t4_k{k}"] = hold4
        holds[f"hold_a3_k{k}"] = hold3
        if k < 32:
            sub = subsample(vec32["loss"], k, boot, np.random.default_rng(seed + k))
            out["tiers_vs_k32"][k] = {
                "T4": tier_agreement(tier_t4(sub, cuts32), tier_t4(ref32, cuts32))[0],
                "A3": tier_agreement(tier_a3(sub), tier_a3(ref32))[0],
            }
        if k in (16, 32):
            drv = {}
            for col in ("loss", "cut"):
                vc = per_square(fires, k, col, squares)
                refc = np.array([v.mean() for v in vc])
                dc = bootstrap(vc, boot, np.random.default_rng(seed + 1))
                resid, r2_all = rank_residual(refc, design_all)
                _, r2_fuel = rank_residual(refc, design_fuel)
                resid_draws = np.array([rank_residual(d, design_all)[0] for d in dc])
                drv[col] = {
                    "positive_squares": int((refc > 0).sum()),
                    "spearman_with": {c: spearman(refc, cov[c].to_numpy()) for c in cov.columns},
                    "r2_rank_fuel_only": r2_fuel,
                    "r2_rank_all_four": r2_all,
                    "raw_order": order_stability(dc, refc, size),
                    "residual_order": order_stability(resid_draws, resid, size),
                }
                if col == "loss":
                    holds[f"residual_rank_k{k}"] = rankdata(-resid, method="min")
            drv["spearman_loss_vs_cut"] = spearman(np.array([v.mean() for v in per_square(fires, k, "loss", squares)]),
                                                   np.array([v.mean() for v in per_square(fires, k, "cut", squares)]))
            out["drivers"][k] = drv
    return out, holds


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-root", type=Path, default=ROOT / "results")
    ap.add_argument("--out", type=Path, default=ROOT / "results/l5_tiers_drivers")
    ap.add_argument("--ks", type=int, nargs="+", default=[8, 10, 16, 32])
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    fires = load_fires(args.results_root)
    squares = sorted(fires.grid_id.unique())
    cov = covariates(args.results_root, squares)
    summary = {"entry": "L5-EXPL-013 (exploratory)", "boot": args.boot, "seed": args.seed,
               "squares": len(squares), "engines": {}}
    tables = []
    for engine, f in fires.groupby("engine"):
        res, holds = analyse_engine(f, cov, args.ks, args.boot, args.seed)
        summary["engines"][engine] = res
        tables.append(holds.assign(engine=engine))
    per_sq = pd.concat(tables).rename_axis("grid_id").reset_index().merge(
        cov.rename_axis("grid_id").reset_index(), on="grid_id")
    if {"elmfire", "simple_fire"} <= set(summary["engines"]) and 32 in args.ks:
        p = per_sq.pivot(index="grid_id", columns="engine")
        summary["cross_engine_post_hoc"] = {
            "note": "Added after the registered numbers were seen; not part of L5-EXPL-013's bars.",
            "spearman_score_k32": spearman(p["score_k32"].elmfire.to_numpy(), p["score_k32"].simple_fire.to_numpy()),
            "spearman_residual_k32": spearman(-p["residual_rank_k32"].elmfire.to_numpy(),
                                              -p["residual_rank_k32"].simple_fire.to_numpy()),
            "same_tier_t4_k32": float((p["tier_t4_k32"].elmfire == p["tier_t4_k32"].simple_fire).mean()),
            "same_tier_a3_k32": float((p["tier_a3_k32"].elmfire == p["tier_a3_k32"].simple_fire).mean()),
        }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=1))
    per_sq.to_csv(args.out / "square_tiers.csv", index=False, float_format="%.6f")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
