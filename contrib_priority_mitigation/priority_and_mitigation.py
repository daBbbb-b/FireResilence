"""Priority groups and mitigation comparison: recompute the numbers in the README from the existing per-fire results.

Usage:
    python priority_and_mitigation.py            # a few seconds

Inputs:
    ../contrib_ignition_count/fire_results/fires_120min.csv  loss of each fire at 120 minutes (both fire models)
    fire_results/squares.csv                                  population of each square
    fire_results/mitigation_heldout.csv                       loss of each held-out fire under each option in the mitigation comparison
    fire_results/targets.csv                                  which group each of the 22 target squares belongs to
Depends only on numpy and pandas.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FIRES = HERE.parent / "contrib_ignition_count" / "fire_results" / "fires_120min.csv"
K = 32
CUTS = (0.01, 0.05)  # risk tiers: below 1%, 1-5%, above 5%
BOOT = 2000
SEED = 20261103
OPTIONS = {"A": "Protect the 10 chosen segments", "A5": "Protect the 5 chosen segments", "A-random": "Pick 10 segments at random",
           "B60": "Clear 60 m on both sides", "B30": "Clear 30 m on both sides"}


def per_square(fires: pd.DataFrame, squares: list[str]) -> list[np.ndarray]:
    """Per square: the loss of each of the first K ignitions (mean over the two winds)."""
    per_ign = fires[fires.ignition_rank <= K].groupby(["grid_id", "ignition_rank"]).loss_frac.mean()
    groups = {g: v.to_numpy(dtype=float) for g, v in per_ign.groupby(level=0)}
    return [groups[g] for g in squares]


def risk_class(score: np.ndarray) -> np.ndarray:
    return (score >= CUTS[0]).astype(int) + (score >= CUTS[1])


def priority_group(risk: np.ndarray, many_people: np.ndarray) -> np.ndarray:
    """1 = high risk, many people; 2 = high risk with few people, or medium risk with many people; 3 = medium risk, few people; 4 = low risk."""
    return np.select([risk == 2, risk == 1], [np.where(many_people, 1, 2), np.where(many_people, 2, 3)], 4)


def groups_and_stability(fires: pd.DataFrame, squares: pd.DataFrame, seed: int = SEED) -> dict:
    names = list(squares.grid_id)
    vec = per_square(fires, names)
    score = np.array([v.mean() for v in vec])
    pop = squares.population.to_numpy()
    many = pop >= np.median(pop)
    group = priority_group(risk_class(score), many)
    rng = np.random.default_rng(seed)
    draws = np.empty((BOOT, len(vec)))
    for i, v in enumerate(vec):
        draws[:, i] = v[rng.integers(0, len(v), size=(BOOT, len(v)))].mean(axis=1)
    same = priority_group(risk_class(draws), many) == group
    affected = score * pop
    table = pd.DataFrame({"group": group, "squares": 1, "population": pop, "expected_affected": affected})
    per_group = table.groupby("group").sum()
    per_group["share_expected_affected"] = per_group.expected_affected / affected.sum()
    return {"group": group, "per_group": per_group,
            "agreement_p10": float(np.percentile(same.mean(axis=1), 10)),
            "share_squares_hold_80": float((same.mean(axis=0) >= 0.80).mean())}


def mitigation_effect(heldout: pd.DataFrame, option: str, col: str = "loss_frac", seed: int = SEED) -> tuple[float, float, float]:
    """Loss reduction of an option relative to baseline (percentage points) and its 95% interval: resample the held-out ignitions within each square."""
    key = ["grid_id", "ignition_rank", "wind"]
    base = heldout[heldout.option == "baseline"].set_index(key)[col]
    alt = heldout[heldout.option == option].set_index(key)[col]
    diff = (base - alt.reindex(base.index)).dropna().groupby(level=[0, 1]).mean()
    groups = [v.to_numpy() for _, v in diff.groupby(level=0)]
    rng = np.random.default_rng(seed)
    draws = [np.mean([g[rng.integers(0, len(g), len(g))].mean() for g in groups]) for _ in range(BOOT)]
    point = np.mean([g.mean() for g in groups])
    return 100 * point, 100 * np.percentile(draws, 2.5), 100 * np.percentile(draws, 97.5)


def averted(heldout: pd.DataFrame, option: str, population: pd.Series) -> float:
    m = heldout.groupby(["option", "grid_id"]).loss_frac.mean()
    return float(((m["baseline"] - m[option]) * population.reindex(m["baseline"].index)).sum())


def main() -> None:
    fires = pd.read_csv(FIRES)
    squares = pd.read_csv(HERE / "fire_results" / "squares.csv")
    heldout = pd.read_csv(HERE / "fire_results" / "mitigation_heldout.csv")
    targets = pd.read_csv(HERE / "fire_results" / "targets.csv")
    pd.set_option("display.width", 160)
    for engine in ("elmfire", "simple_fire"):
        res = groups_and_stability(fires[fires.engine == engine], squares)
        print(f"\n== Priority groups: {engine}  (stay in original group after resampling: worst-10% case {res['agreement_p10']:.3f}, "
              f"share of squares staying in original group in 80%+ of resamples {res['share_squares_hold_80']:.3f})")
        print(res["per_group"].round(3).to_string())
    pop = targets.set_index("grid_id").population
    sets = {"T1 12 highest-risk squares": targets[targets.in_T1_high_risk].grid_id,
            "T2 12 most-people squares": targets[targets.in_T2_most_affected].grid_id,
            "Total 22 squares": targets.grid_id}
    for name, ids in sets.items():
        sub = heldout[heldout.grid_id.isin(ids)]
        base = sub[sub.option == "baseline"].groupby("grid_id").loss_frac.mean().mean()
        print(f"\n== Mitigation comparison: {name}  (original loss {100 * base:.1f}%)")
        for opt, label in OPTIONS.items():
            p, lo, hi = mitigation_effect(sub, opt)
            print(f"  {label:<32} loss reduction {p:5.2f} percentage points ({lo:5.2f} to {hi:5.2f})  "
                  f"people less affected {averted(sub, opt, pop):6.0f}")


if __name__ == "__main__":
    main()
