"""L5-EXPL-014: risk x population priority groups (exploratory, no new fires)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.analyze_tiers_drivers import SEED, bootstrap, load_fires, per_square, tier_a3, tier_agreement

ROOT = Path(__file__).resolve().parents[1]
V2_ASSETS = Path("D:/Projects/wildfire-grid1500-explorer/assets")
K = 32
GROUP_NAMES = {1: "P1 high risk, many people", 2: "P2 high risk few people / medium risk many people",
               3: "P3 medium risk, few people", 4: "P4 low risk"}


def priority_group(risk_class: np.ndarray, high_pop: np.ndarray) -> np.ndarray:
    return np.select([risk_class == 2, risk_class == 1], [np.where(high_pop, 1, 2), np.where(high_pop, 2, 3)], 4)


def population(results_root: Path, squares: list[str]) -> pd.DataFrame:
    comp = pd.read_csv(results_root / "line_b/line_comparison_units.csv").set_index("grid_id")
    pop = comp.loc[squares, ["population_area_weighted", "core_bg_coverage"]].rename(
        columns={"population_area_weighted": "population"})
    if pop.population.isna().any():
        raise ValueError("missing population")
    return pop


def analyse(fires: pd.DataFrame, pop: pd.DataFrame, boot: int, seed: int) -> tuple[dict, pd.DataFrame]:
    squares = list(pop.index)
    vec = per_square(fires, K, "loss", squares)
    score = np.array([v.mean() for v in vec])
    high_pop = pop.population.to_numpy() >= np.median(pop.population)
    risk = tier_a3(score)
    group = priority_group(risk, high_pop)
    draws = bootstrap(vec, boot, np.random.default_rng(seed))
    stab, hold = tier_agreement(priority_group(tier_a3(draws), high_pop), group)
    affected = score * pop.population.to_numpy()
    table = pd.DataFrame({"grid_id": squares, "score": score, "risk_class": risk,
                          "population": pop.population.to_numpy(), "high_population": high_pop,
                          "group": group, "expected_affected": affected, "hold_share": hold,
                          "core_bg_coverage": pop.core_bg_coverage.to_numpy()})
    groups = {}
    for g in (1, 2, 3, 4):
        m = group == g
        groups[f"P{g}"] = {"squares": int(m.sum()), "population": float(pop.population.to_numpy()[m].sum()),
                           "expected_affected": float(affected[m].sum()),
                           "share_expected_affected": float(affected[m].sum() / affected.sum()),
                           "squares_hold_ge_0.80": int((hold[m] >= 0.80).sum())}
    res = {"population_median": float(np.median(pop.population)), "groups": groups,
           "expected_affected_total": float(affected.sum()),
           "stability": {k: v for k, v in stab.items()
                         if k not in ("tier_counts", "share_draws_any_jump_ge_2")}}
    return res, table


def draw_map(tables: dict[str, pd.DataFrame], assets: Path, path: Path) -> None:
    import geopandas as gpd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from src.line_b import load_v2_square

    colors = {1: "#b2182b", 2: "#ef8a62", 3: "#fddbc7", 4: "#e0e0e0"}
    fig, axes = plt.subplots(1, len(tables), figsize=(6 * len(tables), 7))
    for ax, (engine, t) in zip(np.atleast_1d(axes), tables.items()):
        geo = gpd.GeoDataFrame(t, geometry=[load_v2_square(assets / f"{g}.js") for g in t.grid_id], crs=26910)
        geo.plot(ax=ax, color=[colors[g] for g in geo.group], edgecolor="white", linewidth=0.6)
        unstable = geo[geo.hold_share < 0.80]
        unstable.boundary.plot(ax=ax, color="black", linewidth=1.2, linestyle="--")
        ax.set_title(engine)
        ax.set_axis_off()
    handles = [Patch(color=colors[g], label=GROUP_NAMES[g]) for g in colors]
    handles.append(Patch(facecolor="none", edgecolor="black", linestyle="--", label="group held in < 80% of draws"))
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False)
    fig.suptitle("Modeled priority groups (120 min, reference winds, 32 ignitions per square); not a forecast")
    fig.tight_layout(rect=(0, 0.08, 1, 0.96))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-root", type=Path, default=ROOT / "results")
    ap.add_argument("--out", type=Path, default=ROOT / "results/l5_priority_groups")
    ap.add_argument("--assets", type=Path, default=V2_ASSETS)
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--no-map", action="store_true")
    args = ap.parse_args()
    fires = load_fires(args.results_root)
    squares = sorted(fires.grid_id.unique())
    pop = population(args.results_root, squares)
    summary = {"entry": "L5-EXPL-014 (exploratory)", "k": K, "boot": args.boot, "seed": args.seed, "engines": {}}
    tables = {}
    for engine in ("elmfire", "simple_fire"):
        res, table = analyse(fires[fires.engine == engine], pop, args.boot, args.seed)
        summary["engines"][engine] = res
        tables[engine] = table
    a, b = tables["elmfire"], tables["simple_fire"]
    summary["same_group_elmfire_vs_simple_fire"] = float((a.group.to_numpy() == b.group.to_numpy()).mean())
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=1))
    pd.concat([t.assign(engine=e) for e, t in tables.items()]).to_csv(
        args.out / "priority_groups.csv", index=False, float_format="%.6f")
    if not args.no_map:
        draw_map(tables, args.assets, args.out / "priority_groups_map.png")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
