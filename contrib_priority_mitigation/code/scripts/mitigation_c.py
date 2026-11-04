"""L5-METHOD-015: road protection versus roadside fuel clearing on ELMFIRE fires.

  python -m scripts.mitigation_c select   --work ~/wf/work --workers 12
  python -m scripts.mitigation_c evaluate --work ~/wf/work --workers 12
  python -m scripts.mitigation_c analyze

select: target squares and greedy corridors from design fires (ranks 1-16), plus the
cells within 30 m and 60 m of the chosen corridors (for the fuel-clearing runs).
evaluate: held-out fires (ranks 17-32) under baseline, A, A5, A-random, B30 and B60.
analyze: paired bootstrap effects. Model-conditional, idealized interventions.
"""

from __future__ import annotations

import argparse
import json
from multiprocessing import Pool
from pathlib import Path
import time

import numpy as np
import pandas as pd
import shapely

from scripts.run_regional_panel import _load_regional_inputs
from src.line_b import build_network_arrays, build_unit_baseline, exit_distances, load_v2_square, unit_nodes
from src.road_exposure import _edge_geometry, exposure_times, load_road_exposure_index

ROOT = Path(__file__).resolve().parents[1]
V2_ASSETS = Path("D:/Projects/wildfire-grid1500-explorer/assets")
WINDS = ("diablo", "onshore")
DESIGN = range(1, 17)
HELDOUT = range(17, 33)
MINUTE = 120.0
N_TARGET = 12
MIN_IGNITIONS = 24
TOP_CANDIDATES = 40
BUDGET = 10
BUDGET_SMALL = 5
RANDOM_SETS = 20
WIDTHS = (30, 60)
SEED = 20261103
BOOT = 2000
_S: dict = {}


def choose_targets(fire_level: pd.DataFrame, population: pd.Series, n_ign: dict[str, int],
                   n: int = N_TARGET) -> dict[str, list[str]]:
    f = fire_level[(fire_level.variant == "W") & fire_level.wind_profile.isin(WINDS)
                   & fire_level.ignition_rank.isin(DESIGN)]
    score = f.groupby("grid_id").loss_frac.mean()
    score = score[[g for g in score.index if n_ign.get(g, 0) >= MIN_IGNITIONS]]
    expected = score * population.reindex(score.index)
    order = lambda s: sorted(s.index, key=lambda g: (-s[g], g))[:n]  # noqa: E731
    t1, t2 = order(score), order(expected)
    return {"T1": t1, "T2": t2, "union": sorted(set(t1) | set(t2))}


def corridors_of(net, unit_node_positions: np.ndarray) -> dict[tuple[int, int], np.ndarray]:
    inside = np.zeros(len(net.node_ids), dtype=bool)
    inside[unit_node_positions] = True
    touch = np.flatnonzero(inside[net.src] | inside[net.dst])
    out: dict[tuple[int, int], list[int]] = {}
    for a in touch.tolist():
        u, v = int(net.src[a]), int(net.dst[a])
        if u == v:
            continue
        out.setdefault((min(u, v), max(u, v)), []).append(a)
    return {k: np.asarray(v, dtype=np.int64) for k, v in out.items()}


def loss_parts(net, base, fe: np.ndarray, fn: np.ndarray) -> tuple[float, float]:
    d1 = exit_distances(net, fe, fn)[base.unit.nodes]
    n0 = int(base.access0.sum())
    failed_here = fn[base.unit.nodes]
    burned = int((base.access0 & failed_here).sum())
    cut = int((base.access0 & ~failed_here & ~np.isfinite(d1)).sum())
    return burned / n0, cut / n0


def protect(fe, fn, corridors, keys):
    fe, fn = fe.copy(), fn.copy()
    for k in keys:
        fe[corridors[k]] = False
        fn[list(k)] = False
    return fe, fn


def failure_masks(arrival_path: Path):
    arrival = np.load(arrival_path)["arrival_min"].astype(np.float64)
    t = exposure_times(_S["all_index"], arrival)
    return t.edge_arrival_min <= MINUTE, t.node_arrival_min <= MINUTE


def _init(data_root, results_root, index_path, all_index_path, assets, arrivals):
    inputs = _load_regional_inputs(Path(data_root), Path(results_root), Path(index_path))
    _S["graph"], _S["index"] = inputs["graph"], inputs["index"]
    _S["net"] = build_network_arrays(inputs["graph"], inputs["index"], inputs["exits"])
    _S["all_index"] = load_road_exposure_index(Path(all_index_path))
    _S["grid"], _S["shape"] = inputs["grid"], inputs["fuel"].shape
    _S["assets"], _S["arrivals"] = Path(assets), Path(arrivals)


def _unit(grid_id):
    square = load_v2_square(_S["assets"] / f"{grid_id}.js")
    unit = unit_nodes(_S["net"], _S["graph"], _S["index"], square, grid_id)
    return unit, build_unit_baseline(_S["net"], unit)


def _fires(grid_id, ranks, variant):
    out = []
    for r in ranks:
        for w in WINDS:
            p = _S["arrivals"] / f"{grid_id}_r{r:02d}_{w}_{variant}.npz"
            if p.is_file():
                out.append((r, w, *failure_masks(p)))
    return out


def treatment_cells(geoms: list, width: float) -> np.ndarray:
    g = _S["grid"]
    nrow, ncol = _S["shape"]
    geom = shapely.union_all(geoms)
    minx, miny, maxx, maxy = geom.buffer(width).bounds
    c0 = max(0, int(np.floor((minx - g["first_x_center_m"]) / g["cell_size_m"])))
    c1 = min(ncol - 1, int(np.ceil((maxx - g["first_x_center_m"]) / g["cell_size_m"])))
    r0 = max(0, int(np.floor((g["first_y_center_m"] - maxy) / g["cell_size_m"])))
    r1 = min(nrow - 1, int(np.ceil((g["first_y_center_m"] - miny) / g["cell_size_m"])))
    rows, cols = np.mgrid[r0:r1 + 1, c0:c1 + 1]
    x = g["first_x_center_m"] + cols.ravel() * g["cell_size_m"]
    y = g["first_y_center_m"] - rows.ravel() * g["cell_size_m"]
    hit = shapely.dwithin(geom, shapely.points(x, y), width)
    return (rows.ravel()[hit] * ncol + cols.ravel()[hit]).astype(np.int64)


def select_square(grid_id):
    net = _S["net"]
    unit, base = _unit(grid_id)
    corridors = corridors_of(net, unit.nodes)
    design = _fires(grid_id, DESIGN, "W")
    count = {k: sum(bool(fe[a].any() or fn[k[0]] or fn[k[1]]) for _, _, fe, fn in design)
             for k, a in corridors.items()}
    candidates = sorted((k for k in corridors if count[k] > 0), key=lambda k: (-count[k], k))
    pool = candidates[:TOP_CANDIDATES]

    def design_loss(keys):
        parts = [loss_parts(net, base, *protect(fe, fn, corridors, keys)) for _, _, fe, fn in design]
        return float(np.mean([b + c for b, c in parts]))

    chosen: list[tuple[int, int]] = []
    trace = [design_loss([])]
    while len(chosen) < min(BUDGET, len(pool)):
        best = min((k for k in pool if k not in chosen), key=lambda k: (design_loss(chosen + [k]), k))
        chosen.append(best)
        trace.append(design_loss(chosen))
    geoms = []
    for k in chosen:
        geoms += [shapely.Point(net.x[k[0]], net.y[k[0]]), shapely.Point(net.x[k[1]], net.y[k[1]])]
        for a in corridors[k]:
            geoms.append(_edge_geometry(_S["graph"], _S["index"].edge_ids[int(a)])[0])
    cells = {str(w): treatment_cells(geoms, w).tolist() for w in WIDTHS} if geoms else {str(w): [] for w in WIDTHS}
    return {"grid_id": grid_id, "design_fires": len(design), "candidates": len(candidates),
            "chosen": [list(k) for k in chosen], "design_loss_trace": trace,
            "candidate_keys": [list(k) for k in candidates],
            "chosen_node_ids": [[str(net.node_ids[k[0]]), str(net.node_ids[k[1]])] for k in chosen],
            "treatment_cells": cells}


def evaluate_square(task):
    grid_id, sel = task
    net = _S["net"]
    unit, base = _unit(grid_id)
    corridors = corridors_of(net, unit.nodes)
    chosen = [tuple(k) for k in sel["chosen"]]
    cand = [tuple(k) for k in sel["candidate_keys"]]
    rng = np.random.default_rng([SEED, *map(int, grid_id.split("_")[1:])])
    randoms = [[cand[i] for i in rng.choice(len(cand), size=min(BUDGET, len(cand)), replace=False)]
               for _ in range(RANDOM_SETS)]
    rows = []
    variants = {"baseline": _S["baseline_variant"], "B30": "W-B30", "B60": "W-B60"}
    for r in HELDOUT:
        for w in WINDS:
            masks = {}
            for name, var in variants.items():
                p = _S["arrivals"] / f"{grid_id}_r{r:02d}_{w}_{var}.npz"
                if p.is_file():
                    masks[name] = failure_masks(p)
            if "baseline" not in masks:
                continue
            fe, fn = masks["baseline"]
            options = {"baseline": (fe, fn), "A": protect(fe, fn, corridors, chosen),
                       "A5": protect(fe, fn, corridors, chosen[:BUDGET_SMALL])}
            for name in ("B30", "B60"):
                if name in masks:
                    options[name] = masks[name]
            for name, (e, n) in options.items():
                b, c = loss_parts(net, base, e, n)
                rows.append({"grid_id": grid_id, "ignition_rank": r, "wind": w, "option": name,
                             "burn_frac": b, "cut_frac": c, "loss_frac": b + c})
            rand = [loss_parts(net, base, *protect(fe, fn, corridors, ks)) for ks in randoms]
            rows.append({"grid_id": grid_id, "ignition_rank": r, "wind": w, "option": "A-random",
                         "burn_frac": float(np.mean([x[0] for x in rand])),
                         "cut_frac": float(np.mean([x[1] for x in rand])),
                         "loss_frac": float(np.mean([x[0] + x[1] for x in rand]))})
    return rows


def paired_effect(df: pd.DataFrame, option: str, col: str, boot: int = BOOT, seed: int = SEED) -> dict:
    """Mean over squares of (baseline - option) held-out mean, with a within-square ignition bootstrap."""
    base = df[df.option == "baseline"].set_index(["grid_id", "ignition_rank", "wind"])[col]
    alt = df[df.option == option].set_index(["grid_id", "ignition_rank", "wind"])[col]
    diff = (base - alt.reindex(base.index)).dropna()
    per_ign = diff.groupby(level=[0, 1]).mean()
    groups = [v.to_numpy() for _, v in per_ign.groupby(level=0)]
    point = float(np.mean([g.mean() for g in groups]))
    rng = np.random.default_rng(seed)
    draws = np.array([np.mean([g[rng.integers(0, len(g), len(g))].mean() for g in groups])
                      for _ in range(boot)])
    return {"effect_pp": 100 * point, "ci95_pp": [100 * float(np.percentile(draws, 2.5)),
                                                  100 * float(np.percentile(draws, 97.5))],
            "squares": len(groups)}


def cmd_select(args):
    fire_level = pd.read_csv(args.results_root / "line_c_k32/fire_level_120.csv")
    pop = pd.read_csv(args.results_root / "line_b/line_comparison_units.csv").set_index(
        "grid_id").population_area_weighted
    manifest = json.loads((args.results_root / "line_b/ignition_manifest.json").read_text())["ignitions"]
    targets = choose_targets(fire_level, pop, {g: len(v) for g, v in manifest.items()})
    print(json.dumps(targets), flush=True)
    with Pool(args.workers, initializer=_init, initargs=args.init) as p:
        sel = {}
        for res in p.imap_unordered(select_square, targets["union"]):
            sel[res["grid_id"]] = res
            print(json.dumps({k: res[k] for k in ("grid_id", "candidates", "design_loss_trace")}), flush=True)
    out = {"entry": "L5-METHOD-015", "targets": targets, "population": {g: float(pop[g]) for g in targets["union"]},
           "squares": {g: sel[g] for g in sorted(sel)}}
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "selection.json").write_text(json.dumps(out))


def cmd_evaluate(args):
    sel = json.loads((args.out / "selection.json").read_text())
    tasks = [(g, s) for g, s in sel["squares"].items()]
    rows = []
    with Pool(args.workers, initializer=_init_eval, initargs=(*args.init, args.baseline_variant)) as p:
        for res in p.imap_unordered(evaluate_square, tasks):
            rows += res
            print(json.dumps({"grid": res[0]["grid_id"] if res else None, "rows": len(res)}), flush=True)
    pd.DataFrame(rows).sort_values(["grid_id", "ignition_rank", "wind", "option"]).to_csv(
        args.out / "heldout_fires.csv", index=False, float_format="%.8f")


def _init_eval(*a):
    _init(*a[:-1])
    _S["baseline_variant"] = a[-1]


def cmd_analyze(args):
    sel = json.loads((args.out / "selection.json").read_text())
    df = pd.read_csv(args.out / "heldout_fires.csv")
    pop = pd.Series(sel["population"])
    summary = {"entry": "L5-METHOD-015", "targets": sel["targets"], "sets": {}}
    for set_name in ("T1", "T2", "union"):
        sq = sel["targets"][set_name]
        sub = df[df.grid_id.isin(sq)]
        base = sub[sub.option == "baseline"].groupby("grid_id")[["loss_frac", "burn_frac", "cut_frac"]].mean()
        res = {"squares": len(sq), "baseline_loss_pct": 100 * float(base.loss_frac.mean()),
               "baseline_burn_pct": 100 * float(base.burn_frac.mean()),
               "baseline_cut_pct": 100 * float(base.cut_frac.mean()),
               "baseline_expected_affected": float((base.loss_frac * pop.reindex(base.index)).sum()),
               "options": {}}
        for opt in ("A", "A5", "A-random", "B30", "B60"):
            if not (sub.option == opt).any():
                continue
            o = sub[sub.option == opt].groupby("grid_id").loss_frac.mean()
            averted = ((base.loss_frac - o.reindex(base.index)) * pop.reindex(base.index)).sum()
            res["options"][opt] = {col.replace("_frac", ""): paired_effect(sub, opt, col)
                                   for col in ("loss_frac", "burn_frac", "cut_frac")}
            res["options"][opt]["expected_affected_averted"] = float(averted)
        summary["sets"][set_name] = res
    (args.out / "summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("select", "evaluate", "analyze"))
    ap.add_argument("--work", type=Path, default=None)
    ap.add_argument("--data-root", type=Path, default=ROOT / "data")
    ap.add_argument("--results-root", type=Path, default=ROOT / "results")
    ap.add_argument("--index", type=Path, default=ROOT / "temp/road_exposure_index.npz")
    ap.add_argument("--all-index", type=Path, default=ROOT / "temp/road_exposure_index_allcells.npz")
    ap.add_argument("--assets", type=Path, default=V2_ASSETS)
    ap.add_argument("--out", type=Path, default=ROOT / "results/l5_mitigation")
    ap.add_argument("--baseline-variant", default="W")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    args.init = (str(args.data_root), str(args.results_root), str(args.index), str(args.all_index),
                 str(args.assets), str(args.work / "arrivals") if args.work else "")
    {"select": cmd_select, "evaluate": cmd_evaluate, "analyze": cmd_analyze}[args.cmd](args)


if __name__ == "__main__":
    main()
