"""优先分组和减灾比较：从已有的每场火结果重算 README 里的数。

用法:
    python priority_and_mitigation.py            # 几秒钟

输入:
    ../contrib_ignition_count/fire_results/fires_120min.csv  每场火 120 分钟的损失（两种火模型）
    fire_results/squares.csv                                  每个方格的人口
    fire_results/mitigation_heldout.csv                       减灾比较里每场留出火在各方案下的损失
    fire_results/targets.csv                                  22 个目标方格属于哪一组
只依赖 numpy 和 pandas。
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FIRES = HERE.parent / "contrib_ignition_count" / "fire_results" / "fires_120min.csv"
K = 32
CUTS = (0.01, 0.05)  # 风险档: 低于 1%、1-5%、5% 以上
BOOT = 2000
SEED = 20261103
OPTIONS = {"A": "保护挑出的 10 段路", "A5": "保护挑出的 5 段路", "A-random": "随便选 10 段路",
           "B60": "清理两侧 60 米", "B30": "清理两侧 30 米"}


def per_square(fires: pd.DataFrame, squares: list[str]) -> list[np.ndarray]:
    """每个方格: 前 K 次点火各自的损失（两种风取平均）。"""
    per_ign = fires[fires.ignition_rank <= K].groupby(["grid_id", "ignition_rank"]).loss_frac.mean()
    groups = {g: v.to_numpy(dtype=float) for g, v in per_ign.groupby(level=0)}
    return [groups[g] for g in squares]


def risk_class(score: np.ndarray) -> np.ndarray:
    return (score >= CUTS[0]).astype(int) + (score >= CUTS[1])


def priority_group(risk: np.ndarray, many_people: np.ndarray) -> np.ndarray:
    """1 = 高风险人多; 2 = 高风险人少, 或中风险人多; 3 = 中风险人少; 4 = 低风险。"""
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
    """方案相对基线的损失减少（百分点）和 95% 区间：在每个方格内部重抽留出的点火。"""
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
        print(f"\n== 优先分组: {engine}  (重抽后留在原组: 最差 10% 情形 {res['agreement_p10']:.3f}, "
              f"八成以上重抽留在原组的方格占 {res['share_squares_hold_80']:.3f})")
        print(res["per_group"].round(3).to_string())
    pop = targets.set_index("grid_id").population
    sets = {"T1 高风险 12 格": targets[targets.in_T1_high_risk].grid_id,
            "T2 人最多 12 格": targets[targets.in_T2_most_affected].grid_id,
            "合计 22 格": targets.grid_id}
    for name, ids in sets.items():
        sub = heldout[heldout.grid_id.isin(ids)]
        base = sub[sub.option == "baseline"].groupby("grid_id").loss_frac.mean().mean()
        print(f"\n== 减灾比较: {name}  (原损失 {100 * base:.1f}%)")
        for opt, label in OPTIONS.items():
            p, lo, hi = mitigation_effect(sub, opt)
            print(f"  {label:<14} 损失减少 {p:5.2f} 个百分点 ({lo:5.2f} 到 {hi:5.2f})  "
                  f"少受影响 {averted(sub, opt, pop):6.0f} 人")


if __name__ == "__main__":
    main()
