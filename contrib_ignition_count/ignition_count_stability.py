"""每个方格点火 K 次时，方格的整体排序有多稳定。

用法:
    python ignition_count_stability.py                  # 默认 K = 8 10 16 32，各 2000 次重抽
    python ignition_count_stability.py --ks 8 16 --boot 500

输入 fire_results/fires_120min.csv: 每场火一行（引擎、方格、第几个点火、风、120 分钟的损失）。
只依赖 numpy、pandas、scipy。

做法:
  1. 每个方格取它的前 K 个点火；每个点火在两种风下的损失取平均；方格得分 = 这 K 个点火的平均。
  2. 在每个方格内部对这 K 个点火有放回地重抽，算新得分，和全部 K 个点火的得分比：
     整体排序用 Spearman 相关，最危险的前 20% 方格(111 个里取 23 个)用 Jaccard 重合度。
  3. 重抽 N 次，报告第 10 百分位（最差的 10% 情形有多差）。
  Spearman 第 10 百分位 >= 0.90 就算"整体排序稳定"；
  Jaccard 第 10 百分位 >= 0.75 就算"前 20% 名单稳定"。
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
TOP_FRACTION = 0.20
SPEARMAN_BAR = 0.90
JACCARD_BAR = 0.75


def per_square_vectors(fires: pd.DataFrame, k: int) -> dict[str, np.ndarray]:
    """每个方格: 前 k 个点火各自的损失（两种风取平均）。"""
    sub = fires[fires.ignition_rank <= k]
    per_ignition = sub.groupby(["grid_id", "ignition_rank"]).loss_frac.mean()
    return {g: v.to_numpy(dtype=float) for g, v in per_ignition.groupby(level=0)}


def top_set(score: np.ndarray, size: int) -> np.ndarray:
    order = np.lexsort((np.arange(len(score)), -score))  # 得分并列时按方格顺序取
    out = np.zeros(len(score), dtype=bool)
    out[order[:size]] = True
    return out


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def stability_at_k(fires: pd.DataFrame, k: int, boot: int, seed: int) -> dict:
    vectors = per_square_vectors(fires, k)
    squares = sorted(vectors)
    n = len(squares)
    size = math.ceil(TOP_FRACTION * n)
    full = np.array([vectors[g].mean() for g in squares])
    full_top = top_set(full, size)
    rng = np.random.default_rng(seed)
    scores = np.empty((boot, n))
    for i, g in enumerate(squares):
        v = vectors[g]
        scores[:, i] = v[rng.integers(0, len(v), size=(boot, len(v)))].mean(axis=1)
    rho = np.array([spearman(scores[b], full) for b in range(boot)])
    jac = np.empty(boot)
    freq = np.zeros(n)
    for b in range(boot):
        top = top_set(scores[b], size)
        freq += top
        jac[b] = (top & full_top).sum() / (top | full_top).sum()
    freq /= boot
    return {
        "k": k,
        "squares": n,
        "squares_with_loss": int((full > 0).sum()),
        "spearman_p10": float(np.nanpercentile(rho, 10)),
        "top_set_size": size,
        "jaccard_p10": float(np.percentile(jac, 10)),
        "top_set_members_seen_in_80pct": float((freq[full_top] >= 0.80).mean()),
    }


def run(csv: Path, ks: list[int], boot: int, seed: int) -> pd.DataFrame:
    data = pd.read_csv(csv)
    rows = []
    for engine, fires in data.groupby("engine"):
        for k in ks:
            rows.append({"engine": engine, **stability_at_k(fires, k, boot, seed)})
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", type=Path, default=HERE / "fire_results" / "fires_120min.csv")
    ap.add_argument("--ks", type=int, nargs="+", default=[8, 10, 16, 32])
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261102)
    args = ap.parse_args()
    table = run(args.csv, args.ks, args.boot, args.seed)
    table["overall_order_stable"] = table.spearman_p10 >= SPEARMAN_BAR
    table["top_set_stable"] = table.jaccard_p10 >= JACCARD_BAR
    with pd.option_context("display.width", 200, "display.float_format", "{:.3f}".format):
        print(table.to_string(index=False))


if __name__ == "__main__":
    main()
