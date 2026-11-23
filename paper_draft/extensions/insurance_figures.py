"""Generate four figures comparing homeowners insurance premiums and FAIR Plan growth against modeled burn probability.

    python insurance_figures.py --burn OUT/annual/annual_burn.npz --annual OUT/annual/annual_burn.json \
        --table OUT/annual/insurance_zip_annual_burn.csv --fair fair_plan_zip.csv --zcta ZCTA.shp --out FIGDIR

fig1_risk_classes   chance that each building burns in a given year, in four classes ("1 in N years")
fig2_risk_vs_fair   ZIP maps side by side: modeled yearly burn chance, growth of FAIR Plan policies 2022-2026
fig3_premium_vs_eal per ZIP: average premium against the expected yearly wildfire loss of an average policy
fig4_hills_flats    hill ZIPs against flatland ZIPs on four measures
The modeled loss is shown as a range: the model as run (upper), and scaled so that the predicted buildings burned
per year match the buildings destroyed in the 1923-2025 record (lower; 1991 apartments counted as their 7 buildings).
Numbers used in the titles are written to figure_numbers.json.

The same functions draw the paper versions (paper=True: sized for a 7.2 inch text width, no title block, the caption
goes in the paper); notebooks/paper_draft_results.ipynb calls them on the tracked inputs.
"""
import argparse
import json
from pathlib import Path

import geopandas as gpd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from rasterio import features
from rasterio.transform import Affine
from scipy.stats import spearmanr

NAMES = {"94601": "Fruitvale", "94602": "Glenview / Oakmore", "94603": "Elmhurst", "94605": "Eastmont / Oak Knoll",
         "94606": "San Antonio", "94607": "West Oakland", "94608": "Emeryville / N. Oakland", "94609": "Temescal",
         "94610": "Grand Lake / Crocker", "94611": "Montclair", "94612": "Downtown Oakland", "94618": "Rockridge",
         "94619": "Redwood Heights / Leona", "94621": "Coliseum", "94702": "West Berkeley",
         "94703": "South Berkeley", "94704": "Southside / Panoramic", "94705": "Claremont",
         "94706": "Albany", "94707": "Thousand Oaks", "94708": "Berkeley Hills", "94709": "North Berkeley",
         "94710": "West Berkeley (bay)"}
HILLS = ["94704", "94705", "94707", "94708", "94709", "94602", "94605", "94611", "94618", "94619"]
PAPER_NAMED = frozenset({"94705", "94611", "94618", "94602", "94619", "94605"})
INK, INK2, MUTED, LINE, NODATA = "#0b0b0b", "#52514e", "#898781", "#c3c2b7", "#e1e0d9"
BLUE, ORANGE = "#2a78d6", "#eb6834"
ORANGES = ["#fbd5c0", "#f6a77f", "#eb6834", "#b8461a", "#7a2a0c"]
BLUES = ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]
SURFACE = "#fcfcfb"
STYLE = {"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.edgecolor": LINE,
         "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK,
         "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
         "axes.spines.top": False, "axes.spines.right": False}
# Sizes of the slide version (large, with a title block) and the paper version (printed at 7.2 inches or less).
SIZE = {False: dict(fig1=(9, 9.6), fig2=(13, 8), fig3=(10, 10), fig4=(13, 5), legend=8.5, zip=7, zipname=6.5,
                    bar=8, ytick=8.5, head=11, bigbar=11, dpi=200),
        True: dict(fig1=(6.4, 6.6), fig2=(7.2, 4.6), fig3=(7.2, 7.4), fig4=(7.2, 2.7), legend=7.5, zip=7,
                   zipname=7, bar=7.5, ytick=8, head=9, bigbar=9, dpi=300)}


def title(fig, head, sub):
    fig.text(0.01, 0.985, head, fontsize=14, fontweight="bold", va="top", color=INK)
    fig.text(0.01, 0.935, sub, fontsize=9.5, va="top", color=INK2, linespacing=1.4)


def classed(values, bins, colors):
    return [colors[int(np.digitize(v, bins))] if np.isfinite(v) else NODATA for v in values]


def map_axes(ax, zones, bounds):
    ax.set_xlim(bounds[0], bounds[2])
    ax.set_ylim(bounds[1], bounds[3])
    ax.set_aspect("equal")
    ax.axis("off")


OFFSET = {"94703": (350, -900), "94702": (-250, 0), "94707": (-250, 300), "94708": (250, -300)}


def label_zips(ax, zones, names=False, fontsize=7):
    for _, r in zones.iterrows():
        pt = r.geometry.representative_point()
        dx, dy = OFFSET.get(r.zip, (0, 0))
        named = r.zip in names if isinstance(names, (set, frozenset)) else (names and r.zip in HILLS)
        text = f"{r.zip}\n{NAMES[r.zip]}" if named else r.zip
        ax.annotate(text, (pt.x + dx, pt.y + dy), ha="center", va="center", fontsize=fontsize, color=INK,
                    bbox=dict(boxstyle="round,pad=0.15", fc=SURFACE, ec="none", alpha=0.75))


def load_table(table_path, fair_path, min_share=0.5):
    """ZIP table of modeled burn chance and insurance data, restricted to ZIPs mostly inside the study squares."""
    table = pd.read_csv(table_path, dtype={"zip": str})
    table = table[(table.share_in_squares >= min_share) & (table.policies >= 100)]
    fair = pd.read_csv(fair_path, dtype={"zip": str})
    fair["fair_growth"] = fair.fair_2026 / fair.fair_2022
    return table.merge(fair, on="zip", how="left").reset_index(drop=True)


def load_zones(path, zips):
    zones = gpd.read_file(path).rename(columns={"ZCTA5CE20": "zip"}).to_crs(26910)
    zones = zones[zones["zip"].isin(list(zips))][["zip", "geometry"]].reset_index(drop=True)
    x0, y0, x1, y1 = zones.total_bounds
    pad = 300
    return zones, (x0 - pad, y0 - pad, x1 + pad, y1 + pad)


def group_summary(table, scale):
    """Hill and flatland ZIPs: averages weighted by homeowners policies."""
    t = table.copy()
    t["group"] = np.where(t["zip"].isin(HILLS), "Hills", "Flats")
    g = {}
    for name, d in t.groupby("group"):
        wd = d["policies"]
        f = d.dropna(subset=["fair_growth"])
        g[name] = {"risk": float((d.p_annual * wd).sum() / wd.sum() * 1000),
                   "premium": float((d.premium * wd).sum() / wd.sum()),
                   "rate": float((d.premium * wd).sum() / (d.cov_a * wd).sum() * 1000),
                   "share_hi": float((d.wildfire_eal * wd).sum() / (d.premium * wd).sum()),
                   "fair": float(f.fair_2026.sum() / f.fair_2022.sum()),
                   "zips": sorted(d["zip"])}
        g[name]["share_lo"] = g[name]["share_hi"] * scale
    return g


def fig1(burn, zones, bounds, path, numbers, paper=False):
    s = SIZE[paper]
    z = np.load(burn)
    gt, p = z["geotransform"], z["p_annual"].astype(np.float64)
    count = np.where(z["building"], z["building_count"], 0)
    ny, nx = p.shape
    extent = [gt[0], gt[0] + gt[1] * nx, gt[3] + gt[5] * ny, gt[3]]
    bins = [1e-4, 1e-3, 5e-3]
    labels = ["less than 1 in 10,000 years", "1 in 10,000 to 1 in 1,000 years", "1 in 1,000 to 1 in 200 years",
              "more often than 1 in 200 years"]
    colors = [NODATA, ORANGES[1], ORANGES[2], ORANGES[4]]
    cls = np.digitize(p, bins).astype(float)
    cls[count == 0] = np.nan
    inside = features.rasterize(((g, 1) for g in zones.geometry), out_shape=p.shape, fill=0, dtype="uint8",
                                transform=Affine(gt[1], gt[2], gt[0], gt[4], gt[5], gt[3])).astype(bool)
    cls[~inside] = np.nan
    count = np.where(inside, count, 0)
    fig, ax = plt.subplots(figsize=s["fig1"])
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.99 if paper else 0.88)
    ax.imshow(np.ma.masked_invalid(cls), extent=extent, cmap=ListedColormap(colors),
              norm=BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], 4), interpolation="nearest")
    zones.boundary.plot(ax=ax, color=INK2, linewidth=0.6)
    # The paper version names only the hill ZIP codes that have room for a name at print size.
    label_zips(ax, zones, names=PAPER_NAMED if paper else True, fontsize=s["zipname"])
    map_axes(ax, zones, bounds)
    shares = [int(count[(cls == k)].sum()) for k in range(4)]
    handles = [Patch(fc=c, ec="none", label=f"{l}  ({n:,} buildings)") for c, l, n in zip(colors, labels, shares)]
    ax.legend(handles=handles, loc="lower left", frameon=True, facecolor=SURFACE, edgecolor=LINE, fontsize=s["legend"],
              title="Chance that a building burns, per year", title_fontsize=s["legend"] + 0.5)
    numbers["fig1_buildings_per_class"] = dict(zip(labels, shares))
    if not paper:
        title(fig, "Wildfire risk sits in a narrow band along the hills",
              "Modeled chance that each building burns in a given year. 16,384 simulated fires under 8 historical\n"
              "Diablo wind events (1975-2004) plus onshore fires, started where fires have been recorded, and scaled to\n"
              "the large fires of the 1923-2025 hills record. Each dot is a 30 m cell with at least one building.")
    fig.savefig(path, dpi=s["dpi"])
    return fig


def fig2(table, zones, bounds, path, numbers, paper=False):
    s = SIZE[paper]
    z = zones.merge(table, on="zip", how="left")
    risk = z["p_annual"] * 1000
    risk_bins, risk_lab = [0.05, 0.2, 0.5, 1.5], ["under 0.05", "0.05-0.2", "0.2-0.5", "0.5-1.5", "1.5 or more"]
    grow_bins, grow_lab = [2.5, 4, 6, 10], ["under 2.5x", "2.5-4x", "4-6x", "6-10x", "10x or more"]
    fig, axes = plt.subplots(1, 2, figsize=s["fig2"])
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.02, top=0.93 if paper else 0.80, wspace=0.02)
    for ax, values, bins, labs, ramp, head in (
            (axes[0], risk, risk_bins, risk_lab, ORANGES, "(a) Model: buildings burned per 1,000, per year"),
            (axes[1], z["fair_growth"], grow_bins, grow_lab, BLUES, "(b) Record: FAIR Plan policies, 2026 vs 2022")):
        z.plot(ax=ax, color=classed(values, bins, ramp), edgecolor=SURFACE, linewidth=1.2)
        label_zips(ax, z, fontsize=s["zip"] - (1 if paper else 0))
        map_axes(ax, z, bounds)
        ax.set_title(head if paper else head[4:], fontsize=s["head"], loc="left", color=INK)
        handles = [Patch(fc=c, ec="none", label=l) for c, l in zip(ramp, labs)]
        if values.isna().any():
            handles.append(Patch(fc=NODATA, ec="none", label="no 2026 figure"))
        ax.legend(handles=handles, loc="lower left", frameon=True, facecolor=SURFACE, edgecolor=LINE, fontsize=s["legend"])
    both = table.dropna(subset=["fair_growth"])
    rho = spearmanr(both["p_annual"], both["fair_growth"]).statistic
    numbers["fig2_spearman_risk_vs_fair_growth"] = float(rho)
    numbers["fig2_zips"] = int(len(both))
    if not paper:
        title(fig, "FAIR Plan policies grew most in the hills, but not only there",
              f"Left: modeled yearly burn chance of the buildings in each ZIP code. Right: California FAIR Plan policies in\n"
              f"June 2026 divided by FAIR Plan policies in September 2022 (insurer of last resort). Rank correlation over the "
              f"{len(both)} ZIP codes\nwith both figures: {rho:.2f}.")
    fig.savefig(path, dpi=s["dpi"])
    return fig


def fig3(table, scale, path, numbers, paper=False):
    s = SIZE[paper]
    t = table.sort_values("wildfire_eal").reset_index(drop=True)
    y = np.arange(len(t))
    fig, ax = plt.subplots(figsize=s["fig3"])
    fig.subplots_adjust(left=0.30 if paper else 0.27, right=0.84 if paper else 0.86, bottom=0.15 if paper else 0.16,
                        top=0.99 if paper else 0.87)
    ax.barh(y, t["premium"], height=0.72, color=NODATA, label="average premium (all perils, costs and profit)")
    ax.barh(y, t["wildfire_eal"], height=0.72, color=ORANGES[1], label="expected wildfire loss, model as run")
    ax.barh(y, t["wildfire_eal"] * scale, height=0.72, color=ORANGE,
            label="expected wildfire loss, matched to buildings destroyed 1923-2025")
    for i, r in t.iterrows():
        lo, hi = r.wildfire_eal_share_of_premium * scale, r.wildfire_eal_share_of_premium
        text = f"${r.premium:,.0f}   wildfire {lo:.0%}-{hi:.0%}" if hi >= 0.05 else f"${r.premium:,.0f}   wildfire <{max(hi, 0.01):.0%}"
        ax.text(r.premium + 40, i, text, va="center", fontsize=s["bar"], color=INK2)
    ax.set_yticks(y, [f"{z}  {NAMES[z]}" for z in t["zip"]], fontsize=s["ytick"])
    for tick, z in zip(ax.get_yticklabels(), t["zip"]):
        tick.set_fontweight("bold" if z in HILLS else "normal")
    ax.set_xlabel("dollars per policy per year (homeowners policies, 2021-2023)")
    ax.xaxis.grid(True, color=NODATA, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 4000)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.05, -0.07), frameon=False, fontsize=s["legend"] + 0.5, ncol=1)
    top = t.iloc[::-1].head(2)
    numbers["fig3_top"] = {r.zip: {"premium": r.premium, "eal_model": r.wildfire_eal, "eal_matched": r.wildfire_eal * scale}
                           for r in top.itertuples()}
    lo, hi = (top.wildfire_eal_share_of_premium * scale).min(), top.wildfire_eal_share_of_premium.max()
    numbers["fig3_top_share_range"] = [float(lo), float(hi)]
    if not paper:
        title(fig, f"In {' and '.join(NAMES[z] for z in top['zip'])}, wildfire alone takes {lo:.0%} to {hi:.0%} of the premium",
              "Expected yearly wildfire loss of an average policy = modeled yearly burn chance x average dwelling coverage\n"
              "(a burned house is a total loss; contents and living expenses not counted). Premium and coverage: CA Dept. of\n"
              "Insurance SB 824 data by ZIP code. Hill ZIP codes in bold.")
    fig.savefig(path, dpi=s["dpi"])
    return fig


def fig4(table, scale, path, numbers, paper=False):
    s = SIZE[paper]
    g = group_summary(table, scale)
    numbers["fig4_groups"] = g
    panels = [("risk", "Buildings burned per 1,000,\nper year (model)", "{:.2f}"),
              ("share_hi", "Wildfire share of premium\n(matched to record - model as run)", None),
              ("rate", "Premium per $1,000 of\ndwelling coverage", "${:.2f}"),
              ("fair", "FAIR Plan policies,\n2026 vs 2022", "{:.1f}x")]
    if paper:
        panels = [(k, h, f) for (k, _, f), h in zip(panels, ("Buildings burned\nper 1,000 per year", "Wildfire share\nof premium",
                                                              "Premium per $1,000\nof coverage", "FAIR Plan policies,\n2026 vs 2022"))]
    fig, axes = plt.subplots(1, 4, figsize=s["fig4"])
    fig.subplots_adjust(left=0.03, right=0.99, bottom=0.12, top=0.78 if paper else 0.72, wspace=0.45 if paper else 0.35)
    for k, (ax, (key, head, fmt)) in enumerate(zip(axes, panels)):
        vals = [g["Hills"][key], g["Flats"][key]]
        bars = ax.bar([0, 1], vals, width=0.62, color=[ORANGE, BLUE])
        for b, v, grp in zip(bars, vals, ("Hills", "Flats")):
            text = fmt.format(v) if fmt else f"{g[grp]['share_lo']:.0%}-{v:.0%}"
            ax.text(b.get_x() + b.get_width() / 2, v, text, ha="center", va="bottom", fontsize=s["bigbar"],
                    color=INK, fontweight="bold")
        ax.set_xticks([0, 1], ["Hills", "Flats"], fontsize=s["bigbar"] - 1)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_title(f"({'abcd'[k]}) {head}" if paper else head, fontsize=s["head"] - (0.5 if paper else 1),
                     color=INK2, loc="left")
        ax.set_ylim(0, max(vals) * 1.22)
    ratio = g["Hills"]["risk"] / g["Flats"]["risk"]
    numbers["fig4_risk_ratio"] = ratio
    if not paper:
        title(fig, f"Hills: {ratio:.0f}x the modeled wildfire risk, yet no more per dollar of coverage",
              f"Averages weighted by homeowners policies. Hills: {', '.join(g['Hills']['zips'])}. Flats: the other "
              f"{len(g['Flats']['zips'])} ZIP codes\nof the study area. Bars of the second panel show the model as run; "
              f"matched to the buildings destroyed in 1923-2025 the share is {scale:.2f} times that.")
    fig.savefig(path, dpi=s["dpi"])
    return fig


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--burn", type=Path, required=True)
    p.add_argument("--annual", type=Path, required=True)
    p.add_argument("--table", type=Path, required=True)
    p.add_argument("--fair", type=Path, required=True)
    p.add_argument("--zcta", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--min-share", type=float, default=0.5)
    args = p.parse_args()
    matplotlib.use("Agg")
    plt.rcParams.update(STYLE)
    args.out.mkdir(parents=True, exist_ok=True)
    annual = json.loads(args.annual.read_text())
    scale = annual["history"]["buildings_per_year"] / annual["predicted_buildings_burned_per_year"]
    table = load_table(args.table, args.fair, args.min_share)
    zones, bounds = load_zones(args.zcta, table["zip"])
    numbers = {"scale_to_buildings_record": scale}
    for f in (fig1(args.burn, zones, bounds, args.out / "fig1_risk_classes.png", numbers),
              fig2(table, zones, bounds, args.out / "fig2_risk_vs_fair.png", numbers),
              fig3(table, scale, args.out / "fig3_premium_vs_eal.png", numbers),
              fig4(table, scale, args.out / "fig4_hills_flats.png", numbers)):
        plt.close(f)
    (args.out / "figure_numbers.json").write_text(json.dumps(numbers, indent=1, default=float))
    print(json.dumps(numbers, indent=1, default=float))


if __name__ == "__main__":
    main()
