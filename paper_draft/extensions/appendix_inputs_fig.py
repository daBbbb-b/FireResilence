"""Appendix figures A1 and A2 of the final paper (also slides 5-6 of the final presentation).

inputs_final.png    -> paper_figures/inputs.png  (Fig. A1: fuels, building cells, Diablo wind speed, elevation)
fires_map_final.png -> paper_figures/arrival.png (Fig. A2: earliest arrival over all Diablo reference fires, <= 120 min)

paper_figures/arrival.png has the same pixels as fires_map_final.png; paper_figures/inputs.png is inputs_final.png
(3080 x 1276) downsampled to 2047 px wide when it went through Google Slides.

Usage:
    python appendix_inputs_fig.py <FIRESET_DIR> appendix_grid_ids.txt <OUTDIR>

FIRESET_DIR is the final fire set (fp0_veg10_wn) written by run_fires.py / build_urban_inputs.py. It must contain
common/grid.json, common/landscape.tif, common/ff.tif, bsq_cache/wx_diablo/ws.bsq and ref240/arrivals/*_diablo_W.npz.
These inputs and arrivals are several GB and are not in the repository (data/ is git-ignored). Re-running on them on
2026-12-13 reproduced both PNGs byte for byte. appendix_grid_ids.txt lists the 111 study squares.
"""
import glob
import json
import sys

import numpy as np
import rasterio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Rectangle

U, IDS, OUTDIR = sys.argv[1:4]
grid = json.load(open(f"{U}/common/grid.json"))
gx0, dx, _, gy0, _, dy = grid["geotransform"]
ids = [l.strip() for l in open(IDS) if l.strip()]
sq = [(int(g.split("_")[1]) * 1500, int(g.split("_")[2]) * 1500) for g in ids]
x0, x1 = min(x for x, _ in sq), max(x for x, _ in sq) + 1500
y0, y1 = min(y for _, y in sq), max(y for _, y in sq) + 1500
c0 = int((x0 - gx0) // dx); c1 = int((x1 - gx0) // dx)
r0 = int((gy0 - y1) // -dy); r1 = int((gy0 - y0) // -dy)
ext = [gx0 + c0 * dx, gx0 + c1 * dx, gy0 + r1 * dy, gy0 + r0 * dy]

# mask of cells inside study squares
yy, xx = np.mgrid[r0:r1, c0:c1]
cx = gx0 + (xx + 0.5) * dx
cy = gy0 + (yy + 0.5) * dy
inside = np.zeros(cx.shape, bool)
for x, y in sq:
    inside |= (cx >= x) & (cx < x + 1500) & (cy >= y) & (cy < y + 1500)


def clip(a):
    a = a[r0:r1, c0:c1].astype(float)
    a[~inside] = np.nan
    return a


with rasterio.open(f"{U}/common/landscape.tif") as r:
    elev = clip(r.read(1))
    fuel = r.read(4)[r0:r1, c0:c1]
with rasterio.open(f"{U}/common/ff.tif") as r:
    ff = clip(r.read(1))
with rasterio.open(f"{U}/bsq_cache/wx_diablo/ws.bsq") as r:
    ws = r.read(1)
    print("ws bands", r.count, "shape", ws.shape, "range", float(np.nanmin(ws)), float(np.nanmax(ws)))
    ws = clip(ws)

cls = np.full(fuel.shape, np.nan)
cls[(fuel >= 91) & (fuel <= 99)] = 0          # urban, water, barren
cls[(fuel >= 101) & (fuel <= 123)] = 1        # grass, grass-shrub
cls[(fuel >= 141) & (fuel <= 149)] = 2        # shrub
cls[(fuel >= 161) & (fuel <= 202)] = 3        # timber, litter, slash
cls[~inside] = np.nan
n_bld = int(np.nansum(ff > 0))
print("building cells in squares", n_bld, "burnable share", float(np.nanmean(cls[~np.isnan(cls)] > 0)))
print("wind p5/p50/p95 in squares", np.nanpercentile(ws, [5, 50, 95]).round(1).tolist())

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12})


def frame(ax, title):
    for x, y in sq:
        ax.add_patch(Rectangle((x, y), 1500, 1500, fill=False, edgecolor="#9A9A9A", linewidth=0.35, zorder=3))
    ax.set_xlim(x0 - 200, x1 + 200); ax.set_ylim(y0 - 200, y1 + 200)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, loc="left", fontsize=13)


fig = plt.figure(figsize=(14, 5.8), dpi=220)
axs = [fig.add_axes([0.005 + i * 0.25, 0.17, 0.24, 0.75]) for i in range(4)]
fcm = ListedColormap(["#E4E4E4", "#E8C547", "#B5793B", "#2F6B3A"])
axs[0].imshow(np.ma.masked_invalid(cls), extent=ext, cmap=fcm, norm=BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], 4), interpolation="nearest")
frame(axs[0], "Fuels")
for lab, col in zip(["urban / none", "grass", "shrub", "timber"], fcm.colors):
    axs[0].plot([], [], "s", color=col, ms=10, label=lab)
axs[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=2, frameon=False, fontsize=11, handletextpad=0.3, columnspacing=1.0)

bimg = np.where(ff > 0, 1.0, np.nan)
axs[1].imshow(np.ma.masked_invalid(np.where(np.isnan(elev), np.nan, 0.0)), extent=ext, cmap=ListedColormap(["#F1F1F1"]), interpolation="nearest")
axs[1].imshow(np.ma.masked_invalid(bimg), extent=ext, cmap=ListedColormap(["#A23B2A"]), interpolation="nearest")
frame(axs[1], "Buildings")
axs[1].text(0.5, -0.04, f"{n_bld:,} building cells (30 m)", transform=axs[1].transAxes, ha="center", va="top", fontsize=11)

im = axs[2].imshow(np.ma.masked_invalid(ws), extent=ext, cmap="Blues", vmin=12, vmax=40, interpolation="nearest")
frame(axs[2], "Diablo wind")
cb = fig.colorbar(im, cax=fig.add_axes([0.54, 0.09, 0.16, 0.025]), orientation="horizontal"); cb.set_label("speed (mph), WindNinja", fontsize=11)

im = axs[3].imshow(np.ma.masked_invalid(elev), extent=ext, cmap="terrain", vmin=-50, vmax=600, interpolation="nearest")
frame(axs[3], "Terrain")
cb = fig.colorbar(im, cax=fig.add_axes([0.79, 0.09, 0.16, 0.025]), orientation="horizontal"); cb.set_label("elevation (m)", fontsize=11)
fig.savefig(f"{OUTDIR}/inputs_final.png")

# map-only fire figure
earliest = np.full((r1 - r0, c1 - c0), np.inf, np.float32)
for f in sorted(glob.glob(f"{U}/ref240/arrivals/*_r*_diablo_W.npz")):
    a = np.load(f)["arrival_min"][r0:r1, c0:c1]
    np.minimum(earliest, np.where(a <= 120, a, np.inf), out=earliest)
reach = np.isfinite(earliest) & inside
print("share of study-area cells reached by some Diablo fire within 120 min", float(reach.sum() / inside.sum()))
fig = plt.figure(figsize=(6.2, 6.6), dpi=250)
ax = fig.add_axes([0.0, 0.13, 1.0, 0.87])
for x, y in sq:
    ax.add_patch(Rectangle((x, y), 1500, 1500, facecolor="#F1F1F1", edgecolor="#C8C8C8", linewidth=0.5, zorder=0))
im = ax.imshow(np.ma.masked_invalid(np.where(np.isfinite(earliest), earliest, np.nan)), extent=ext, cmap="inferno_r", vmin=0, vmax=120, interpolation="nearest", zorder=1)
ax.set_xlim(x0 - 200, x1 + 200); ax.set_ylim(y0 - 200, y1 + 200); ax.set_aspect("equal"); ax.axis("off")
ax.plot([x1 - 3000, x1], [y0 + 200, y0 + 200], color="#162520", lw=2)
ax.text(x1 - 1500, y0 + 350, "3 km", ha="center", va="bottom", fontsize=11)
cax = fig.add_axes([0.08, 0.075, 0.5, 0.025])
cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_ticks([0, 30, 60, 90, 120])
cb.set_label("minutes from ignition to arrival", fontsize=11)
fig.savefig(f"{OUTDIR}/fires_map_final.png")
print("[OK]")
