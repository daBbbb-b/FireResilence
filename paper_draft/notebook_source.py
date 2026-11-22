# Source of notebooks/paper_draft_results.ipynb. Edit here, then run paper_draft/build_notebook.py.

# %% [markdown]
# # Wildfire egress vulnerability of Berkeley–Oakland neighbourhood squares
#
# Results notebook for the CE C263H Assignment 5 paper draft (team REKINDLE).
#
# **What it does.** Reads the tracked result tables in this repository and generates every number and
# figure in the paper draft. Fire simulations and road-network computations are run upstream by
# `experiment_v4/src` and `paper_draft/extensions/` using ELMFIRE and about 90 MB of raw inputs stored
# on the team drive (see `experiment_v4/README.md`).
#
# **Inputs (all tracked in the repository).**
#
# | Path | Content |
# |---|---|
# | `experiment_v4/output/strict_local_v2_resampled/G1500_*.csv` | Safety, Connectivity, Reliability, Efficiency per square, fire and 10-minute snapshot |
# | `experiment_v4/output/strict_local_v2_resampled/square_profile/` | hazard, population exposure per fire, stored scores and stability tables |
# | `experiment_v4/output/strict_local_v2/`, `square_boundary_gateways/`, `square_origin_population/` | baseline network indicators, exits, origin populations |
# | `paper_draft/inputs/mitigation/heldout_fires_by_radius.csv` | held-out fires of the road-protection and fuel-clearing experiment |
# | `contrib_priority_mitigation/fire_results/targets.csv` | the 22 target squares of that experiment |
# | `paper_draft/inputs/legacy_clustering/cluster_results.csv` | earlier K-means result on the previous indicator set (branch `gcliu/vulnerability-analysis`) |
# | `paper_draft/urban_results/` | every table of the fires behind the paper (`FIRESET = "urban"`, the default): building inputs corrected, every building footprint, tree-canopy vegetation in developed cells, terrain-following wind. Per-snapshot indicators in `snapshots/`, per-fire summaries of the 120- and 240-minute, 45 mph, gusty-wind, cross-boundary, regional and intervention runs, and the 1991 Tunnel Fire comparisons |
# | `paper_draft/corrected_results/` | the same tables from the fires with only the two building inputs corrected (`FIRESET = "corrected"`), used as the second step in section 11 and in the comparisons of sections 5 and 10 |
# | `paper_draft/extension_results/*.csv` | per-fire summaries from the fires as first run (`FIRESET = "v4"`, first step in section 11) and the evaluation of the mapped historical perimeters |
# | `paper_draft/inputs/regional/ignition_manifest.json` | ignition design of the earlier regional panel (research repository, Line A) |
# | `paper_draft/inputs/frap/` | CAL FIRE FRAP perimeters that intersect the study area, and the 1991 Tunnel Fire proxy ignition |
# | `paper_draft/urban_results/realism/` | realistic fires of section 16: ignition record, Diablo events, yearly burn chance per building (`annual/annual_burn_buildings.npz`) and per ZIP code with insurance data |
# | `paper_draft/inputs/insurance/` | FAIR Plan policies by ZIP code (2022, 2026) and the ZIP code areas (`zip_zones.geojson`, US Census ZCTA 2020) |
#
# **Outputs.** `paper_figures/fig*.png` and `paper_draft/RESULTS_FACTS.csv` (one row per number quoted in the paper).
#
# Run from the repository root: `jupyter nbconvert --to notebook --execute --inplace notebooks/paper_draft_results.ipynb`

# %%
from pathlib import Path
import json
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from scipy.stats import rankdata, spearmanr
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score, adjusted_rand_score

ROOT = Path.cwd()
if ROOT.name == "notebooks":
    ROOT = ROOT.parent
# Three sets of fires for the same ignitions and winds (section 11 compares them):
# "urban":     the fires behind the paper. Building inputs corrected, every building footprint, tree-canopy vegetation in
#              developed cells and terrain-following wind (paper_draft/extensions/build_urban_inputs.py, terrain_winds.py).
# "corrected": only the two building inputs corrected (paper_draft/extensions/corrected_inputs.py).
# "v4":        the fires behind experiment_v4 and the first extension runs, in which no building could spread fire.
FIRESET = "urban"
V4 = ROOT / "experiment_v4" / "output"
RES = V4 / "strict_local_v2_resampled"
PROFILE = RES / "square_profile"
DRAFT = ROOT / "paper_draft"
EXT_V4 = DRAFT / "extension_results"
EXT_CORRECTED = DRAFT / "corrected_results"
EXT_URBAN = DRAFT / "urban_results"
EXT = {"urban": EXT_URBAN, "corrected": EXT_CORRECTED, "v4": EXT_V4}[FIRESET]
EXTNAME = EXT.relative_to(DRAFT).as_posix()            # for the source column of the facts
SNAPSHOTS = RES if FIRESET == "v4" else EXT / "snapshots"
FIGDIR = ROOT / "paper_figures" if FIRESET == "urban" else ROOT / "paper_figures" / f"fireset_{FIRESET}"
FIGDIR.mkdir(parents=True, exist_ok=True)       # other fire sets never overwrite the paper's figures

METRICS = ["safety", "connectivity", "reliability", "efficiency"]
MINUTES = np.arange(0, 121, 10)

# Okabe-Ito colours (distinguishable with the common forms of colour blindness)
BLACK, ORANGE, SKY, GREEN, YELLOW, BLUE, RED, PURPLE, GREY = (
    "#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999")
plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
})

FACTS = []


def fact(key, value, source):
    """Register a number that the paper quotes, so that it can be traced back to this notebook."""
    FACTS.append({"key": key, "value": value, "source": source})
    return value


# %% [markdown]
# ## 1. Data: units, observations and the road network
#
# The unit of analysis is a 1.5 km × 1.5 km square. Each square has up to 32 ignition points; every ignition
# is simulated under two wind profiles (Diablo and onshore) for 120 minutes, and the road network is
# evaluated every 10 minutes. This section counts what the tables contain.

# %%
fires = pd.concat([pd.read_csv(p) for p in sorted(SNAPSHOTS.glob("G1500_*.csv"))], ignore_index=True)
fires = fires.sort_values(["grid_id", "ignition_rank", "wind", "minute"]).reset_index(drop=True)
fact("fire_set", FIRESET, "urban (complete inputs), corrected (building inputs only) or v4 (as first run)")
squares = sorted(fires.grid_id.unique())
draws = pd.read_csv(RES / "ignition_draws.csv")
missing = pd.read_csv(RES / "missing_fires.csv")

n_squares = fact("n_squares", len(squares), "G1500_*.csv")
fact("study_area_km2", n_squares * 1.5 * 1.5, "111 squares of 2.25 km2")
fact("snapshot_rows", len(fires), "G1500_*.csv")
fact("fire_samples_per_square", int(fires.groupby("grid_id").size().iloc[0] / len(MINUTES)), "G1500_*.csv")
fact("fire_samples_total", len(fires) // len(MINUTES), "G1500_*.csv")
fact("snapshots_per_fire", len(MINUTES), "G1500_*.csv")

# Squares with fewer than 32 candidate ignition cells reuse ignitions: count the distinct simulated fires.
distinct = draws.groupby("grid_id").source_ignition_rank.nunique()
fact("distinct_fires_simulated", int(2 * distinct.sum()), "ignition_draws.csv")
fact("fire_samples_reused", int(2 * draws.resampled.sum()), "ignition_draws.csv")
fact("fires_missing_before_reuse", len(missing), "missing_fires.csv")
fact("squares_with_reused_ignitions", int((distinct < 32).sum()), "ignition_draws.csv")
fact("min_distinct_ignitions_in_a_square", int(distinct.min()), "ignition_draws.csv")
fact("squares_with_under_10_distinct_ignitions", int((distinct < 10).sum()), "ignition_draws.csv")

# Road network inside each square: origins are road nodes, exits are where roads leave the square.
network = fires.groupby("grid_id")[["origin_count", "baseline_od_count"]].first()
gini_table = pd.read_csv(V4 / "strict_local_v2/gini/baseline_population_exit_gini.csv").set_index("grid_id")
gateways = json.loads((V4 / "square_boundary_gateways/gateways.json").read_text(encoding="utf-8"))
network["exits"] = pd.Series({g["grid_id"]: len(g["exits"]) for g in gateways}).reindex(network.index)
network["directed_edges"] = gini_table.edge_count.reindex(network.index)
population = pd.read_csv(V4 / "square_origin_population/grid_population_audit.csv").set_index("grid_id")
network["residents"] = population.raster_population.reindex(network.index)

fact("origin_nodes_total", int(network.origin_count.sum()), "G1500_*.csv origin_count")
fact("origin_nodes_median_per_square", float(network.origin_count.median()), "G1500_*.csv origin_count")
fact("origin_nodes_min_max", f"{network.origin_count.min()}-{network.origin_count.max()}", "G1500_*.csv origin_count")
fact("directed_edges_total", int(network.directed_edges.sum()), "baseline_population_exit_gini.csv edge_count")
fact("directed_edges_median_per_square", float(network.directed_edges.median()), "baseline_population_exit_gini.csv edge_count")
fact("exits_total", int(network.exits.sum()), "gateways.json")
fact("exits_median_per_square", float(network.exits.median()), "gateways.json")
fact("origin_exit_pairs_total", int(network.baseline_od_count.sum()), "G1500_*.csv baseline_od_count")
fact("residents_total", float(network.residents.sum()), "grid_population_audit.csv raster_population")
fact("residents_median_per_square", float(network.residents.median()), "grid_population_audit.csv raster_population")

display(network.describe().T[["min", "50%", "mean", "max"]].round(1))
pd.DataFrame(FACTS)

# %% [markdown]
# ## 2. Dynamic indicators, vulnerability and the eight classes
#
# For each square and snapshot the four indicators are averaged over the 64 fire samples, and the area under
# each curve is divided by 120 minutes, so every AUC lies between 0 (lost at once) and 1 (no loss).
# Vulnerability is `V = 1 − mean(AUC)`. Hazard `H` is the area-weighted CAL FIRE Fire Hazard Severity Zone score.
# A square is "high" on a dimension when it is at or above the mean of that dimension across squares.
#
# Exposure `P` is the mean number of residents assigned to road nodes reached by fire within 120 minutes
# under the 60 m road-closure rule, computed by `paper_draft/extensions/extended_egress.py` using the V4
# functions. The V4 burned-footprint count is retained as `P_burn` and compared in section 6.
#
# The cell recomputes everything from the per-fire tables and checks it against the stored V4 tables.

# %%
curves = fires.groupby(["grid_id", "minute"])[METRICS].mean()
auc = pd.DataFrame(
    {m: curves[m].unstack("minute").apply(lambda row: np.trapezoid(row.to_numpy(), x=MINUTES) / 120, axis=1)
     for m in METRICS})
stored_auc = pd.read_csv(RES / "square_auc.csv").set_index("grid_id")
if FIRESET == "v4":
    assert np.allclose(auc, stored_auc[METRICS], equal_nan=True), "AUC differs from square_auc.csv"

indicators = pd.read_csv(PROFILE / "square_indicators.csv").set_index("grid_id")      # hazard: independent of the fires
if FIRESET == "v4":
    exposure_by_fire = pd.read_csv(PROFILE / "exposed_population_by_fire.csv")
else:                                                                                 # same computation, corrected fires
    exposure_by_fire = pd.read_csv(EXT / "exposure_ref240.csv").query("horizon == 120").rename(
        columns={"exposed_population": "exposed_population_120", "burned_area_m2": "burned_area_m2_120"})
fire_table = pd.read_csv(EXT / "reference120_fires.csv").sort_values(["grid_id", "ignition_rank", "wind"])
per_square = fire_table.groupby("grid_id")[METRICS + ["pop_total", "pop_closed", "pop_unsafe", "pop_unsafe_at_0"]].mean()
assert np.allclose(per_square[METRICS], auc, equal_nan=True), "extension run differs from the V4 indicators"

scores = auc.copy()
scores["H"] = indicators.fire_hazard_area_score
scores["P_burn"] = exposure_by_fire.groupby("grid_id").exposed_population_120.mean()    # V4 definition
scores["P_people"] = per_square.pop_closed                                              # definition used here
scores["P"] = scores.P_people / scores.P_people.max()
scores["V"] = 1 - scores[METRICS].mean(axis=1, skipna=False)
scores["Q"] = scores.H * scores.P * scores.V
AXES3 = ["H", "P", "V"]
thresholds = scores[AXES3].mean()
defined = scores[AXES3].notna().all(axis=1)
high = scores[AXES3].ge(thresholds)
scores["class_code"] = (4 * high.H + 2 * high.P + 1 * high.V).where(defined)
scores["class_label"] = (high.H.map({True: "H", False: "L"}) + high.P.map({True: "H", False: "L"})
                         + high.V.map({True: "H", False: "L"})).where(defined)


# Check against the stored V4 table: same V, and the same classes when the V4 exposure definition is used.
stored = pd.read_csv(PROFILE / "square_composite_scores.csv").set_index("grid_id")
P_burn_normalised = scores.P_burn / scores.P_burn.max()
v4_high_P = P_burn_normalised >= P_burn_normalised.mean()
v4_code = (4 * high.H + 2 * v4_high_P + 1 * high.V).where(defined)
if FIRESET == "v4":
    assert np.allclose(scores.V, stored.vulnerability, equal_nan=True)
    assert np.allclose(P_burn_normalised, stored.exposure_normalized)
    assert (v4_code.dropna().astype(int) == stored["class"].dropna().astype(int)).all()
scores["class_label_v4"] = (high.H.map({True: "H", False: "L"}) + v4_high_P.map({True: "H", False: "L"})
                            + high.V.map({True: "H", False: "L"})).where(defined)
for label, count in scores.class_label_v4.value_counts().items():
    fact(f"v4_class_{label}_squares", int(count), f"classes of the {FIRESET} fires with the V4 exposure definition"
         + (" (equal to the V4 README)" if FIRESET == "v4" else ""))
fact("class_agreement_with_v4_exposure", float((scores.class_code[defined] == v4_code[defined]).mean()),
     "share of squares in the same class under both exposure definitions")

undefined = scores.index[~defined].tolist()
fact("squares_with_undefined_vulnerability", len(undefined), "efficiency undefined (zero baseline) in " + ",".join(undefined))
for axis in AXES3:
    fact(f"threshold_{axis}", float(thresholds[axis]), "mean over squares")
    fact(f"squares_high_{axis}", int(high.loc[defined, axis].sum()), "at or above the mean")
fact("V_median", float(scores.V.median()), "recomputed")
fact("V_max", float(scores.V.max()), "recomputed")
fact("V_zero_squares", int((scores.V == 0).sum()), "recomputed")
fact("H_zero_squares", int((scores.H == 0).sum()), "square_indicators.csv")
REF_SOURCE = f"{EXT.relative_to(ROOT).as_posix()}/reference120_fires.csv pop_closed"
BURN_SOURCE = ("experiment_v4 exposed_population_by_fire.csv" if FIRESET == "v4"
               else f"{EXT.relative_to(ROOT).as_posix()}/exposure_ref240.csv horizon 120")
fact("P_people_max", float(scores.P_people.max()), REF_SOURCE)
fact("P_people_sum_over_squares", float(scores.P_people.sum()), REF_SOURCE)
fact("P_zero_squares", int((scores.P_people == 0).sum()), REF_SOURCE)
fact("P_burn_max", float(scores.P_burn.max()), BURN_SOURCE)
fact("P_burn_sum_over_squares", float(scores.P_burn.sum()), BURN_SOURCE)
for m in METRICS:
    fact(f"min_AUC_{m}", float(scores[m].min()), "recomputed")

class_counts = scores.class_label.value_counts().reindex(
    ["LLL", "LLH", "LHL", "LHH", "HLL", "HLH", "HHL", "HHH"]).fillna(0).astype(int)
for label, count in class_counts.items():
    fact(f"class_{label}_squares", int(count), "hazard / exposure / vulnerability, recomputed")
class_table = class_counts.rename("squares").to_frame()
class_table["residents"] = network.residents.groupby(scores.class_label).sum().reindex(class_table.index).round(0)
class_table["mean V"] = scores.groupby("class_label").V.mean().reindex(class_table.index).round(3)
class_table["mean exposed residents"] = scores.groupby("class_label").P_people.mean().reindex(class_table.index).round(2)
class_table["median origin nodes"] = network.origin_count.groupby(scores.class_label).median().reindex(class_table.index)
class_table["median exits"] = network.exits.groupby(scores.class_label).median().reindex(class_table.index)
class_table.index.name = "hazard / exposure / vulnerability"
fact("LLH_median_origin_nodes", float(class_table.loc["LLH", "median origin nodes"]), "low hazard, low exposure, high vulnerability squares")
fact("LLH_median_exits", float(class_table.loc["LLH", "median exits"]), "low hazard, low exposure, high vulnerability squares")
fact("HHH_residents", float(class_table.loc["HHH", "residents"]), "residents of the squares high on all three")
fact("highV_residents", float(network.residents[high.V & defined].sum()), "residents of the squares with high V")
fact("spearman_V_origin_nodes", float(spearmanr(scores.V[defined], network.origin_count[defined])[0]), "110 squares")
fact("spearman_V_exits", float(spearmanr(scores.V[defined], network.exits[defined])[0]), "110 squares")
fact("spearman_V_residents", float(spearmanr(scores.V[defined], network.residents[defined])[0]), "110 squares")
class_table

# %% [markdown]
# ### Figure 1: where hazard, exposure and vulnerability are high

# %%
def square_corner_km(grid_id):
    """Lower-left corner in UTM zone 10N kilometres; the grid id encodes column and row of the 1.5 km grid."""
    _, col, row = grid_id.split("_")
    return int(col) * 1.5, int(row) * 1.5


X0 = min(square_corner_km(g)[0] for g in squares)
Y0 = min(square_corner_km(g)[1] for g in squares)


def draw_squares(ax, colours, title):
    for grid_id, colour in colours.items():
        x, y = square_corner_km(grid_id)
        ax.add_patch(Rectangle((x - X0, y - Y0), 1.5, 1.5, facecolor=colour, edgecolor="white", linewidth=0.4))
    ax.set_xlim(-0.3, max(square_corner_km(g)[0] for g in squares) - X0 + 1.8)
    ax.set_ylim(-0.3, max(square_corner_km(g)[1] for g in squares) - Y0 + 1.8)
    ax.set_aspect("equal")
    ax.set_title(title, loc="left")
    ax.set_xticks([]); ax.set_yticks([])
    for side in ax.spines.values():
        side.set_visible(False)


def continuous_map(ax, values, title, label, cmap="cividis_r"):
    cm = plt.get_cmap(cmap)
    vmax = values.max()
    colours = {g: (cm(v / vmax) if np.isfinite(v) else "#dddddd") for g, v in values.items()}
    draw_squares(ax, colours, title)
    mappable = plt.cm.ScalarMappable(norm=plt.Normalize(0, vmax), cmap=cm)
    plt.colorbar(mappable, ax=ax, shrink=0.62, pad=0.02, label=label)


fig, axs = plt.subplots(2, 2, figsize=(6.2, 6.5), layout="constrained")
continuous_map(axs[0, 0], scores.H, "(a) Hazard H", "CAL FIRE hazard score")
continuous_map(axs[0, 1], scores.P_people, "(b) Exposure P", "residents reached by fire")
continuous_map(axs[1, 0], scores.V, "(c) Vulnerability V", "1 − mean AUC")

# (d) colour = hazard and vulnerability, dot = high exposure
HV_COLOURS = {"LL": "#e6e6e6", "LH": SKY, "HL": ORANGE, "HH": RED}
class_colours = {g: (HV_COLOURS[lab[0] + lab[2]] if isinstance(lab, str) else "white")
                 for g, lab in scores.class_label.items()}
draw_squares(axs[1, 1], class_colours, "(d) Eight classes")
for grid_id, lab in scores.class_label.items():
    x, y = square_corner_km(grid_id)
    if not isinstance(lab, str):
        axs[1, 1].add_patch(Rectangle((x - X0, y - Y0), 1.5, 1.5, facecolor="white", edgecolor=GREY,
                                      hatch="///", linewidth=0.4))
    elif lab[1] == "H":
        axs[1, 1].plot(x - X0 + 0.75, y - Y0 + 0.75, "o", color=BLACK, markersize=3.2)
fig.legend(handles=[
    Patch(color=HV_COLOURS["LL"], label="low H, low V"), Patch(color=HV_COLOURS["LH"], label="low H, high V"),
    Patch(color=HV_COLOURS["HL"], label="high H, low V"), Patch(color=HV_COLOURS["HH"], label="high H, high V"),
    Line2D([], [], marker="o", color=BLACK, linestyle="", markersize=3.2, label="high exposure P"),
    Patch(facecolor="white", edgecolor=GREY, hatch="///", label="V undefined")],
    loc="outside lower center", frameon=False, fontsize=7.5, ncol=3, columnspacing=1.2)
for ax in axs.flat:  # 3 km scale bar
    ax.plot([0, 3], [-0.1, -0.1], color=BLACK, linewidth=2, clip_on=False)
    ax.text(1.5, 0.15, "3 km", ha="center", va="bottom", fontsize=8)
fig.savefig(FIGDIR / "fig1_maps.png")
plt.show()

# %% [markdown]
# **Figure 1.** The 111 study squares (1.5 km) in Berkeley and Oakland, north up. (a) Hazard: share of the square
# in CAL FIRE Fire Hazard Severity Zones, weighted 1 / 0.67 / 0.33 for very high / high / moderate. (b) Exposure:
# residents at road nodes that fire reaches within 120 minutes, mean of 64 fire samples. (c) Vulnerability:
# one minus the mean normalised area under the Safety, Connectivity, Reliability and Efficiency curves.
# (d) The eight classes: colour gives hazard and vulnerability (high = at or above the mean of the 111 squares),
# a dot marks high exposure. Hazard and vulnerability concentrate in the eastern hills, while exposure is
# highest where dense housing meets the hills.

# %% [markdown]
# ### Figure 2: how egress degrades during the fire

# %%
top23 = scores.V.nlargest(23).index
by_square = {m: curves[m].unstack("minute") for m in METRICS}
by_wind = fires[fires.grid_id.isin(top23)].groupby(["wind", "minute"])[METRICS].mean()

fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.5), layout="constrained", sharey=True)
for ax, m in zip(axs, METRICS):
    table = by_square[m].dropna()
    ax.fill_between(MINUTES, table.quantile(0.1), table.quantile(0.9), color=GREY, alpha=0.35, linewidth=0)
    ax.plot(MINUTES, table.mean(), color=BLACK, linewidth=1.6)
    ax.plot(MINUTES, table.reindex(top23).mean(), color=RED, linewidth=1.6)
    ax.plot(MINUTES, by_wind.loc["diablo", m], color=RED, linewidth=0.9, linestyle="--")
    ax.plot(MINUTES, by_wind.loc["onshore", m], color=RED, linewidth=0.9, linestyle=":")
    ax.set_title(m.capitalize())
    ax.set_xticks([0, 40, 80, 120])
    ax.set_xlabel("Minutes after ignition")
    ax.grid(alpha=0.25, linewidth=0.5)
axs[0].set_ylabel("Share retained")
axs[0].set_ylim(0.72, 1.005)
fig.legend(handles=[
    Line2D([], [], color=BLACK, linewidth=1.6, label="all squares, mean"),
    Patch(color=GREY, alpha=0.35, label="all squares, 10–90%"),
    Line2D([], [], color=RED, linewidth=1.6, label="23 most vulnerable"),
    Line2D([], [], color=RED, linewidth=0.9, linestyle="--", label="23 most vulnerable, Diablo wind"),
    Line2D([], [], color=RED, linewidth=0.9, linestyle=":", label="23 most vulnerable, onshore wind")],
    loc="outside lower center", ncol=3, frameon=False, fontsize=7.5)
fig.savefig(FIGDIR / "fig2_degradation.png")
plt.show()

end = {m: by_square[m][120] for m in METRICS}
for m in METRICS:
    fact(f"{m}_at_120min_all_squares_mean", float(end[m].mean()), "G1500_*.csv")
    fact(f"{m}_at_120min_top23_mean", float(end[m].reindex(top23).mean()), "G1500_*.csv")
    fact(f"{m}_at_120min_worst_square", float(end[m].min()), "G1500_*.csv")
fact("top23_share_of_total_vulnerability", float(scores.V.nlargest(23).sum() / scores.V.sum()), "recomputed")

# %% [markdown]
# **Figure 2.** Mean egress indicators during the first 120 minutes of a fire. Black: mean over all squares, with the
# band between the 10th and 90th percentile of squares. Red: mean of the 23 most vulnerable squares (top 20%),
# split by wind profile (dashed Diablo, dotted onshore). Each square contributes the mean of its 64 fire samples.
# Losses are small for the typical square and concentrated in a minority of squares, where they grow almost
# linearly with time and are still growing at 120 minutes.

# %% [markdown]
# ### Figure 3: the three dimensions carry different information

# %%
relation = scores.loc[defined, AXES3 + METRICS]
spearman = relation.corr(method="spearman")
pearson = relation.corr(method="pearson")
for a, b in [("H", "V"), ("H", "P"), ("P", "V")]:
    fact(f"spearman_{a}_{b}", float(spearman.loc[a, b]), "recomputed, 110 squares")
    fact(f"pearson_{a}_{b}", float(pearson.loc[a, b]), "recomputed, 110 squares")
auc_corr = scores.loc[defined, METRICS].corr(method="pearson").to_numpy()[np.triu_indices(4, 1)]
fact("pearson_between_AUCs_min", float(auc_corr.min()), "recomputed")
fact("pearson_between_AUCs_max", float(auc_corr.max()), "recomputed")

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), layout="constrained", width_ratios=[1.25, 1, 1.05])
ax = axs[0]
subset = scores[defined]
ax.scatter(subset.H, subset.V, s=14 + 60 * subset.P, c=np.where(subset.P >= thresholds.P, RED, BLUE),
           alpha=0.75, linewidth=0.3, edgecolor="white")
ax.axvline(thresholds.H, color=GREY, linewidth=0.8, linestyle="--")
ax.axhline(thresholds.V, color=GREY, linewidth=0.8, linestyle="--")
ax.set_xlabel("Hazard H"); ax.set_ylabel("Vulnerability V")
ax.set_title("(a) Squares", loc="left")
ax.legend(handles=[Line2D([], [], marker="o", color=RED, linestyle="", markersize=5, label="high exposure P"),
                   Line2D([], [], marker="o", color=BLUE, linestyle="", markersize=5, label="low exposure P"),
                   Line2D([], [], color=GREY, linewidth=0.8, linestyle="--", label="mean (class threshold)")],
          frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(0.2, 1.03))

ax = axs[1]
labels = ["H", "P", "V", "S", "C", "R", "E"]
image = ax.imshow(spearman.to_numpy(), vmin=-1, vmax=1, cmap="PuOr_r")
ax.set_xticks(range(7), labels); ax.set_yticks(range(7), labels)
for i in range(7):
    for j in range(7):
        value = spearman.to_numpy()[i, j]
        ax.text(j, i, f"{value:.1f}".replace("-0.0", "0.0"), ha="center", va="center", fontsize=7,
                color="white" if abs(value) > 0.6 else BLACK)
ax.set_title("(b) Spearman correlation", loc="left")
for side in ax.spines.values():
    side.set_visible(False)

ax = axs[2]
bar_colours = [HV_COLOURS[lab[0] + lab[2]] for lab in class_counts.index]
ax.barh(range(8), class_counts.to_numpy(), color=bar_colours, edgecolor=BLACK, linewidth=0.4)
ax.set_yticks(range(8), [f"{lab[0]} / {lab[1]} / {lab[2]}" for lab in class_counts.index])
ax.invert_yaxis()
for i, count in enumerate(class_counts.to_numpy()):
    ax.text(count + 0.8, i, str(count), va="center", fontsize=8)
ax.set_xlabel("Squares"); ax.set_xlim(0, class_counts.max() * 1.18)
ax.set_title("(c) Classes H / P / V", loc="left")
fig.savefig(FIGDIR / "fig3_dimensions.png")
plt.show()
spearman.round(2)

# %% [markdown]
# **Figure 3.** Hazard, exposure and vulnerability are not interchangeable. (a) Vulnerability against hazard for the
# 110 squares with a defined score; marker area grows with exposure and red marks high exposure; dashed lines are
# the class thresholds (means). (b) Spearman rank correlation between hazard H, exposure P, vulnerability V and the
# four AUCs (S Safety, C Connectivity, R Reliability, E Efficiency). (c) Number of squares in each of the eight
# classes, written as hazard / exposure / vulnerability with H high and L low. The four AUCs move together, so V is
# close to a single factor; exposure is nearly unrelated to both hazard and vulnerability.

# %% [markdown]
# ### How much do the classes depend on the threshold rule?
#
# All three dimensions are strongly right-skewed, so "at or above the mean" selects a tail. The table compares the
# mean rule of the main classification with two alternatives: at or above the median for exposure and
# vulnerability with any nonzero score for hazard (most squares have none, so its median is zero), and the top
# quarter of squares.

# %%
def classify(rule):
    if rule == "mean":
        flags = high.copy()                     # the main classification (H and P means over all 111 squares)
    elif rule == "median":
        cut = scores.loc[defined, AXES3].median()
        flags = scores[AXES3].ge(cut)
        flags["H"] = scores.H > 0
    else:  # top quarter
        cut = scores.loc[defined, AXES3].quantile(0.75)
        flags = scores[AXES3].ge(cut)
    return flags[defined]


rules = {rule: classify(rule) for rule in ["mean", "median", "top quarter"]}
rows = []
for rule, flags in rules.items():
    code = 4 * flags.H + 2 * flags.P + flags.V
    reference = 4 * rules["mean"].H + 2 * rules["mean"].P + rules["mean"].V
    rows.append({"rule": rule, "high H": int(flags.H.sum()), "high P": int(flags.P.sum()), "high V": int(flags.V.sum()),
                 "high on all three": int((code == 7).sum()),
                 "same class as mean rule": float((code == reference).mean())})
threshold_table = pd.DataFrame(rows).set_index("rule")
for rule in ["median", "top quarter"]:
    key = rule.replace(" ", "_")
    fact(f"class_agreement_mean_vs_{key}", float(threshold_table.loc[rule, "same class as mean rule"]), "threshold sensitivity")
    fact(f"HHH_squares_{key}_rule", int(threshold_table.loc[rule, "high on all three"]), "threshold sensitivity")
hhh_sets = [set(flags.index[(flags.H & flags.P & flags.V)]) for flags in rules.values()]
fact("HHH_squares_under_all_three_rules", len(set.intersection(*hhh_sets)), "threshold sensitivity")
threshold_table.round(3)

# %% [markdown]
# ## 3. Is the ranking stable with 64 fire samples per square?
#
# Following `experiment_v4/src/analyze_square_profiles.py`: take the first 8, 10, 16, 32 or 64 fire samples of each
# square, resample ignition pairs (both winds together) with replacement 2,000 times, and compare each resampled
# ranking with the original one. Reported are the 10th percentile of the Spearman correlation and of the Jaccard
# overlap of the 23 extreme squares. The first cell reproduces the stored table with the same random seeds.

# %%
wide = fires.set_index(["grid_id", "ignition_rank", "wind", "minute"])[METRICS]
cube = wide.to_numpy().reshape(len(squares), 32, 2, len(MINUTES), 4)
fire_auc = np.trapezoid(cube, x=MINUTES, axis=3) / 120                       # square, ignition, wind, metric
burn_cube = (exposure_by_fire.sort_values(["grid_id", "ignition_rank", "wind"])
             .exposed_population_120.to_numpy().reshape(len(squares), 32, 2))
node_cube = fire_table.pop_closed.to_numpy().reshape(len(squares), 32, 2)
# square, ignition, [S, C, R, E, exposed residents]; one array per exposure definition
pairs_v4 = np.concatenate([fire_auc.mean(axis=2), burn_cube.mean(axis=2)[..., None]], axis=2)
pairs = np.concatenate([fire_auc.mean(axis=2), node_cube.mean(axis=2)[..., None]], axis=2)
P_MAX = scores.P_people.max()
HAZARD = scores.H.to_numpy()
NAMES = METRICS + ["exposed_population_120", "exposure_normalized", "vulnerability", "composite_score"]


def derived(x, p_max):
    """From (..., 5) means of [S, C, R, E, exposed people] to the eight ranked quantities."""
    vulnerability = 1 - x[..., :4].mean(axis=-1)
    exposure = x[..., 4] / p_max
    return np.stack([*[x[..., i] for i in range(5)], exposure, vulnerability, HAZARD * exposure * vulnerability], axis=-1)


def class_of(x, p_threshold):
    return (4 * (HAZARD >= thresholds.H) + 2 * (x[..., 5] >= p_threshold) + (x[..., 6] >= thresholds.V))


def rank_stability(reference, boot, label, p_threshold):
    rows = []
    for j, name in enumerate(NAMES):
        valid = np.isfinite(reference[:, j])
        a, b = reference[valid, j], boot[:, valid, j]
        if j < 4:                      # for the AUCs the extreme squares are the lowest ones
            a, b = -a, -b
        ar, br = rankdata(a), rankdata(b, axis=1)
        ar = ar - ar.mean(); br = br - br.mean(axis=1, keepdims=True)
        norm = np.linalg.norm(ar) * np.linalg.norm(br, axis=1)
        rho = np.divide(br @ ar, norm, out=np.full(len(b), np.nan), where=norm > 0)
        top = np.argsort(-a, kind="stable")[:23]
        boot_top = np.argsort(-b, axis=1, kind="stable")[:, :23]
        shared = np.isin(boot_top, top).sum(axis=1)
        rows.append({"metric": name, "sample": label, "spearman_p10": np.nanpercentile(rho, 10),
                     "jaccard_p10": np.percentile(shared / (46 - shared), 10)})
    valid = np.isfinite(reference[:, 6])
    agree = (class_of(boot, p_threshold)[:, valid] == class_of(reference, p_threshold)[valid]).mean(axis=1)
    return rows, np.percentile(agree, 10)


def stability_by_sample_size(pair_array, p_max, p_threshold):
    stability_rows, class_rows = [], []
    for k in (8, 10, 16, 32, 64):
        n = k // 2
        sample = pair_array[:, :n]
        rng = np.random.default_rng(20261106 + k)
        index = rng.integers(n, size=(len(squares), 2000, n))
        boot = derived(sample[np.arange(len(squares))[:, None, None], index].mean(axis=2).transpose(1, 0, 2), p_max)
        rows, agreement = rank_stability(derived(sample.mean(axis=1), p_max), boot, k, p_threshold)
        stability_rows += rows
        class_rows.append({"fires": k, "agreement_p10": agreement})
    return pd.DataFrame(stability_rows).rename(columns={"sample": "fires"}), pd.DataFrame(class_rows)


# Check: with the V4 exposure definition the stored V4 stability tables are reproduced exactly.
check, check_class = stability_by_sample_size(pairs_v4, scores.P_burn.max(), P_burn_normalised.mean())
if FIRESET == "v4":
    stored_stability = pd.read_csv(PROFILE / "bootstrap_indicator_stability.csv")
    merged = check.merge(stored_stability, on=["metric", "fires"], suffixes=("", "_stored"))
    assert len(merged) == len(stored_stability)
    assert np.allclose(merged.spearman_p10, merged.spearman_p10_stored) and np.allclose(merged.jaccard_p10, merged.jaccard_p10_stored)
    stored_class = pd.read_csv(PROFILE / "bootstrap_class_stability.csv")
    assert np.allclose(check_class.agreement_p10, stored_class.agreement_p10)

# Reported: the same test with the exposure definition used in this paper.
stability, class_stability = stability_by_sample_size(pairs, P_MAX, thresholds.P)

at64 = stability[stability.fires == 64]
fact("stability64_spearman_p10_min", float(at64.spearman_p10.min()), "bootstrap, 2000 resamples")
fact("stability64_spearman_p10_max", float(at64.spearman_p10.max()), "bootstrap, 2000 resamples")
fact("stability64_jaccard_p10_min", float(at64.jaccard_p10.min()), "bootstrap, 2000 resamples")
fact("stability64_jaccard_p10_max", float(at64.jaccard_p10.max()), "bootstrap, 2000 resamples")
fact("stability64_class_agreement_p10", float(class_stability.agreement_p10.iloc[-1]), "bootstrap, 2000 resamples")
for name, key in [("vulnerability", "V"), ("exposed_population_120", "P"), ("composite_score", "Q"), ("efficiency", "efficiency")]:
    row = at64.set_index("metric").loc[name]
    fact(f"stability64_{key}_spearman_p10", float(row.spearman_p10), "bootstrap, 2000 resamples")
    fact(f"stability64_{key}_jaccard_p10", float(row.jaccard_p10), "bootstrap, 2000 resamples")
fact("stability64_quantities_below_jaccard_level", int((at64.jaccard_p10 < 0.75).sum()), "of eight ranked quantities, level 0.75")
fact("stability32_quantities_below_spearman_level", int((stability[stability.fires == 32].spearman_p10 < 0.90).sum()), "of eight ranked quantities, level 0.90")
at64.set_index("metric")[["spearman_p10", "jaccard_p10"]].round(3)

# %% [markdown]
# ### A stricter version: resample only distinct ignitions
#
# In 26 squares fewer than 32 ignition cells exist, and the 64 samples repeat some fires. Treating repeats as
# independent overstates how much is known about those squares. Here each square is represented by its distinct
# ignitions only: the reference is their mean, and the bootstrap resamples among them.

# %%
is_original = (draws.sort_values(["grid_id", "ignition_rank"]).resampled.to_numpy()
               .reshape(len(squares), 32) == False)                           # noqa: E712
distinct_reference = np.stack([pairs[i, is_original[i]].mean(axis=0) for i in range(len(squares))])
rng = np.random.default_rng(20261117)
distinct_boot = np.empty((2000, len(squares), 5))
for i in range(len(squares)):
    own = pairs[i, is_original[i]]
    distinct_boot[:, i] = own[rng.integers(len(own), size=(2000, len(own)))].mean(axis=1)
rows, distinct_agreement = rank_stability(derived(distinct_reference, P_MAX), derived(distinct_boot, P_MAX),
                                          "distinct", thresholds.P)
distinct_stability = pd.DataFrame(rows)

shift = np.abs(derived(distinct_reference, P_MAX)[:, 6] - scores.V.to_numpy())
changed = (class_of(derived(distinct_reference, P_MAX), thresholds.P)
           != class_of(derived(pairs.mean(axis=1), P_MAX), thresholds.P))[defined.to_numpy()]
fact("distinct_spearman_p10_min", float(distinct_stability.spearman_p10.min()), "distinct-ignition bootstrap")
fact("distinct_spearman_p10_max", float(distinct_stability.spearman_p10.max()), "distinct-ignition bootstrap")
fact("distinct_jaccard_p10_min", float(distinct_stability.jaccard_p10.min()), "distinct-ignition bootstrap")
fact("distinct_jaccard_p10_max", float(distinct_stability.jaccard_p10.max()), "distinct-ignition bootstrap")
fact("distinct_class_agreement_p10", float(distinct_agreement), "distinct-ignition bootstrap")
fact("distinct_max_abs_change_in_V", float(np.nanmax(shift)), "distinct ignitions vs 64 samples")
fact("distinct_squares_changing_class", int(changed.sum()), "distinct ignitions vs 64 samples")
fact("reused_squares_among_top23_V", int((distinct.reindex(top23) < 32).sum()), "ignition_draws.csv")

SHOWN = {"vulnerability": ("Vulnerability V", RED, "o"), "exposed_population_120": ("Exposure P", BLUE, "s"),
         "composite_score": ("Composite H·P·V", GREEN, "^"), "safety": ("Safety AUC", GREY, "v"),
         "reliability": ("Reliability AUC", ORANGE, "D")}
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), layout="constrained")
for ax, column, bar, ylabel in zip(axs, ["spearman_p10", "jaccard_p10"], [0.90, 0.75],
                                   ["Spearman with full ranking\n(10th percentile)",
                                    "Jaccard overlap of 23 extreme squares\n(10th percentile)"]):
    for name, (label, colour, marker) in SHOWN.items():
        g = stability[stability.metric == name]
        ax.plot(g.fires, g[column], color=colour, marker=marker, markersize=4, linewidth=1.2, label=label)
        d = distinct_stability[distinct_stability.metric == name]
        ax.plot([110], d[column], color=colour, marker=marker, markersize=5, markerfacecolor="white", linestyle="")
    ax.axhline(bar, color=BLACK, linewidth=0.8, linestyle="--")
    ax.axvline(84, color=GREY, linewidth=0.5)
    ax.set_xscale("log"); ax.set_xticks([8, 10, 16, 32, 64, 110],["8", "10", "16", "32", "64", "distinct\nonly"])
    ax.minorticks_off()
    ax.set_xlabel("Fire samples per square"); ax.set_ylabel(ylabel)
    ax.set_ylim(0.5, 1.01); ax.grid(alpha=0.25, linewidth=0.5)
axs[0].set_title("(a) Whole ranking", loc="left"); axs[1].set_title("(b) Top 20% of squares", loc="left")
axs[1].legend(frameon=False, fontsize=7.5, loc="lower right")
fig.savefig(FIGDIR / "fig4_stability.png")
plt.show()
distinct_stability.set_index("metric")[["spearman_p10", "jaccard_p10"]].round(3)

# %% [markdown]
# **Figure 4.** Stability of the square ranking against the choice of ignitions. For each sample size, ignition pairs
# are resampled with replacement 2,000 times within every square; shown is the 10th percentile of (a) the Spearman
# correlation with the original ranking and (b) the Jaccard overlap of the 23 most extreme squares. Dashed lines are
# the acceptance levels 0.90 and 0.75. Open markers repeat the test using only distinct ignitions, which matters for
# the 26 squares that have fewer than 32 candidate ignition cells.

# %% [markdown]
# ## 4. Do the squares form natural groups? PCA and K-means
#
# This repeats the analysis of `src/community_clustering.py`, `cluster_diagnostics.py`, `clustering_stability.py` and
# `compare_clusters.py` by Adair2299 (branch `gcliu/vulnerability-analysis`), which used the earlier simplified fire
# model and four other indicators, on the current indicators. Features are standardised; K-means uses 20 restarts.

# %%
FEATURE_SETS = {
    "four AUCs": METRICS,
    "H, P, V": AXES3,
}
cluster_data = scores[defined]
cluster_rows, labels_k = [], {}
for set_name, columns in FEATURE_SETS.items():
    X = StandardScaler().fit_transform(cluster_data[columns])
    for k in range(2, 7):
        base = KMeans(n_clusters=k, random_state=42, n_init=20).fit_predict(X)
        seeds = [adjusted_rand_score(base, KMeans(n_clusters=k, random_state=s, n_init=20).fit_predict(X))
                 for s in range(100)]
        cluster_rows.append({"features": set_name, "K": k, "silhouette": silhouette_score(X, base),
                             "cluster sizes": sorted(np.bincount(base).tolist(), reverse=True),
                             "seed ARI mean": np.mean(seeds), "seed ARI min": np.min(seeds)})
        labels_k[set_name, k] = pd.Series(base, index=cluster_data.index)
cluster_table = pd.DataFrame(cluster_rows).set_index(["features", "K"])

X_auc = StandardScaler().fit_transform(cluster_data[METRICS])
pca = PCA().fit(X_auc)
components = pca.transform(X_auc)
loadings = pd.DataFrame(pca.components_.T * np.sqrt(pca.explained_variance_), index=METRICS,
                        columns=[f"PC{i + 1}" for i in range(4)])
hpv_silhouette = cluster_table.loc["H, P, V"].silhouette.loc[2:5]
fact("kmeans_hpv_silhouette_min_k2_to_5", float(hpv_silhouette.min()), "K-means on H, P, V")
fact("kmeans_hpv_silhouette_max_k2_to_5", float(hpv_silhouette.max()), "K-means on H, P, V")
fact("pca_auc_variance_pc1", float(pca.explained_variance_ratio_[0]), "PCA of four standardised AUCs")
fact("pca_auc_variance_pc1_pc2", float(pca.explained_variance_ratio_[:2].sum()), "PCA of four standardised AUCs")
for k in (2, 3):
    row = cluster_table.loc[("four AUCs", k)]
    fact(f"kmeans_auc_k{k}_silhouette", float(row.silhouette), "K-means on four AUCs")
    fact(f"kmeans_auc_k{k}_sizes", "/".join(map(str, row["cluster sizes"])), "K-means on four AUCs")
    fact(f"kmeans_auc_k{k}_seed_ari_min", float(row["seed ARI min"]), "100 seeds")

# K = 2 on the AUCs against the vulnerability ranking and against the earlier clustering
k2 = labels_k["four AUCs", 2]
small = k2.value_counts().idxmin()
fact("kmeans_auc_k2_small_cluster_in_top_V", int((k2[scores.V.nlargest(int((k2 == small).sum())).index] == small).sum()),
     "members of the small cluster among the equally many highest-V squares")
legacy = pd.read_csv(DRAFT / "inputs/legacy_clustering/cluster_results.csv").set_index("grid_id")
shared = cluster_data.index.intersection(legacy.index)
fact("legacy_clusters_sizes", "/".join(map(str, sorted(legacy.cluster.value_counts().tolist(), reverse=True))),
     "legacy cluster_results.csv")
fact("ari_new_k2_vs_legacy_k2", float(adjusted_rand_score(legacy.cluster[shared], k2[shared])), f"{len(shared)} shared squares")
legacy_columns = ["final_connectivity", "mean_efficiency", "disconnection_time", "fire_exposure"]
legacy_rho = [abs(spearmanr(legacy.loc[shared, c], scores.V[shared])[0]) for c in legacy_columns]
fact("max_abs_spearman_legacy_indicator_vs_V", float(max(legacy_rho)), f"{len(shared)} shared squares")

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), layout="constrained")
ax = axs[0]
for (set_name, colour, marker) in [("four AUCs", RED, "o"), ("H, P, V", BLUE, "s")]:
    ax.plot(range(2, 7), cluster_table.loc[set_name].silhouette, color=colour, marker=marker, markersize=4, label=set_name)
ax.set_xlabel("Number of clusters K"); ax.set_ylabel("Silhouette score"); ax.set_ylim(0, 1)
ax.set_xticks(range(2, 7)); ax.grid(alpha=0.25, linewidth=0.5)
ax.legend(frameon=False, title="Features", title_fontsize=8); ax.set_title("(a) Cluster quality", loc="left")

for ax, k, title in zip(axs[1:], (2, 3), ("(b) K = 2", "(c) K = 3")):
    lab = labels_k["four AUCs", k]
    order = lab.value_counts().index          # largest cluster first
    for rank, (cluster, colour) in enumerate(zip(order, [GREY, RED, BLUE])):
        members = (lab == cluster).to_numpy()
        ax.scatter(components[members, 0], components[members, 1], s=12, color=colour, alpha=0.8, linewidth=0,
                   label=f"cluster {rank + 1} (n = {members.sum()})")
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.0%})"); ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.0%})")
    ax.set_xlim(components[:, 0].min() - 0.8, components[:, 0].max() + 3.5)     # room for the legend
    ax.legend(frameon=False, fontsize=7.5, loc="center right", bbox_to_anchor=(1.0, 0.33)); ax.set_title(title, loc="left")
fig.savefig(FIGDIR / "fig5_clusters.png")
plt.show()
display(loadings.round(2))
display(cluster_table.round(3))
pd.crosstab(labels_k["four AUCs", 3].rename("K = 3 cluster"), cluster_data.class_label)

# %% [markdown]
# **Figure 5.** K-means on the standardised indicators of the 110 squares. (a) Silhouette score for K = 2 to 6 with the
# four AUCs and with hazard, exposure and vulnerability as features. (b, c) Squares on the first two principal
# components of the four AUCs, coloured by cluster for K = 2 and K = 3. The first component alone holds most of the
# variance, and the K = 2 solution separates a small tail of strongly affected squares from the rest rather than
# two groups of comparable size: the squares lie along a continuum, not in distinct types.

# %% [markdown]
# ## 5. What reduces the loss? Road protection and fuel clearing
#
# This experiment (L5-METHOD-015 and L5-SENS-016 in the team's ELMFIRE line) uses 22 target squares: the 12 with the
# highest loss and the 12 with the most affected residents (2 in both). In each square up to 10 road corridors are
# chosen on ignitions 1–16 (210 in all; three squares with sparse networks have 5, 7 and 8) and tested on ignitions
# 17–32. Loss is the share of road nodes that either burn or lose every
# route to an exit within 120 minutes (a simpler indicator than the four AUCs above). Options:
#
# - **A**: the chosen corridors never close, and neither do the junctions at their ends;
# - **A-arc**: the same corridors never close, but their end junctions can still burn;
# - **A-random**, **A-random-arc**: the same with as many random corridors;
# - **B60**, **B30**: wildland fuel is removed within 60 m or 30 m of the chosen corridors and the fires are simulated again.
#
# The effect is the mean over squares of (baseline − option) on the held-out fires; the interval is a bootstrap over
# ignitions within each square (2,000 resamples), as in the original analysis. For the share of V removed (next
# table), each resample recomputes both the reduction and the baseline it is divided by.

# %%
heldout = pd.read_csv(DRAFT / "inputs/mitigation/heldout_fires_by_radius.csv")
targets = pd.read_csv(ROOT / "contrib_priority_mitigation/fire_results/targets.csv").set_index("grid_id")
TARGET_SETS = {"high-loss squares": targets.index[targets.in_T1_high_risk],
               "most-affected squares": targets.index[targets.in_T2_most_affected],
               "all 22 squares": targets.index}
OPTIONS = ["A", "A-arc", "A-random", "A-random-arc", "B60", "B30"]
fact("mitigation_corridors_total", int(targets.corridors_chosen.sum()), "targets.csv corridors_chosen")
fact("mitigation_squares_with_10_corridors", int((targets.corridors_chosen == 10).sum()), "targets.csv corridors_chosen")
fact("mitigation_corridors_min", int(targets.corridors_chosen.min()), "targets.csv corridors_chosen")


def paired_effect(table, option, column, boot=2000, seed=20261103):
    keys = ["grid_id", "ignition_rank", "wind"]
    base = table[table.option == "baseline"].set_index(keys)[column]
    alternative = table[table.option == option].set_index(keys)[column]
    difference = (base - alternative.reindex(base.index)).dropna()
    per_ignition = difference.groupby(level=[0, 1]).mean()
    groups = [v.to_numpy() for _, v in per_ignition.groupby(level=0)]
    rng = np.random.default_rng(seed)
    resampled = np.array([np.mean([g[rng.integers(0, len(g), len(g))].mean() for g in groups]) for _ in range(boot)])
    return 100 * np.mean([g.mean() for g in groups]), 100 * np.percentile(resampled, 2.5), 100 * np.percentile(resampled, 97.5)


def paired_ratio_ci(table, option, column, boot=2000, seed=20261103):
    """Interval of mean(base - option) / mean(base) over squares, both resampled together by ignition."""
    keys = ["grid_id", "ignition_rank", "wind"]
    base = table[table.option == "baseline"].set_index(keys)[column]
    alternative = table[table.option == option].set_index(keys)[column].reindex(base.index)
    pair = pd.DataFrame({"base": base, "alt": alternative}).dropna().groupby(level=[0, 1]).mean()
    groups = [g.to_numpy() for _, g in pair.groupby(level=0)]
    rng = np.random.default_rng(seed)
    ratios = []
    for _ in range(boot):
        means = np.array([g[rng.integers(0, len(g), len(g))].mean(axis=0) for g in groups])
        ratios.append((means[:, 0] - means[:, 1]).mean() / means[:, 0].mean())
    return np.percentile(ratios, 2.5), np.percentile(ratios, 97.5)


def mitigation_table(radius):
    rows = []
    table = heldout[heldout.radius == radius]
    for set_name, members in TARGET_SETS.items():
        sub = table[table.grid_id.isin(members)]
        base = sub[sub.option == "baseline"].groupby("grid_id").loss_frac.mean()
        for option in OPTIONS:
            effect, low, high_ = paired_effect(sub, option, "loss_frac")
            burned = paired_effect(sub, option, "burn_frac", boot=1)[0]
            after = sub[sub.option == option].groupby("grid_id").loss_frac.mean()
            averted = ((base - after.reindex(base.index)) * targets.population.reindex(base.index)).sum()
            rows.append({"squares": set_name, "option": option, "baseline loss %": 100 * base.mean(),
                         "reduction pp": effect, "low": low, "high": high_, "of which burned nodes pp": burned,
                         "residents no longer affected": averted,
                         "baseline residents affected": (base * targets.population.reindex(base.index)).sum()})
    return pd.DataFrame(rows).set_index(["squares", "option"])


mitigation = mitigation_table(60)
union = mitigation.loc["all 22 squares"]
fact("mitigation_baseline_loss_pct_22", float(union["baseline loss %"].iloc[0]), "held-out fires, 60 m contact")
fact("mitigation_baseline_residents_22", float(union["baseline residents affected"].iloc[0]), "held-out fires, 60 m contact")
for option in OPTIONS:
    fact(f"mitigation_{option}_reduction_pp_22", float(union.loc[option, "reduction pp"]), "held-out fires, 60 m contact")
    fact(f"mitigation_{option}_ci_22", f"{union.loc[option, 'low']:.2f}-{union.loc[option, 'high']:.2f}", "bootstrap over ignitions")
    fact(f"mitigation_{option}_residents_22", float(union.loc[option, "residents no longer affected"]), "held-out fires, 60 m contact")
fact("share_of_A_effect_from_junctions", float(1 - union.loc["A-arc", "reduction pp"] / union.loc["A", "reduction pp"]), "A-arc vs A, 22 squares")
fact("share_of_A_residents_from_junctions", float(1 - union.loc["A-arc", "residents no longer affected"] / union.loc["A", "residents no longer affected"]), "A-arc vs A, 22 squares")
for set_name, key in [("high-loss squares", "T1"), ("most-affected squares", "T2")]:
    fact(f"mitigation_baseline_loss_pct_{key}", float(mitigation.loc[set_name, "baseline loss %"].iloc[0]), "held-out fires")
    for option in ["A", "A-arc", "A-random-arc", "B60"]:
        fact(f"mitigation_{option}_reduction_pp_{key}", float(mitigation.loc[(set_name, option), "reduction pp"]), "held-out fires")

by_radius = pd.DataFrame({radius: mitigation_table(radius).loc["all 22 squares", "reduction pp"]
                          for radius in (30, 60, 90, 120)})
for option in ["A-arc", "B30", "B60"]:
    for radius in (30, 60, 90, 120):
        fact(f"mitigation_{option}_reduction_pp_22_contact{radius}m", float(by_radius.loc[option, radius]), "held-out fires")
mitigation.round(2)

# %% [markdown]
# ### The same interventions measured with the four egress indicators
#
# The experiment above scores a fire by the share of road nodes lost. To check that its conclusion does not depend
# on that indicator, `paper_draft/extensions/extended_egress.py` recomputes Safety, Connectivity, Reliability and
# Efficiency for the same 22 squares and held-out fires, with the same exits and origin populations as the main
# analysis, under four of the options (the random-corridor options were not repeated). The tables in
# `paper_draft/extension_results/mitigation_*_fires.csv` hold one row per square and fire.

# %%
V4_OPTIONS =["A", "A-arc", "B60", "B30"]


def indicator_mitigation(folder):
    table = pd.concat([pd.read_csv(folder / f"mitigation_{o}_fires.csv").assign(option=o) for o in ["baseline"] + V4_OPTIONS],
                      ignore_index=True)
    table["V"] = 1 - table[METRICS].mean(axis=1)
    table["residents"] = table.pop_unsafe - table.pop_unsafe_at_0       # residents who lost every safe route
    rows = []
    for set_name, members in TARGET_SETS.items():
        sub = table[table.grid_id.isin(members)]
        base = sub[sub.option == "baseline"].groupby("grid_id")[["V", "residents"]].mean()
        for option in V4_OPTIONS:
            effect, low, high_ = paired_effect(sub, option, "V")
            share_low, share_high = paired_ratio_ci(sub, option, "V")
            after = sub[sub.option == option].groupby("grid_id")[["V", "residents"]].mean()
            rows.append({"squares": set_name, "option": option, "baseline V x100": 100 * base.V.mean(),
                         "reduction of V x100": effect, "low": low, "high": high_,
                         "share of V removed": effect / (100 * base.V.mean()),
                         "share low": share_low, "share high": share_high,
                         "baseline residents without safe route": base.residents.sum(),
                         "residents regaining a safe route": (base.residents - after.residents).sum(),
                         "share of residents": (base.residents - after.residents).sum() / base.residents.sum()})
    return pd.DataFrame(rows).set_index(["squares", "option"])


mitigation_v4 = indicator_mitigation(EXT)
union_v4 = mitigation_v4.loc["all 22 squares"]
union_v4_before = indicator_mitigation(EXT_V4).loc["all 22 squares"]      # same experiment with the fires as first run
union_v4_corrected = indicator_mitigation(EXT_CORRECTED).loc["all 22 squares"]   # ... and with only the building inputs corrected
for option in V4_OPTIONS:
    fact(f"mitigation_before_{option}_share_of_V_removed_22", float(union_v4_before.loc[option, "share of V removed"]), "fires as first run")
    fact(f"mitigation_before_{option}_share_of_residents_22", float(union_v4_before.loc[option, "share of residents"]), "fires as first run")
    fact(f"mitigation_corrected_{option}_share_of_V_removed_22", float(union_v4_corrected.loc[option, "share of V removed"]), "building inputs corrected only")
    fact(f"mitigation_corrected_{option}_share_of_residents_22", float(union_v4_corrected.loc[option, "share of residents"]), "building inputs corrected only")
    fact(f"mitigation_v4_{option}_share_of_V_ci_22", f"{100 * union_v4.loc[option, 'share low']:.0f}-{100 * union_v4.loc[option, 'share high']:.0f}", "bootstrap over ignitions, percent")
fact("mitigation_v4_baseline_V_22", float(union_v4["baseline V x100"].iloc[0] / 100), f"{EXTNAME}/mitigation_baseline_fires.csv")
fact("mitigation_v4_baseline_residents_22", float(union_v4["baseline residents without safe route"].iloc[0]), f"{EXTNAME}/mitigation_baseline_fires.csv")
for option in V4_OPTIONS:
    fact(f"mitigation_v4_{option}_share_of_V_removed_22", float(union_v4.loc[option, "share of V removed"]), EXTNAME)
    fact(f"mitigation_v4_{option}_share_of_residents_22", float(union_v4.loc[option, "share of residents"]), EXTNAME)
    fact(f"mitigation_v4_{option}_residents_22", float(union_v4.loc[option, "residents regaining a safe route"]), EXTNAME)
for set_name, key in [("high-loss squares", "T1"), ("most-affected squares", "T2")]:
    for option in ["A", "A-arc", "B60"]:
        fact(f"mitigation_v4_{option}_share_of_V_removed_{key}", float(mitigation_v4.loc[(set_name, option), "share of V removed"]), EXTNAME)
mitigation_v4.round(3)

# %%
OPTION_STYLE = {"A": ("chosen corridors\n+ their junctions", BLUE, ""), "A-arc": ("chosen corridors,\nroads only", BLUE, "///"),
                "A-random": ("random corridors\n+ their junctions", GREY, ""), "A-random-arc": ("random corridors,\nroads only", GREY, "///"),
                "B60": ("Clear fuel within 60 m", GREEN, ""), "B30": ("Clear fuel within 30 m", GREEN, "///")}
fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.0), layout="constrained", width_ratios=[1.15, 1.0, 0.9])
positions = np.arange(len(V4_OPTIONS))[::-1]
for ax, column, title, xlabel in [(axs[0], "share of V removed", "(a) Vulnerability V", "Share of V removed (%)"),
                                  (axs[1], "share of residents", "(b) Residents", "Share regaining a safe route (%)")]:
    for position, option in zip(positions, V4_OPTIONS):
        label, colour, hatch = OPTION_STYLE[option]
        value = 100 * union_v4.loc[option, column]
        ax.barh(position, value, color=colour if not hatch else "white", edgecolor=colour, hatch=hatch, linewidth=1)
        if column == "share of V removed":
            ax.errorbar(value, position, xerr=[[value - 100 * union_v4.loc[option, "share low"]],
                                               [100 * union_v4.loc[option, "share high"] - value]],
                        color=BLACK, linewidth=0.9, capsize=2)
        ax.plot(100 * union_v4_before.loc[option, column], position, marker="D", color=BLACK, markersize=4,
                markerfacecolor="white", linestyle="")
        if FIRESET == "urban":
            ax.plot(100 * union_v4_corrected.loc[option, column], position, marker="^", color=BLACK, markersize=4.5,
                    markerfacecolor="white", linestyle="")
    ax.set_xlim(0, 100); ax.set_xlabel(xlabel); ax.set_title(title, loc="left")
    ax.set_yticks(positions, [OPTION_STYLE[o][0] for o in V4_OPTIONS] if ax is axs[0] else [], fontsize=8)
marker_handles = [Line2D([], [], marker="D", color=BLACK, markerfacecolor="white", linestyle="", markersize=4,
                         label="fires as first run")]
if FIRESET == "urban":
    marker_handles.append(Line2D([], [], marker="^", color=BLACK, markerfacecolor="white", linestyle="", markersize=4.5,
                                 label="buildings corrected"))
axs[1].legend(handles=marker_handles, frameon=False, fontsize=7.5, loc="lower right")

ax = axs[2]
for option, colour, marker, style, label in [("A-arc", BLUE, "o", "-", "roads only"), ("B60", GREEN, "s", "-", "clear 60 m"),
                                             ("B30", GREEN, "s", ":", "clear 30 m")]:
    ax.plot(by_radius.columns, by_radius.loc[option], color=colour, marker=marker, markersize=4, linestyle=style, label=label)
ax.set_xticks([30, 60, 90, 120]); ax.set_xlabel("Contact distance (m)")
ax.set_ylabel("Reduction of road nodes lost (pp)"); ax.set_ylim(0, None); ax.grid(alpha=0.25, linewidth=0.5)
ax.legend(frameon=False, fontsize=7.5, loc="upper right"); ax.set_title("(c) Earlier fires", loc="left")
fig.savefig(FIGDIR / "fig6_mitigation.png")
plt.show()
by_radius.round(2)

# %% [markdown]
# **Figure 6.** Effect of idealised interventions in the 22 target squares, measured on fires that were not used to
# choose the corridors (120 minutes, final fire inputs). (a) Share of the vulnerability V removed, with 95% bootstrap
# intervals over ignitions. (b) Share of the residents left without a safe route who regain one. Filled bars protect
# corridors together with their end junctions or clear a 60 m band; hatched bars protect the road only or clear a
# 30 m band; diamonds give the same quantity for the fires as first run, in which no building could spread fire, and
# triangles for the fires with only the building inputs corrected.
# (c) The node-loss experiment of the team's ELMFIRE line (fires as first run): dependence on the assumed
# distance at which fire closes a road.

# %% [markdown]
# ### Where do the target squares fall in the eight classes?

# %%
target_classes = pd.crosstab(
    scores.class_label.reindex(targets.index).fillna("undefined"),
    [targets.in_T1_high_risk.map({True: "high-loss", False: "-"}), targets.in_T2_most_affected.map({True: "most-affected", False: "-"})])
fact("high_loss_targets_with_high_V", int((scores.class_label.reindex(TARGET_SETS["high-loss squares"]).str[2] == "H").sum()), "12 high-loss targets")
fact("most_affected_targets_with_high_V", int((scores.class_label.reindex(TARGET_SETS["most-affected squares"]).str[2] == "H").sum()), "12 most-affected targets")
fact("most_affected_targets_with_high_P", int((scores.class_label.reindex(TARGET_SETS["most-affected squares"]).str[1] == "H").sum()), "12 most-affected targets")
loss_k32 = pd.read_csv(ROOT / "contrib_priority_mitigation/fire_results/squares.csv").set_index("grid_id").elmfire_loss_k32
fact("spearman_V_vs_node_loss", float(spearmanr(scores.V[defined], loss_k32.reindex(scores.index)[defined])[0]), "V against the node-loss indicator of the mitigation experiment")
target_classes

# %% [markdown]
# ## 6. How should exposed residents be counted?
#
# The classes above count residents at road nodes reached by fire. The V4 tables count residents inside the
# burned footprint, and a third count adds residents whose node remains intact but who lack a route that stays
# open long enough to exit the square. The table compares all three definitions at 120 minutes.

# %%
exposure = pd.DataFrame({
    "at a road node reached by fire (used here)": scores.P_people,
    "inside burned area (V4 tables)": scores.P_burn,
    "without a safe route": per_square.pop_unsafe - per_square.pop_unsafe_at_0,
    "all residents of the square": per_square.pop_total,
})
reference_code = scores.class_code[defined]
rows = []
for name, values in exposure.items():
    normalised = values / values.max()
    flag = normalised >= normalised.mean()
    code = (4 * high.H + 2 * flag + 1 * high.V)[defined]
    rows.append({"definition": name, "sum over squares": values.sum(), "largest square": values.max(),
                 "squares with zero": int((values == 0).sum()), "squares classed high": int(flag[defined].sum()),
                 "Spearman with main definition": spearmanr(values, scores.P_people)[0],
                 "Spearman with H": spearmanr(values[defined], scores.H[defined])[0],
                 "Spearman with V": spearmanr(values[defined], scores.V[defined])[0],
                 "squares keeping their class": float((code == reference_code).mean()),
                 "squares in class HHH": int((code == 7).sum())})
exposure_table = pd.DataFrame(rows).set_index("definition")
for name, key in [("inside burned area (V4 tables)", "footprint"), ("without a safe route", "unsafe"), ("all residents of the square", "all")]:
    fact(f"exposure_{key}_sum", float(exposure_table.loc[name, "sum over squares"]), f"{EXTNAME}/reference120_fires.csv")
    fact(f"exposure_{key}_max", float(exposure_table.loc[name, "largest square"]), f"{EXTNAME}/reference120_fires.csv")
    fact(f"exposure_{key}_spearman_with_main", float(exposure_table.loc[name, "Spearman with main definition"]), EXTNAME)
    fact(f"exposure_{key}_class_agreement", float(exposure_table.loc[name, "squares keeping their class"]), EXTNAME)
    fact(f"exposure_{key}_HHH_squares", int(exposure_table.loc[name, "squares in class HHH"]), EXTNAME)
cut_off = exposure["without a safe route"].sum() - scores.P_people.sum()
fact("residents_cut_off_but_not_reached", float(cut_off), "without a safe route minus reached by fire")
fact("share_cut_off_among_unsafe", float(cut_off / exposure["without a safe route"].sum()), EXTNAME)
exposure_table.round(2)

# %% [markdown]
# ## 7. Longer fires and a stronger wind
#
# The same ignitions were simulated again for 240 minutes, under the two reference winds and under a 45 mph Diablo
# wind (same direction as the 25 mph reference Diablo). `extended_egress.py` evaluated them with the V4 networks;
# `summarize_fires.py` reduced them to one row per square, fire sample and horizon (normalised AUC over 0–120,
# 0–180 and 0–240 minutes). V at 120 minutes from the 240-minute fires is compared with the main result first.

# %%
def square_V(table, horizon, winds=None):
    part = table[table.horizon == horizon]
    if winds is not None:
        part = part[part.wind.isin(winds)]
    return 1 - part.groupby("grid_id")[METRICS].mean().mean(axis=1, skipna=False)


def classes_from(V, P):
    """Eight classes with the hazard of the main analysis and the given V and P (high = at or above the mean)."""
    hp = (P / P.max()) >= (P / P.max()).mean()
    hv = V >= V.mean()
    return (4 * high.H + 2 * hp + 1 * hv).where(defined)


long_fires = pd.read_csv(EXT / "ref240_fires.csv")
strong_fires = pd.read_csv(EXT / "extreme240_fires.csv")
HORIZONS = [120, 180, 240]
V_h = pd.DataFrame({h: square_V(long_fires, h) for h in HORIZONS})
P_h = pd.DataFrame({h: long_fires[long_fires.horizon == h].groupby("grid_id").pop_closed.mean() for h in HORIZONS})
fact("long_fires_V120_max_abs_difference", float((V_h[120] - scores.V).abs().max()),
     "V at 120 min from the 240-minute fires against the main V (fires rerun with a later stop time)")
class_h = pd.DataFrame({h: classes_from(V_h[h], P_h[h]) for h in HORIZONS})
horizon_rows = []
for h in HORIZONS:
    row = {"horizon (min)": h, "median V": V_h[h].median(), "largest V": V_h[h].max(),
           "Spearman with V at 120": spearmanr(V_h[120][defined], V_h[h][defined])[0],
           "top-23 overlap with 120": len(set(V_h[120].nlargest(23).index) & set(V_h[h].nlargest(23).index)),
           "squares keeping their class": float((class_h[h] == class_h[120])[defined].mean()),
           "residents reached by fire (sum)": P_h[h].sum()}
    horizon_rows.append(row)
    for key, value in row.items():
        if key != "horizon (min)":
            fact(f"horizon{h}_" + re.sub(r"[^a-z0-9]+", "_", key.lower()).strip("_"), float(value), f"{EXTNAME}/ref240_fires.csv")
horizon_table = pd.DataFrame(horizon_rows).set_index("horizon (min)")

wind_rows = []
for h in (120, 240):
    v25, v45 = square_V(long_fires, h, ["diablo"]), square_V(strong_fires, h, ["diablo_extreme"])
    row = {"horizon (min)": h, "mean V, 25 mph": v25.mean(), "mean V, 45 mph": v45.mean(),
           "median ratio 45/25": float((v45 / v25)[v25 > 0].median()),
           "Spearman 25 vs 45 mph": spearmanr(v25[defined], v45[defined])[0],
           "top-23 overlap": len(set(v25.nlargest(23).index) & set(v45.nlargest(23).index))}
    wind_rows.append(row)
    for key, value in row.items():
        if key != "horizon (min)":
            fact(f"wind45_h{h}_" + re.sub(r"[^a-z0-9]+", "_", key.lower()).strip("_"), float(value), f"{EXTNAME}/extreme240_fires.csv")
wind_table = pd.DataFrame(wind_rows).set_index("horizon (min)")
display(horizon_table.round(3))
wind_table.round(3)

# %% [markdown]
# ### Each reference wind on its own, and gusty instead of steady wind
#
# V averages 32 fires under the Diablo wind and 32 under the onshore wind (which uses the same dry fuel
# moisture without suppression). The first table breaks down the contribution of each wind profile. The second
# compares the steady reference winds with the wind fluctuations of ELMFIRE's validation cases (direction
# ±15 %, speed ±10 %, redrawn every 30 seconds, one seeded realisation per fire).

# %%
rows = []
V_by_wind = {w: square_V(long_fires, 120, [w]) for w in ("diablo", "onshore")}
P_by_wind = {w: long_fires[(long_fires.horizon == 120) & (long_fires.wind == w)].groupby("grid_id").pop_closed.mean()
             for w in ("diablo", "onshore")}
for w in ("diablo", "onshore"):
    row = {"wind": w, "mean V": V_by_wind[w].mean(), "median V": V_by_wind[w].median(),
           "Spearman with V (both winds)": spearmanr(V_by_wind[w][defined], scores.V[defined])[0],
           "top-23 overlap with V": len(set(V_by_wind[w].nlargest(23).index) & set(scores.V.nlargest(23).index)),
           "squares keeping their class": float((classes_from(V_by_wind[w], P_by_wind[w]) == scores.class_code)[defined].mean()),
           "residents reached (sum)": P_by_wind[w].sum()}
    rows.append(row)
    for key, value in row.items():
        if key != "wind":
            fact(f"bywind_{w}_" + re.sub(r"[^a-z0-9]+", "_", key.lower()).strip("_"), float(value), "reference120 fires of one wind")
fact("bywind_spearman_diablo_onshore", float(spearmanr(V_by_wind["diablo"][defined], V_by_wind["onshore"][defined])[0]),
     "V from Diablo fires against V from onshore fires")
by_wind_table = pd.DataFrame(rows).set_index("wind")

gusty = pd.read_csv(EXT / "fluct240_fires.csv") if (EXT / "fluct240_fires.csv").is_file() else None
if gusty is not None:
    rows = []
    for h in (120, 240):
        vs, vg = square_V(long_fires, h), square_V(gusty, h)
        ps = long_fires[long_fires.horizon == h].groupby("grid_id").pop_closed.mean()
        pg = gusty[gusty.horizon == h].groupby("grid_id").pop_closed.mean()
        row = {"horizon (min)": h, "mean V, steady": vs.mean(), "mean V, gusty": vg.mean(),
               "Spearman steady vs gusty": spearmanr(vs[defined], vg[defined])[0],
               "top-23 overlap": len(set(vs.nlargest(23).index) & set(vg.nlargest(23).index)),
               "squares keeping their class": float((classes_from(vg, pg) == classes_from(vs, ps))[defined].mean()),
               "residents reached, steady": ps.sum(), "residents reached, gusty": pg.sum()}
        rows.append(row)
        for key, value in row.items():
            if key != "horizon (min)":
                fact(f"gusty_h{h}_" + re.sub(r"[^a-z0-9]+", "_", key.lower()).strip("_"), float(value), f"{EXT.name}/fluct240_fires.csv")
    display(pd.DataFrame(rows).set_index("horizon (min)").round(3))
by_wind_table.round(3)

# %% [markdown]
# ### Figure 7: rankings under longer fires and a stronger wind

# %%
v25_240, v45_240 = square_V(long_fires, 240, ["diablo"]), square_V(strong_fires, 240, ["diablo_extreme"])
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1), layout="constrained")
ax = axs[0]
ax.scatter(V_h[120], V_h[180], s=10, color=SKY, label="180 min", zorder=3)
ax.scatter(V_h[120], V_h[240], s=10, color=BLUE, label="240 min", zorder=3)
lim = float(np.nanmax(V_h.to_numpy())) * 1.05
ax.plot([0, lim], [0, lim], color=GREY, linewidth=0.8, linestyle="--", label="equal")
ax.set_xlabel("V over the first 120 minutes"); ax.set_ylabel("V over a longer horizon")
ax.set_title("(a) Longer fires, reference winds", loc="left"); ax.legend(frameon=False, loc="upper left")
ax.grid(alpha=0.25, linewidth=0.5)
ax = axs[1]
ax.scatter(v25_240, v45_240, s=10, color=RED, zorder=3)
lim = float(np.nanmax(np.r_[v25_240.to_numpy(), v45_240.to_numpy()])) * 1.05
ax.plot([0, lim], [0, lim], color=GREY, linewidth=0.8, linestyle="--")
ax.set_xlabel("V, Diablo 25 mph (240 min)"); ax.set_ylabel("V, Diablo 45 mph (240 min)")
ax.set_title("(b) Stronger Diablo wind", loc="left"); ax.grid(alpha=0.25, linewidth=0.5)
fig.savefig(FIGDIR / "fig7_horizon_wind.png")
plt.show()

# %% [markdown]
# **Figure 7.** Vulnerability V of the 111 squares (one dot per square) under (a) longer evaluation horizons and
# (b) a 45 mph instead of a 25 mph Diablo wind, both over 240 minutes. Points above the dashed line lose more.
# Longer fires and the stronger wind raise V and change which squares are most vulnerable only moderately.

# %% [markdown]
# ## 8. Fires that cross square boundaries
#
# V4 evaluates each fire on the roads of the square where it started, but the simulated fires spread over the whole
# study area. `regional_egress.py` evaluates every fire on every square whose roads it reaches, with the same
# networks and rules. For a receiving square `s` and a fire `f`, the loss is the mean over the four indicators of
# (AUC without fire − AUC with fire). The flow from square `o` to square `s` is the mean loss in `s` over the 64 fire
# samples of `o` (fires reused in squares with few ignition cells keep their V4 weight). Then
#
# - own loss of `s`: the flow from `s` to itself; it equals V minus the baseline deficit of the square (checked);
# - imported loss of `s`: the sum of the flows from all other squares, i.e. the expected loss in `s` if one fire
#   started in every other square under the V4 ignition design.
#
# Imported versus own loss therefore compares equal per-square ignition weights (one fire per square).

# %%
def flow_matrix(pairs, nofire, horizon, winds):
    part = pairs[(pairs.horizon == horizon) & pairs.wind.isin(winds)].copy()
    base = nofire[nofire.horizon == horizon].set_index("grid_id")
    part["loss"] = (base.loc[part.grid_id, METRICS].to_numpy() - part[METRICS].to_numpy()).mean(axis=1)
    weight = draws.groupby(["grid_id", "source_ignition_rank"]).size().rename("samples")
    part = part.join(weight, on=["unit", "rank"])
    part["weighted"] = part.loss * part.samples / (32 * len(winds))
    flows = part.groupby(["unit", "grid_id"]).weighted.sum().unstack(fill_value=0.0)
    return flows.reindex(index=squares, columns=squares, fill_value=0.0), base


def split_flows(flows):
    own = pd.Series(np.diag(flows.to_numpy()), index=squares)
    received = flows.sum(axis=0)
    sent = flows.sum(axis=1) - own
    return own, received - own, sent


spill = pd.read_csv(EXT / "spill120_pairs.csv")
spill_nofire = pd.read_csv(EXT / "spill120_nofire.csv")
flows120, base120 = flow_matrix(spill, spill_nofire, 120, ["diablo", "onshore"])
own, imported, sent = split_flows(flows120)
deficit = 1 - base120[METRICS].mean(axis=1)
assert np.allclose(own[defined], (scores.V - deficit)[defined], atol=1e-9), "own loss differs from V"
own, imported, sent = own.where(defined), imported.where(defined), sent.where(defined)
received = own + imported
share_imported = (imported / received).where(received > 0)
V_with_spill = scores.V + imported
fact("spill_fire_square_pairs", int(len(spill)), f"{EXTNAME}/spill120_pairs.csv")
fact("spill_fires_reaching_other_squares", int(spill.loc[spill.unit != spill.grid_id, "fire"].nunique()), "distinct fires")
fact("spill_squares_receiving", int((imported > 0).sum()), "squares with any loss from fires started elsewhere")
fact("spill_imported_to_own_ratio", float(imported.sum() / own.sum()), "sum over squares, 120 min, reference winds")
fact("spill_share_imported_median", float(share_imported.median()), "squares with any loss")
fact("spill_squares_mostly_imported", int((share_imported > 0.5).sum()), "more than half of the loss from other squares")
fact("spill_spearman_own_total", float(spearmanr(own[defined], received[defined])[0]), "own loss against own plus imported")
fact("spill_top23_overlap", len(set(own.nlargest(23).index) & set(received.nlargest(23).index)), "top 23 by own loss and by own plus imported")
spill_class = classes_from(V_with_spill, scores.P_people)
fact("spill_class_agreement", float((spill_class == scores.class_code)[defined].mean()), "class with V + imported loss against the main class")
fact("spill_high_V_squares", int((V_with_spill >= V_with_spill.mean())[defined].sum()), "high V when imported loss is added")

long_spill = pd.read_csv(EXT / "spill240_pairs.csv")
long_spill_nofire = pd.read_csv(EXT / "spill240_nofire.csv")
spill_rows = []
for label, winds in [("reference winds", ["diablo", "onshore"]), ("Diablo 25 mph", ["diablo"]),
                     ("Diablo 45 mph", ["diablo_extreme"]), ("onshore 12 mph", ["onshore"])]:
    for h in (120, 240):
        o, i, _ = split_flows(flow_matrix(long_spill, long_spill_nofire, h, winds)[0])
        o, i = o.where(defined), i.where(defined)
        spill_rows.append({"winds": label, "horizon (min)": h, "imported / own": i.sum() / o.sum(),
                           "median share imported": (i / (o + i)).where(o + i > 0).median()})
        key = re.sub(r"[^a-z0-9]+", "_", label.lower()).strip("_")
        fact(f"spill_ratio_{key}_h{h}", float(i.sum() / o.sum()), f"{EXTNAME}/spill240_pairs.csv")
spill_table = pd.DataFrame(spill_rows)
display(share_imported.describe().round(3).to_frame("share of loss imported"))
spill_table.round(3)

# %% [markdown]
# ### Figure 8: how much of a square's loss comes from fires started elsewhere

# %%
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6), layout="constrained")
continuous_map(axs[0], share_imported, "(a) Share of loss imported", "from fires started in other squares", cmap="viridis_r")
ax = axs[1]
positive = (own > 0) | (imported > 0)
floor = 1e-5
ax.scatter(np.maximum(own[positive], floor), np.maximum(imported[positive], floor), s=10, color=GREY, zorder=2)
top = scores.V.nlargest(23).index
ax.scatter(np.maximum(own.reindex(top), floor), np.maximum(imported.reindex(top), floor), s=14, color=RED, zorder=3,
           label="23 most vulnerable (own V)")
ax.plot([floor, 0.3], [floor, 0.3], color=GREY, linewidth=0.8, linestyle="--", label="imported = own")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("Own loss (fires started in the square)"); ax.set_ylabel("Imported loss (one fire in every other square)")
ax.set_title("(b) Own against imported loss", loc="left"); ax.legend(frameon=False, loc="upper left", fontsize=7.5)
ax.grid(alpha=0.25, linewidth=0.5)
fig.savefig(FIGDIR / "fig8_spillover.png")
plt.show()

# %% [markdown]
# **Figure 8.** Loss of egress from fires that started in other squares, 120 minutes, reference winds. (a) Share of
# each square's loss (own plus imported) that comes from other squares; grey squares lose nothing. (b) Own loss
# against imported loss on log scales (values below 10⁻⁵ drawn at 10⁻⁵); red marks the 23 squares with the highest V
# of the main analysis. For many squares more of the loss comes from fires that started in other squares than from
# their own; the most vulnerable squares lie near the line where the two sources are equal.

# %% [markdown]
# ## 9. Fires that start anywhere in the two cities
#
# The V4 design gives every square the same number of ignitions inside it. The earlier regional design of the team
# (Line A of the research repository) instead draws ignitions anywhere: every traversable fuel cell within 1 km of
# Berkeley or Oakland is a candidate, each city gets the same number of ignitions, in a fixed random order. We
# simulated the first 2,048 ignitions of each city with ELMFIRE (the first 256 are the stored Line A panel) for 240
# minutes under the two reference winds and the 45 mph Diablo wind (`build_regional_manifest.py`, `run_fires.py`),
# and evaluated them on every square (`regional_egress.py`). The regional loss of a square is its mean loss over all
# regional fires of a wind set, counting fires that do not reach it as zero.

# %%
regional = pd.read_csv(EXT / "regional120_pairs.csv")
regional_nofire = pd.read_csv(EXT / "regional120_nofire.csv")
regional_log = pd.read_csv(EXT / "regional_fires_log.csv")
N_PER_CITY = int(regional_log.loc[regional_log.unit.str.startswith("LA_"), "rank"].max())
fact("regional_ignitions_per_city", N_PER_CITY, f"{EXTNAME}/regional_fires_log.csv")
fact("regional_fires_simulated", int(regional_log.unit.str.startswith("LA_").sum()), "three winds")
fact("regional_fires_failed", int((~regional_log.ok).sum()), "ELMFIRE runs that failed")
for wind, part in regional_log[regional_log.unit.str.startswith("LA_")].groupby("wind"):
    fact(f"regional_burned_cells_median_{wind}", float(part.reached_cells.median()), "cells reached at 240 min")
    fact(f"regional_burned_cells_p90_{wind}", float(part.reached_cells.quantile(0.9)), "cells reached at 240 min")


def regional_matrix(pairs, nofire, horizon, winds):
    """Loss per square for every regional ignition (rows city/rank), summed over the winds of the set."""
    part = pairs[(pairs.horizon == horizon) & pairs.wind.isin(winds) & pairs.unit.str.startswith("LA_")].copy()
    base = nofire[nofire.horizon == horizon].set_index("grid_id")
    part["loss"] = (base.loc[part.grid_id, METRICS].to_numpy() - part[METRICS].to_numpy()).mean(axis=1)
    index = pd.MultiIndex.from_product([["LA_Berkeley", "LA_Oakland"], range(1, N_PER_CITY + 1)], names=["unit", "rank"])
    return part.groupby(["unit", "rank", "grid_id"]).loss.sum().unstack(fill_value=0.0).reindex(
        index=index, columns=squares, fill_value=0.0)


REF = ["diablo", "onshore"]
loss_ref = regional_matrix(regional, regional_nofire, 120, REF)
R = (loss_ref.mean(axis=0) / len(REF)).where(defined)        # mean over ignitions and winds
fact("regional_squares_positive", int((R > 0).sum()), "squares with any regional loss, 120 min, reference winds")
fact("regional_squares_reached_share", float(((loss_ref > 0).any(axis=0))[defined].mean()), "share of squares ever losing egress")
fact("regional_spearman_with_V", float(spearmanr(R[defined], scores.V[defined])[0]), "regional loss against own V")
fact("regional_spearman_with_V_spill", float(spearmanr(R[defined], V_with_spill[defined])[0]), "regional loss against V plus imported")
fact("regional_spearman_with_H", float(spearmanr(R[defined], scores.H[defined])[0]), "regional loss against hazard")
fact("regional_top23_overlap_with_V", len(set(R.nlargest(23).index) & set(scores.V.nlargest(23).index)), "top 23")
fact("regional_top23_share", float(R.nlargest(23).sum() / R.sum()), "share of summed regional loss in the top 23 squares")
city_share = {u: loss_ref.loc[u].sum().sum() / loss_ref.sum().sum() for u in ("LA_Berkeley", "LA_Oakland")}
fact("regional_loss_share_from_oakland_ignitions", float(city_share["LA_Oakland"]), "balanced 50/50 design")

# Stability: resample ignitions within each city (both winds kept together) and compare with the full ranking.
rng = np.random.default_rng(20261119)
blocks = {u: loss_ref.loc[u].to_numpy() for u in ("LA_Berkeley", "LA_Oakland")}
full_top = set(R.nlargest(23).index)
stability_rows = []
for n in (256, 512, 1024, 2048):
    if n > N_PER_CITY:
        continue
    rho, jac = [], []
    for _ in range(200):
        sample = np.vstack([blocks[u][rng.integers(0, N_PER_CITY, n)] for u in blocks]).mean(axis=0)
        boot = pd.Series(sample, index=squares).where(defined)
        rho.append(spearmanr(boot[defined], R[defined])[0])
        top_b = set(boot.nlargest(23).index)
        jac.append(len(top_b & full_top) / len(top_b | full_top))
    stability_rows.append({"ignitions per city": n, "Spearman p10": np.quantile(rho, 0.1),
                           "top-23 Jaccard p10": np.quantile(jac, 0.1)})
    fact(f"regional_stability_n{n}_spearman_p10", float(np.quantile(rho, 0.1)), "200 bootstrap draws")
    fact(f"regional_stability_n{n}_jaccard_p10", float(np.quantile(jac, 0.1)), "200 bootstrap draws")
regional_stability = pd.DataFrame(stability_rows).set_index("ignitions per city")

loss_45 = regional_matrix(regional, regional_nofire, 120, ["diablo_extreme"])
R45 = loss_45.mean(axis=0).where(defined)
R25 = regional_matrix(regional, regional_nofire, 120, ["diablo"]).mean(axis=0).where(defined)
fact("regional_wind45_to_25_ratio", float(R45.sum() / R25.sum()), "summed regional loss, Diablo 45 vs 25 mph")
fact("regional_wind45_spearman_25", float(spearmanr(R45[defined], R25[defined])[0]), "Diablo 45 vs 25 mph")
regional_stability.round(3)

# %% [markdown]
# ### Figure 9: where fires that start anywhere cut egress

# %%
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6), layout="constrained", gridspec_kw={"width_ratios": [1.25, 1]})
continuous_map(axs[0], R.where(R > 0), "(a) Regional loss", "mean loss per regional fire", cmap="cividis_r")
ax = axs[1]
ax.scatter(scores.V[defined], R[defined], s=10, color=GREY, zorder=2)
both = list(set(R.nlargest(23).index) & set(scores.V.nlargest(23).index))
ax.scatter(scores.V[both], R[both], s=14, color=RED, zorder=3, label="top 23 under both")
ax.set_xscale("symlog", linthresh=1e-3); ax.set_yscale("symlog", linthresh=1e-5)
ax.set_xlabel("V (fires inside each square)"); ax.set_ylabel("Regional loss (fires anywhere)")
ax.set_title("(b) Two designs compared", loc="left"); ax.legend(frameon=False, loc="upper left", fontsize=7.5)
ax.grid(alpha=0.25, linewidth=0.5)
fig.savefig(FIGDIR / "fig9_regional.png")
plt.show()

# %% [markdown]
# **Figure 9.** Loss of egress from fires that start anywhere in Berkeley or Oakland (city-stratified ignitions, 120
# minutes, reference winds). (a) Mean loss per regional fire; grey squares are never affected (or, for one square,
# have no defined V). (b) Regional loss
# against the vulnerability V of the per-square design (symmetric log scales); red marks squares in the top 23 under
# both. The regional design concentrates loss in the few squares that fires actually reach.

# %% [markdown]
# ## 10. Real fires: the mapped 1991 Tunnel Fire perimeter
#
# CAL FIRE's historical perimeter database (FRAP, firep25_1, downloaded for the study area) contains three fires
# that touch the study squares: the 1991 Tunnel Fire (6.56 km²), the 1998 Sibley #2 fire (0.81 km²) and the 2024
# Peak fire (0.0015 km²). The perimeters have no time course, so two checks are possible:
#
# 1. **End state.** Every 30 m cell inside a perimeter is treated as burned before evacuation starts and the
#    networks are evaluated as for a simulated fire (`historical_fires.py`, `regional_egress.py`).
# 2. **Simulation against the outline.** ELMFIRE fires started at a proxy of the 1991 ignition (a geocode of 7151
#    Buckingham Blvd and its 3 × 3 neighbourhood, from the research repository) are compared with the perimeter
#    (`tunnel_overlap.py`).

# %%
hist = pd.read_csv(EXT_V4 / "historical120_pairs.csv")           # mapped perimeters: no fire model involved
hist_nofire = pd.read_csv(EXT_V4 / "historical120_nofire.csv").set_index("grid_id")
hist["loss"] = (hist_nofire.loc[hist.grid_id, METRICS].to_numpy() - hist[METRICS].to_numpy()).mean(axis=1)
tunnel = hist[hist.fire.str.startswith("FRAP-TUNNEL")].set_index("grid_id")
fact("frap_fires_touching_squares", 3, "FRAP perimeters intersecting the 111 squares")
fact("tunnel_squares_affected", len(tunnel), "squares whose roads the 1991 perimeter reaches within 60 m")
fact("tunnel_residents_at_closed_nodes", float(tunnel.pop_closed.sum()), "end state")
fact("tunnel_residents_without_route", float(tunnel.pop_unsafe.sum()), "end state")
fact("tunnel_residents_total", float(tunnel.pop_total.sum()), "affected squares")
fact("tunnel_worst_square_connectivity", float(tunnel.connectivity.min()), "end state")
fact("tunnel_squares_high_V", int(high.V.reindex(tunnel.index).fillna(False).sum()), "affected squares with high V")
fact("tunnel_squares_high_H", int(high.H.reindex(tunnel.index).sum()), "affected squares with high H")
fact("tunnel_squares_in_top23_V", len(set(tunnel.index) & set(scores.V.nlargest(23).index)), "")
fact("sibley_squares_affected", int(hist.fire.str.startswith("FRAP-SIBLEY").sum()), "the 1998 perimeter reaches no road")
tunnel_table = tunnel[["connectivity", "loss", "origin_count", "n_closed", "pop_total", "pop_closed", "pop_unsafe"]].join(
    scores[["V", "class_label"]]).join(scores.V.rank(ascending=False).rename("V rank"))
fact("tunnel_end_state_loss_to_mean_simulated_ratio",
     float(tunnel.loss.mean() / own.reindex(tunnel.index).mean()), "end-state loss against own V4 loss, same squares")

def read_overlap(folder):
    table = pd.read_csv(folder / "tunnel_overlap.csv")
    table["wind"] = table.case.str.extract(r"_(diablo_extreme|diablo|onshore)_W$")[0]
    return table


overlap = read_overlap(EXT)
overlap_before = read_overlap(EXT_V4)                 # fires as first run, before the building inputs were corrected
overlap_corrected = read_overlap(EXT_CORRECTED)       # building inputs corrected only
for label, table in [("", overlap), ("before_", overlap_before), ("corrected_", overlap_corrected)]:
    for (wind, sim, minute), part in table.groupby(["wind", "simulated_minutes", "minute"]):
        if minute in (240, 480) and sim == minute:
            fact(f"tunnel_{label}recall_{wind}_{minute}_max", float(part.recall.max()), "share of the 1991 perimeter burned")
            fact(f"tunnel_{label}recall_{wind}_{minute}_median", float(part.recall.median()), "share of the 1991 perimeter burned")
            fact(f"tunnel_{label}precision_{wind}_{minute}_min", float(part.precision.min()), "share of burned cells inside the perimeter")
            fact(f"tunnel_{label}burned_km2_{wind}_{minute}_max", float(part.burned_cells.max() * 0.0009), "")
            fact(f"tunnel_{label}burned_km2_{wind}_{minute}_median", float(part.burned_cells.median() * 0.0009), "")
perimeter_km2 = fact("tunnel_perimeter_km2", float(overlap.perimeter_cells.iloc[0] * 0.0009), "7,288 cells of 30 m")

# Step-by-step correction of the two building inputs, same six ignition cells (tunnel_input_ablation.py)
ablation = pd.read_csv(EXT_CORRECTED / "tunnel_input_ablation.csv")
steps = {"pilot": "as run before", "tab": "+ 16-column building table", "tab_m": "+ building size in metres"}
ablation_table = (ablation[ablation.t.isin([60, 480])].groupby(["variant", "wind", "t"])[["km2", "recall", "precision", "bldgs"]]
                  .median().unstack("t").reindex(index=[(v, w) for v in steps for w in ("diablo", "diablo_extreme")]))
for (variant, wind), row in ablation_table.iterrows():
    fact(f"ablation_{variant}_{wind}_km2_480", float(row[("km2", 480)]), "median of six ignition cells, 480 min")
    fact(f"ablation_{variant}_{wind}_recall_480", float(row[("recall", 480)]), "median of six ignition cells, 480 min")

# Wind-speed sweep from the same cells with the corrected building inputs only (north-east wind, tunnel_wind_sweep.py)
sweep = pd.read_csv(EXT_CORRECTED / "tunnel_wind_sweep.csv")
sweep["recall"] = sweep.overlap_cells / sweep.perimeter_cells
sweep["km2"] = sweep.burned_cells * 0.0009
sweep_table = sweep.groupby(["mode", "wind_mph", "minute"])[["km2", "recall", "buildings", "reach_m"]].median()
steady480 = sweep_table.loc["steady"].xs(480, level="minute")
fact("sweep_steady_recall_480_min_8_to_35mph", float(steady480.recall.loc[8:35].min()), "corrected inputs, steady wind, 8 to 35 mph")
fact("sweep_steady_recall_480_max_8_to_35mph", float(steady480.recall.loc[8:35].max()), "corrected inputs, steady wind, 8 to 35 mph")
fact("sweep_steady_km2_480_45mph", float(steady480.km2.loc[45]), "corrected inputs, steady 45 mph")
fact("sweep_steady_km2_480_55mph", float(steady480.km2.loc[55]), "corrected inputs, steady 55 mph: the fire stalls")

# 1991 record: 3,354 structures destroyed (USFA-TR-060, p. 2); 790 homes consumed in the first hour (NFPA, p. 4);
# the fire spread more than a mile in the first hour and three quarters of a mile in the next seven (USFA, p. 49).
BUILDINGS_1991, FIRST_HOUR_1991, FIRST_HOUR_REACH_M_1991 = 3354, 790, 1609
fact("tunnel_1991_structures", BUILDINGS_1991, "USFA-TR-060, summary of key issues")
fact("tunnel_1991_first_hour_homes", FIRST_HOUR_1991, "NFPA investigation report, abstract")

# The same six ignition cells with every set of inputs (tunnel_benchmark.py). Buildings are counted in the same way
# for every set: Overture footprints whose centroid lies in a burned cell.
bench = pd.read_csv(EXT_URBAN / "tunnel_benchmark.csv")
BENCH_SETS = {"as_first_run": "1 as first run", "corrected": "2 building inputs corrected", "all_footprints": "+ all footprints",
              "canopy10": "3 + canopy vegetation", "terrain_wind": "4 + terrain wind (paper)",
              "terrain_wind_gusty": "4 with gusty wind", "canopy25": "3 with canopy threshold 25%",
              "canopy50": "3 with canopy threshold 50%", "canopy10_1990": "3 with the canopy of 1990"}
assert set(BENCH_SETS) <= set(bench.inputs), set(BENCH_SETS) - set(bench.inputs)
fact("tunnel_buildings_in_perimeter_today", int(bench.perimeter_buildings.iloc[0]), "Overture footprints with centroid inside the 1991 perimeter")
bench_table = bench.groupby(["inputs", "wind", "minute"])[["burned_km2", "recall", "precision", "iou", "buildings", "reach_m"]].median()
for inputs in BENCH_SETS:
    for wind in ("diablo", "diablo_extreme"):
        if (inputs, wind, 480) not in bench_table.index:
            continue
        first, last = bench_table.loc[(inputs, wind, 60)], bench_table.loc[(inputs, wind, 480)]
        source = "median of six ignition cells, " + BENCH_SETS[inputs]
        for column in ("burned_km2", "recall", "precision", "iou", "buildings", "reach_m"):
            fact(f"bench_{inputs}_{wind}_480_{column}", float(last[column]), source)
        fact(f"bench_{inputs}_{wind}_60_buildings", float(first.buildings), source)
        fact(f"bench_{inputs}_{wind}_60_reach_m", float(first.reach_m), source)
        fact(f"bench_{inputs}_{wind}_60_burned_km2", float(first.burned_km2), source)
        fact(f"bench_{inputs}_{wind}_total_buildings_share", float(last.buildings / BUILDINGS_1991), "model at 8 h over the 1991 record")
        fact(f"bench_{inputs}_{wind}_area_share", float(last.burned_km2 / perimeter_km2), "burned area at 8 h over the mapped perimeter")
        fact(f"bench_{inputs}_{wind}_first_hour_buildings_share", float(first.buildings / FIRST_HOUR_1991), "model over record, first hour")
        fact(f"bench_{inputs}_{wind}_first_hour_reach_share", float(first.reach_m / FIRST_HOUR_REACH_M_1991), "model over record, first hour")
bench_view = (bench_table.xs(480, level="minute").join(bench_table.xs(60, level="minute")[["buildings", "reach_m"]], rsuffix=" (60 min)")
              .reindex([(k, w) for k in BENCH_SETS for w in ("diablo", "diablo_extreme")]).dropna(how="all"))
bench_view.index = pd.MultiIndex.from_tuples([(BENCH_SETS[k], {"diablo": "25 mph", "diablo_extreme": "45 mph"}[w]) for k, w in bench_view.index],
                                              names=["inputs", "north-east wind"])
display(ablation_table.round(3))
display(bench_view.round(3))
tunnel_table.round(3)

# %% [markdown]
# ### Figure 10: the 1991 Tunnel Fire on today's road network

# %%
import geopandas as gpd

frap = gpd.read_file(DRAFT / "inputs/frap/frap_domain_26910.geojson").to_crs(26910)
outline = frap.loc[frap.FIRE_NAME == "TUNNEL"].geometry.iloc[0]
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), layout="constrained", gridspec_kw={"width_ratios": [1.1, 1, 1]})
ax = axs[0]
end_loss = tunnel.loss.reindex(squares)
cm = plt.get_cmap("magma_r")
draw_squares(ax, {g: (cm(v / end_loss.max()) if np.isfinite(v) else "#eeeeee") for g, v in end_loss.items()},
             "(a) End-state loss")
for poly in getattr(outline, "geoms", [outline]):
    x, y = poly.exterior.xy
    ax.plot(np.asarray(x) / 1000 - X0, np.asarray(y) / 1000 - Y0, color=BLUE, linewidth=1.0)
xs = [square_corner_km(g)[0] - X0 for g in tunnel.index]; ys = [square_corner_km(g)[1] - Y0 for g in tunnel.index]
ax.set_xlim(min(xs) - 2.5, max(xs) + 4); ax.set_ylim(min(ys) - 2.5, max(ys) + 4)
plt.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0, end_loss.max()), cmap=cm), ax=ax, shrink=0.6, label="loss")
ax.plot([], [], color=BLUE, label="1991 fire"); ax.legend(frameon=False, loc="lower left", fontsize=7.5)

ax = axs[1]
SELECTED_NAME = {"urban": "final inputs", "corrected": "buildings corrected (selected)", "v4": "as first run (selected)"}[FIRESET]
for table, style, name in [(overlap, "-", SELECTED_NAME), (overlap_corrected, "--", "buildings corrected"), (overlap_before, ":", "as first run")]:
    for wind, colour, speed in [("diablo", RED, "25 mph"), ("diablo_extreme", PURPLE, "45 mph")]:
        part = table[table.wind == wind]
        part = part[part.simulated_minutes == part.simulated_minutes.max()]
        g = part.groupby("minute").recall
        ax.plot(g.median().index, 100 * g.median(), color=colour, linestyle=style, marker="o" if style == "-" else None,
                markersize=3, linewidth=1.2, label=f"{name}, {speed}")
        if style == "-":
            ax.fill_between(g.min().index, 100 * g.min(), 100 * g.max(), color=colour, alpha=0.18, linewidth=0)
ax.set_xlabel("Minutes after ignition"); ax.set_ylabel("Share of 1991 perimeter burned (%)")
ax.set_title("(b) Perimeter reached", loc="left")
ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
ax.grid(alpha=0.25, linewidth=0.5)

ax = axs[2]
main_steps = ["as_first_run", "corrected", "all_footprints", "canopy10", "terrain_wind"]
positions = np.arange(len(main_steps))
for wind, colour, speed in [("diablo", RED, "25 mph"), ("diablo_extreme", PURPLE, "45 mph")]:
    for minute, style in [(480, "-"), (60, ":")]:
        values = [max(bench_table.loc[(k, wind, minute), "buildings"], 1) for k in main_steps]
        ax.plot(positions, values, color=colour, marker="o", markersize=3, linestyle=style, linewidth=1.1,
                label=speed if minute == 480 else None)
ax.axhline(BUILDINGS_1991, color=BLUE, linewidth=0.9, linestyle="--", label="1991 total")
ax.axhline(FIRST_HOUR_1991, color=BLUE, linewidth=0.9, linestyle=":", label="1991, hour 1")
ax.set_yscale("log"); ax.set_xticks(positions, ["1", "2", "+fp", "3", "4"]); ax.set_xlabel("Fire inputs (step)")
ax.set_ylabel("Buildings in burned cells")
ax.set_title("(c) Step by step", loc="left")
ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2,
          title="model: solid 8 h, dotted 1 h", title_fontsize=7)
ax.grid(alpha=0.25, linewidth=0.5)
fig.savefig(FIGDIR / "fig10_tunnel.png")
plt.show()

# %% [markdown]
# **Figure 10.** (a) Loss of egress in the squares reached by the mapped 1991 Tunnel Fire perimeter (blue), if the
# whole area had burned before evacuation (end state, 120-minute evaluation). (b) Share of the 1991 perimeter burned
# by ELMFIRE fires started at the six fuel cells around the proxy ignition, with the final inputs (solid; line:
# median, band: range), with only the building inputs corrected (dashed) and as first run (dotted). (c) Buildings in
# the cells burned after one hour (dotted) and eight hours (solid) for each step of the inputs (1 as first run,
# 2 building inputs corrected, +fp all footprints, 3 canopy vegetation, 4 terrain wind); blue lines are the 1991
# record (790 homes in the first hour, 3,354 structures in all).

# %% [markdown]
# ## 11. Effects of each fire-input update
#
# We ran the same ignitions, winds, and street networks across four fire-input stages:
#
# 1. **Initial run** (`experiment_v4/output` and `paper_draft/extension_results`): original 12-column building
#    fuel table (unreadable by ELMFIRE 1.1) and building-size raster in square metres.
# 2. **Building inputs corrected** (`paper_draft/corrected_results`, `extensions/corrected_inputs.py`): 16-column
#    building fuel table and building size in metres.
# 3. **Built-up area updated** (`extensions/build_urban_inputs.py`): every cell intersecting a building footprint
#    classified as a building cell (matching ELMFIRE's validation cases, replacing the 10% roof-cover rule), and
#    non-building developed cells with at least 10% NLCD tree canopy assigned vegetation fuel.
# 4. **Terrain-following wind** (`extensions/terrain_winds.py`, WindNinja): spatially distributed wind fields
#    replacing uniform winds. All primary results above use this final stage.
#
# Section 10 scores these stages on the 1991 Tunnel Fire; this section evaluates their impact across all squares.

# %%
assert FIRESET == "urban", ("Sections 11 to 16 compare or extend the fires behind the paper. With FIRESET = 'corrected' or 'v4' "
                            "the notebook stops here, after reproducing the earlier tables.")
# What the final inputs contain (receipts written by the scripts that prepared them)
receipt = {name: json.loads((EXT / "inputs" / f"{name}_receipt.json").read_text()) for name in
           ("building_cells", "urban_inputs", "tree_canopy", "terrain_winds")}
built = receipt["urban_inputs"]
fact("inputs_buildings", built_count := receipt["building_cells"]["buildings_in_grid"], "Overture footprints of at least 4 m2 on the fire grid")
fact("inputs_building_cells", built["building_cells"], "cells with any part of a footprint")
fact("inputs_building_cells_below_10pct", built["building_cells_below_0.10"], "building cells with under 10% of their area under a roof")
fact("inputs_building_cells_below_10pct_share", built["building_cells_below_0.10"] / built["building_cells"], "share of the building cells")
fact("inputs_developed_cells_without_building", built["developed_cells_without_building"], "LANDFIRE developed land without a footprint")
fact("inputs_developed_cells_given_vegetation", built["developed_cells_given_vegetation"], "of these, cells with at least 10% tree canopy")
fact("inputs_developed_cells_given_vegetation_share", built["developed_cells_given_vegetation"] / built["developed_cells_without_building"], "")
fact("inputs_vegetation_donor_distance_m", built["median_distance_to_donor_m"], "median distance to the LANDFIRE cell whose fuel is taken")
for name, value in built["perimeter"].items():
    fact(f"inputs_tunnel_{name}", value, "30 m cells inside the mapped 1991 Tunnel Fire perimeter")
canopy_1990 = json.loads((EXT / "inputs" / "urban_inputs_canopy1990_receipt.json").read_text())["perimeter"]["tree_canopy_mean_percent"]
fact("inputs_tunnel_canopy_1990_percent", canopy_1990, "mean NLCD tree canopy cover of 1990 inside the 1991 perimeter")
fact("inputs_tunnel_canopy_ratio_1990_to_2024", canopy_1990 / built["perimeter"]["tree_canopy_mean_percent"], "canopy of 1990 over canopy of 2024")
for name, value in built["grid_shares"].items():
    fact(f"inputs_grid_{name}_share", value, "share of the fire grid, land and water")
for profile, wind in receipt["terrain_winds"]["profiles"].items():
    p5, p25, p50, p75, p95 = wind["speed_mph_land_p5_p25_p50_p75_p95"]
    fact(f"inputs_wind_{profile}_p5", p5, "terrain-following wind over land, mph")
    fact(f"inputs_wind_{profile}_p95", p95, "terrain-following wind over land, mph")
    fact(f"inputs_wind_{profile}_max", wind["speed_mph_max"], "terrain-following wind, mph")
    fact(f"inputs_wind_{profile}_tunnel_ignition", wind["cell_tunnel_ignition"]["speed_mph"], "terrain-following wind in the 1991 ignition cell, mph")
fact("inputs_wind_mesh_m", receipt["terrain_winds"]["mesh_m"], "WindNinja mesh")

STEPS = {"v4": ("1 as first run", EXT_V4, ""), "corrected": ("2 building inputs corrected", EXT_CORRECTED, ""),
         "uniform": ("3 + all footprints, canopy vegetation", EXT, "uniformwind_"), "urban": ("4 + terrain wind (paper)", EXT, "")}
step = {}
for key, (label, folder, prefix) in STEPS.items():
    table = pd.read_csv(folder / f"{prefix}reference120_fires.csv")
    V, P = square_V(table, 120), table.groupby("grid_id").pop_closed.mean()
    step[key] = {"label": label, "V": V, "P": P, "class": classes_from(V, P),
                 "unsafe": (table.pop_unsafe - table.pop_unsafe_at_0).groupby(table.grid_id).mean(),
                 "log": pd.read_csv(folder / f"{prefix}ref240_fires_log.csv").set_index("case")}
final = step["urban"]
assert np.allclose(final["V"], scores.V, equal_nan=True)
unsafe_after = final["unsafe"]

rows = {}
for key, s in step.items():
    V, P = s["V"], s["P"]
    row = {"median V": V.median(), "mean V": V.mean(), "largest V": V.max(),
           "residents at nodes reached by fire (sum)": P.sum(), "residents without a safe route (sum)": s["unsafe"].sum(),
           "Spearman of H and V": spearmanr(scores.H[defined], V[defined])[0],
           "Spearman of P and V": spearmanr(P[defined], V[defined])[0],
           "squares with high V": int((V >= V.mean())[defined].sum()),
           "Spearman of V with the final set": spearmanr(V[defined], final["V"][defined])[0],
           "top-23 squares shared with the final set": len(set(V.nlargest(23).index) & set(final["V"].nlargest(23).index)),
           "squares in the same class as in the final set": float((s["class"] == final["class"])[defined].mean())}
    for wind in ("diablo", "onshore", "diablo_extreme"):
        part = s["log"][s["log"].wind == wind]
        if len(part):
            row[f"cells burned in 240 min, median, {wind}"] = part.reached_cells.median()
            row[f"cells burned in 240 min, mean, {wind}"] = part.reached_cells.mean()
    rows[s["label"]] = row
    for name, value in row.items():
        fact(f"step_{key}_" + re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_"), float(value), "120 min, reference winds, fire set " + key)
steps_table = pd.DataFrame(rows)

order = list(step)
for a, b in list(zip(order[:-1], order[1:])) + [("v4", "urban"), ("corrected", "urban")]:
    Va, Vb, Pa, Pb = step[a]["V"], step[b]["V"], step[a]["P"], step[b]["P"]
    pair = f"step_{a}_to_{b}"
    fact(f"{pair}_spearman_V", float(spearmanr(Va[defined], Vb[defined])[0]), "V of the two fire sets, 110 squares")
    fact(f"{pair}_top23_overlap", len(set(Va.nlargest(23).index) & set(Vb.nlargest(23).index)), "top 23 by V")
    fact(f"{pair}_class_agreement", float((step[a]["class"] == step[b]["class"])[defined].mean()), "squares in the same class")
    fact(f"{pair}_squares_V_higher", int((Vb > Va + 1e-9)[defined].sum()), "squares whose V rose")
    fact(f"{pair}_squares_V_lower", int((Vb < Va - 1e-9)[defined].sum()), "squares whose V fell")
    fact(f"{pair}_spearman_P", float(spearmanr(Pa, Pb)[0]), "residents reached")
    fact(f"{pair}_P_ratio", float(Pb.sum() / Pa.sum()), "residents reached, sum over squares")
    fact(f"{pair}_unsafe_ratio", float(step[b]["unsafe"].sum() / step[a]["unsafe"].sum()), "residents without a safe route, sum over squares")
    fact(f"{pair}_V_ratio_of_means", float(Vb.mean() / Va.mean()), "mean V")
    both = step[a]["log"].join(step[b]["log"], lsuffix="_a", rsuffix="_b", how="inner")
    for wind in ("diablo", "onshore"):
        part = both[both.wind_b == wind]
        fact(f"{pair}_fires_larger_{wind}", float((part.reached_cells_b > part.reached_cells_a).mean()), "same ignition and wind")
        fact(f"{pair}_fires_smaller_{wind}", float((part.reached_cells_b < part.reached_cells_a).mean()), "same ignition and wind")
fact("steps_fires_compared", int(len(step["v4"]["log"].join(final["log"], lsuffix="_a", rsuffix="_b", how="inner"))), "fires with the same ignition and wind in the first and the final set")

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), layout="constrained")
ax = axs[0]
ax.scatter(step["v4"]["V"][defined], final["V"][defined], s=9, facecolor="none", edgecolor=GREY, linewidth=0.7, zorder=2, label="as first run")
ax.scatter(step["corrected"]["V"][defined], final["V"][defined], s=9, color=RED, zorder=3, label="buildings corrected")
lim = float(final["V"].max()) * 1.05
ax.plot([0, lim], [0, lim], color=GREY, linewidth=0.8, linestyle="--")
ax.set_xlabel("V with the earlier inputs"); ax.set_ylabel("V with the final inputs")
ax.set_title("(a) Vulnerability", loc="left"); ax.grid(alpha=0.25, linewidth=0.5); ax.legend(frameon=False, fontsize=7, loc="lower right")
ax = axs[1]
names = ["1", "2", "3", "4"]
reached = [step[k]["P"].sum() for k in order]
stranded = [step[k]["unsafe"].sum() for k in order]
x = np.arange(len(order))
ax.bar(x - 0.2, reached, width=0.4, color=BLUE, label="at nodes reached by fire")
ax.bar(x + 0.2, stranded, width=0.4, color=ORANGE, label="without a safe route")
ax.set_xticks(x, names); ax.set_xlabel("Fire inputs (step)"); ax.set_ylabel("Residents, sum over squares")
ax.set_ylim(0, max(reached + stranded) * 1.35)
ax.set_title("(b) Residents affected", loc="left"); ax.legend(frameon=False, fontsize=7, loc="upper left"); ax.grid(alpha=0.25, linewidth=0.5, axis="y")
ax = axs[2]
for key, colour, style in [("v4", GREY, ":"), ("corrected", SKY, "--"), ("uniform", ORANGE, "-."), ("urban", RED, "-")]:
    log = step[key]["log"]
    values = np.sort(log[log.wind == "diablo"].reached_cells.to_numpy())
    ax.plot(values, np.arange(1, len(values) + 1) / len(values), color=colour, linestyle=style, linewidth=1.2, label=step[key]["label"][:1])
ax.set_xscale("log"); ax.set_xlabel("Cells burned in 240 min, Diablo"); ax.set_ylabel("Share of fires")
ax.set_title("(c) Fire size", loc="left"); ax.legend(frameon=False, fontsize=7, loc="lower right", title="step", title_fontsize=7)
ax.grid(alpha=0.25, linewidth=0.5)
fig.savefig(FIGDIR / "fig11_correction.png")
plt.show()
steps_table.round(4)

# %% [markdown]
# **Figure 11.** The same ignitions, winds and street networks with four sets of fire inputs (1 as first run,
# 2 building inputs corrected, 3 all footprints and canopy vegetation, 4 terrain-following wind: the fires behind
# the paper). (a) Vulnerability V of each square with the final inputs against the first run (grey) and against the
# corrected building inputs (red). (b) Residents at road nodes that fire reaches and residents left without a safe
# route, summed over the squares (120 minutes). (c) Cumulative distribution of the area burned in 240 minutes per
# fire under the Diablo wind.

# %% [markdown]
# ## 12. Does road capacity bind inside a square?
#
# The four indicators use free-flow travel times: a street carries any number of vehicles until fire closes it.
# `paper_draft/extensions/clearance.py` adds capacity. Every origin node holds 0.6 vehicles per resident at minute 0;
# a link carries at most lanes × capacity per lane (by road class, lanes from OpenStreetMap) per 10-minute step and
# only until it or one of its end nodes closes; the largest number of vehicles that can have left the square by each
# step is a maximum flow in the time-expanded network, assuming full driver information and unrestricted downstream
# capacity. A link that closes inside a 10-minute step loses that whole step's capacity, so the result depends on the
# step length and is not a strict upper bound. Vehicles are ready at minute 0, or in equal shares over the first 30,
# 60 or 90 minutes. The fire figures are the reduction against the same square without fire: vehicles that could
# have left by minute 120 without fire but not with it.

# %%
clearance_all = pd.read_csv(EXT / "clearance120.csv")
clearance = clearance_all[clearance_all.departure_minutes == 0]
left_columns = [f"left_{m}" for m in range(10, 121, 10)]
no_fire = clearance[clearance.wind == "none"].set_index("grid_id")
with_fire = clearance[clearance.wind != "none"]
share_left = no_fire[left_columns].div(no_fire.vehicles.where(no_fire.vehicles > 0), axis=0)
minutes_to_95 = share_left.apply(lambda row: next((int(k[5:]) for k, v in row.items() if v >= 0.95), np.nan), axis=1)
shortfall = (with_fire.set_index("grid_id").left_120.rsub(no_fire.left_120.reindex(with_fire.grid_id).to_numpy())
             .groupby(level=0).mean())
lane_demand = no_fire.vehicles / no_fire.exit_lanes
fact("clearance_vehicles_per_resident", 0.6, "assumption of clearance.py")
fact("clearance_exit_lanes_median", float(no_fire.exit_lanes.median()), "exit lanes per square")
fact("clearance_exit_lanes_min", float(no_fire.exit_lanes.min()), "exit lanes per square")
fact("clearance_vehicles_per_exit_lane_median", float(lane_demand.median()), "vehicles per exit lane")
fact("clearance_vehicles_per_exit_lane_max", float(lane_demand.max()), "vehicles per exit lane")
fact("clearance_squares_95pct_within_20min", int((minutes_to_95 <= 20).sum()), "no fire")
fact("clearance_squares_95pct_within_30min", int((minutes_to_95 <= 30).sum()), "no fire")
fact("clearance_slowest_square_minutes", float(minutes_to_95.max()), "no fire, minutes until 95% can have left")
fact("clearance_fire_shortfall_vehicles", float(shortfall.sum()), "fewer vehicles out by 120 min than without fire, mean over fires, summed over squares")
fact("clearance_fire_shortfall_share", float(shortfall.sum() / no_fire.vehicles.sum()), "reduction against no fire, share of all vehicles")
fact("clearance_fire_shortfall_largest_square_share", float((shortfall / no_fire.vehicles).max()), "reduction against no fire, largest square")
departure_rows = []
for minutes, part in clearance_all.groupby("departure_minutes"):       # vehicles become ready over this many minutes
    base = part[part.wind == "none"].set_index("grid_id")
    burning = part[part.wind != "none"]
    lost = pd.Series(base.left_120.reindex(burning.grid_id).to_numpy() - burning.left_120.to_numpy(),
                     index=burning.grid_id.to_numpy()).groupby(level=0).mean()
    departure_rows.append({"departures spread over (min)": minutes, "fewer vehicles out than without fire": lost.sum(),
                           "share of all vehicles": lost.sum() / base.vehicles.sum(),
                           "largest share in a square": (lost / base.vehicles).max()})
    fact(f"clearance_departure{minutes}_shortfall_share", float(lost.sum() / base.vehicles.sum()), "reduction against no fire, vehicles ready in equal shares over this time")
    fact(f"clearance_departure{minutes}_shortfall_vehicles", float(lost.sum()), "mean over fires, summed over squares")
display(pd.DataFrame(departure_rows).set_index("departures spread over (min)").round(4))
unsafe_share = (unsafe_after / per_square.pop_total)
fact("clearance_spearman_shortfall_vs_unsafe", float(spearmanr((shortfall / no_fire.vehicles)[defined], unsafe_share[defined])[0]),
     "share of vehicles that cannot leave against share of residents without a safe route")
pd.DataFrame({"exit lanes": no_fire.exit_lanes, "vehicles per exit lane": lane_demand,
              "minutes until 95% can leave, no fire": minutes_to_95,
              "share fewer out by 120 min than without fire": shortfall / no_fire.vehicles}).describe().T.round(3)

# %% [markdown]
# Inside a 1.5 km square capacity does not bind: with a median of 43 exit lanes almost every square can empty within
# half an hour, and fire keeps on average a third of a percent of the vehicles from leaving. Spreading the
# departures over 90 minutes instead of letting everyone leave at once more than doubles that share: when people
# leave matters more than how many lanes there are. The exits of a square are
# mostly local streets that lead into the neighbouring square, whose residents use the same arterials further on. The
# places where an evacuation of the hills is known to queue lie beyond the square boundary, so a statement about
# clearance time needs the regional network and destinations outside the fire area, not more detail inside the square.

# %% [markdown]
# ## 13. Leaving for a safe place on the whole network instead of the square's edge
#
# In the local V4 design, vehicles exit at the square boundary without routing through neighbouring squares.
# `paper_draft/extensions/safe_destination_egress.py`
# evaluates the same fires on the whole street network. For one fire, a node is safe if it lies at least 1,500 m from
# every cell the fire reaches within the horizon; residents at safe nodes do not have to leave; everyone else has to
# reach some safe node, with the same closure rule and closure times on every link of the network. The four
# indicators keep their V4 definitions with the safe nodes as the only destination, and a square's value is weighted
# by the share of its origins that have to leave. `summarize_own.py` averages them over each square's own 64 fire
# samples.

# %%
safe_squares = pd.read_csv(EXT / "safe_destination_squares.csv")


def safe_design(label, horizon=120):
    part = (safe_squares[(safe_squares.label == label) & (safe_squares.horizon == horizon)]
            .set_index("grid_id").reindex(squares))
    return (1 - part[METRICS].mean(axis=1)).where(defined), part


V_safe, safe_part = safe_design("safe120")
rows = []
for label, metres in [("safe120_d750", 750), ("safe120", 1500), ("safe120_d3000", 3000)]:
    v, part = safe_design(label)
    row = {"safe distance (m)": metres, "mean V": v.mean(), "Spearman with V": spearmanr(v[defined], scores.V[defined])[0],
           "top-23 overlap with V": len(set(v.nlargest(23).index) & set(scores.V.nlargest(23).index)),
           "squares keeping their class": float((classes_from(v, scores.P_people) == scores.class_code)[defined].mean()),
           "residents without a safe route (sum)": part.pop_unsafe.sum()}
    rows.append(row)
    for key, value in row.items():
        if key != "safe distance (m)":
            fact(f"safe{metres}_" + re.sub(r"[^a-z0-9]+", "_", key.lower()).strip("_"), float(value), f"{EXT.name}/safe_destination_squares.csv")
safe_table = pd.DataFrame(rows).set_index("safe distance (m)")
fact("safe_mean_V_local", float(scores.V.mean()), "square-edge exits")
fact("safe_unsafe_residents_local", float(unsafe_after.sum()), "square-edge exits")
for m in METRICS:
    fact(f"safe_mean_auc_{m}", float(safe_part[m][defined].mean()), "safe destinations, 1,500 m")
    fact(f"local_mean_auc_{m}", float(scores[m][defined].mean()), "square-edge exits")
llh = scores.index[scores.class_label == "LLH"]
fact("safe_LLH_squares_still_high_V", int((V_safe[llh] >= V_safe.mean()).sum()), "of the low-hazard, low-exposure, high-V squares")
fact("safe_squares_high_V", int((V_safe >= V_safe.mean())[defined].sum()), "at or above the mean")
fact("safe_spearman_V_origin_nodes", float(spearmanr(V_safe[defined], network.origin_count[defined])[0]), "110 squares")
fact("safe_spearman_H_V", float(spearmanr(scores.H[defined], V_safe[defined])[0]), "110 squares")
fact("safe_squares_V_higher", int((V_safe > scores.V + 1e-9)[defined].sum()), "squares that lose more under safe destinations")
V_safe240, _ = safe_design("safe240", 240)
fact("safe240_spearman_with_V240", float(spearmanr(V_safe240[defined], V_h[240][defined])[0]), "240 minutes")
fact("safe240_mean_V", float(V_safe240.mean()), "240 minutes")

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.8), layout="constrained", gridspec_kw={"width_ratios": [1, 1, 0.9]})
ax = axs[0]
ax.scatter(scores.V[defined], V_safe[defined], s=10, color=GREY, zorder=2)
ax.scatter(scores.V[llh], V_safe[llh], s=16, color=SKY, zorder=3, label="low H, low P, high V")
lim = float(max(scores.V.max(), V_safe.max())) * 1.05
ax.plot([0, lim], [0, lim], color=GREY, linewidth=0.8, linestyle="--")
ax.set_xlabel("V, exits at the square boundary"); ax.set_ylabel("V, safe destinations")
ax.set_title("(a) Two exit rules", loc="left"); ax.legend(frameon=False, fontsize=7.5, loc="lower right")
ax.grid(alpha=0.25, linewidth=0.5)
continuous_map(axs[1], V_safe, "(b) V, safe destinations", "1 − mean AUC")
ax = axs[2]
width = 0.38
positions = np.arange(4)
ax.bar(positions - width / 2, [1 - scores[m][defined].mean() for m in METRICS], width, color=GREY, label="square boundary")
ax.bar(positions + width / 2, [1 - safe_part[m][defined].mean() for m in METRICS], width, color=BLUE, label="safe destinations")
ax.set_xticks(positions, ["S", "C", "R", "E"]); ax.set_ylabel("Mean loss (1 − AUC)")
ax.set_ylim(0, 0.105)
ax.set_title("(c) By indicator", loc="left"); ax.legend(frameon=False, fontsize=7.5, loc="upper right")
fig.savefig(FIGDIR / "fig12_safe_destinations.png")
plt.show()
safe_table.round(3)

# %% [markdown]
# **Figure 12.** Vulnerability when a resident has to reach a node at least 1,500 m from the fire on the whole
# street network, instead of the boundary of the square (120 minutes, reference winds, each square's own fires).
# (a) V under the two rules; blue marks the squares with low hazard, low exposure and high V in the main analysis.
# (b) Map of V with safe destinations. (c) Mean loss by indicator (Safety, Connectivity, Reliability, Efficiency).
# The ranking changes moderately and does not depend on the safe distance; Connectivity loses less because it now
# counts residents who can still get out, not origin–exit pairs.

# %% [markdown]
# ## 14. How much depends on the 60 m closure distance?
#
# To test sensitivity to the 60 m road-closure threshold, the contact index was rebuilt at 30, 90, and 120 m
# (`paper_draft/extensions/build_contact_index.py`; the rebuilt 60 m index is byte-identical to the V4 file)
# and the reference fires were re-evaluated (`extended_egress.py --contacts`).

# %%
rows = [{"closure distance (m)": 60, "mean V": scores.V.mean(), "Spearman with 60 m": 1.0, "top-23 overlap with 60 m": 23,
         "squares keeping their class": 1.0, "residents reached (sum)": scores.P_people.sum(),
         "residents without a safe route (sum)": unsafe_after.sum()}]
for metres in (30, 90, 120):
    table = pd.read_csv(EXT / f"closure{metres}_fires.csv")
    v = square_V(table, 120)
    reached = table.groupby("grid_id").pop_closed.mean()
    stranded = (table.pop_unsafe - table.pop_unsafe_at_0).groupby(table.grid_id).mean()
    both_defined = defined & v.notna()
    row = {"closure distance (m)": metres, "mean V": v.mean(),
           "Spearman with 60 m": spearmanr(v[both_defined], scores.V[both_defined])[0],
           "top-23 overlap with 60 m": len(set(v.nlargest(23).index) & set(scores.V.nlargest(23).index)),
           "squares keeping their class": float((classes_from(v, reached) == scores.class_code)[both_defined].mean()),
           "residents reached (sum)": reached.sum(), "residents without a safe route (sum)": stranded.sum()}
    rows.append(row)
    for key, value in row.items():
        if key != "closure distance (m)":
            fact(f"closure{metres}_" + re.sub(r"[^a-z0-9]+", "_", key.lower()).strip("_"), float(value), f"{EXT.name}/closure{metres}_fires.csv")
closure_table = pd.DataFrame(rows).set_index("closure distance (m)").sort_index()
fact("closure_mean_V_ratio_120_to_30", float(closure_table.loc[120, "mean V"] / closure_table.loc[30, "mean V"]), "mean V at 120 m over mean V at 30 m")
fact("closure_residents_ratio_120_to_30", float(closure_table.loc[120, "residents reached (sum)"] / closure_table.loc[30, "residents reached (sum)"]),
     "residents reached at 120 m over 30 m")
closure_table.round(3)

# %% [markdown]
# The level of every result grows with the closure distance: from 30 m to 120 m, a fourfold distance, mean V and the
# residents reached grow between two- and threefold. The order of the squares changes little: the Spearman
# correlation with the 60 m ranking stays above 0.95 and 20 or 21 of the 23 most vulnerable squares are the same.
#
# **Exit links.** An exit link is the part of an OpenStreetMap road from the last node inside a square to the
# square's boundary. In the main analysis it closes when fire comes within 60 m of any part of the original road, so a
# fire beyond the boundary can close an exit. An external review rebuilt the contact set of each exit link from its own
# geometry and recomputed all reference fires (`paper_draft/extensions/review_checks/`); the per-square result is
# `exit_prefix_sensitivity.csv`. It is only available for the final inputs.

# %%
if FIRESET == "urban":
    prefix = pd.read_csv(EXT / "exit_prefix_sensitivity.csv").set_index("grid_id")
    assert np.allclose(prefix.V_stored, scores.V.reindex(prefix.index), equal_nan=True, atol=1e-9)
    v_prefix = prefix.V_prefix_only.reindex(scores.index)
    prefix_classes = classes_from(v_prefix, scores.P_people)
    fact("prefix_mean_v", float(v_prefix.mean()), "exit links closed on their own geometry")
    fact("prefix_spearman_with_v", float(spearmanr(v_prefix[defined], scores.V[defined])[0]), "exit_prefix_sensitivity.csv")
    fact("prefix_top23_overlap", len(set(v_prefix.nlargest(23).index) & set(scores.V.nlargest(23).index)), "exit_prefix_sensitivity.csv")
    fact("prefix_squares_changing_class", int((prefix_classes != scores.class_code)[defined].sum()), "exit_prefix_sensitivity.csv")
    fact("prefix_squares_v_lower", int((prefix.V_prefix_only < prefix.V_stored - 1e-9).sum()), "exit_prefix_sensitivity.csv")
    display(pd.DataFrame({"V": scores.V, "V, exit links on own geometry": v_prefix}).describe().T.round(4))

# %% [markdown]
# ## 15. A second real fire: ELMFIRE's validation case for the 2017 Tubbs Fire
#
# ELMFIRE ships a validation case for the Tubbs Fire of October 2017, which a Diablo-type wind drove from Calistoga
# into Santa Rosa: inputs prepared by the authors of the building module, a 50-member ensemble with perturbed wind,
# moisture and spread rate, and VIIRS active-fire detections to compare with. We ran it with our ELMFIRE build and
# scored it by the method of the case report (`paper_draft/extensions/tubbs_validation_metrics.py`: detections of the
# first 12 hours enclosed by a concave hull, against the cells that at least half of the members burn):
#
# - `validation_table`: the case as shipped, with its 16-column building table (the table our fires use);
# - `threshold_10`: the case with our earlier rule that a building cell needs 10% of its area under a roof
#   (`tubbs_input_test.py`); the cells below it become developed land without fuel, as in our earlier inputs;
# - `canopy_rule`: the case with our vegetation rule applied to its developed cells without a building (NLCD tree
#   canopy of 2016, the year before the fire);
# - `suite_stored`: the scores stored with ELMFIRE.
#
# The last two variants test on a second fire the two rules that section 10 introduced on the Tunnel Fire.

# %%
tubbs = pd.read_csv(EXT / "tubbs_validation.csv").set_index("run")
TUBBS_KEYS = {"validation_table": "tubbs", "threshold_10": "tubbs_threshold",
              "canopy_rule": "tubbs_canopy", "suite_stored": "tubbs_suite"}
for run, key in TUBBS_KEYS.items():
    if run not in tubbs.index:
        print(f"[WARN] {run} not in tubbs_validation.csv")
        continue
    row = tubbs.loc[run]
    for column in ["jaccard", "precision", "recall", "area_ratio"]:
        fact(f"{key}_{column}", float(row[column]), "urban_results/tubbs_validation.csv")
    if run != "suite_stored":
        fact(f"{key}_members", int(row.members), "ensemble members scored")
        fact(f"{key}_building_cells_burned_share", float(row.building_cells_burned_in_observed / row.building_cells_in_observed),
             "building cells of the case inside the observed area that the ensemble footprint burns")
        for name in ("jaccard_median", "jaccard_min", "jaccard_max", "recall_median"):
            fact(f"{key}_member_{name}", float(row[f"member_{name}"]), "single members scored on their own")
fact("tubbs_observed_km2", float(tubbs.loc["validation_table", "observed_cells"] * 0.0009), "area enclosed by the VIIRS detections of the first 12 hours")
fact("tubbs_building_cells_in_observed", int(tubbs.loc["validation_table", "building_cells_in_observed"]), "building cells of the case inside the observed area")
tubbs[["members", "jaccard", "precision", "recall", "area_ratio", "building_cells_burned_in_observed", "member_jaccard_median"]].round(3)

# %% [markdown]
# Our build reproduces the stored scores. The observed area is mostly wildland, so the overlap scores hardly react to
# the rules of the built-up area; the building cells inside the observed fire that burn do. The 10% rule cuts them by
# almost two thirds while leaving the overlap as it was, as it did on the Tunnel Fire. The canopy rule raises recall
# and the burned building cells and adds some overshoot. The case has no time course of the spread inside the city,
# so it cannot test the first-hour weakness found on the Tunnel Fire.

# %% [markdown]
# ## 16. Realistic fires and homeowners insurance by ZIP code
#
# The fires above sample ignitions evenly inside each square under two fixed winds, which answers how egress fails
# once a fire starts, not how likely a building is to burn in a given year. For that we ran a second set of fires
# (`paper_draft/extensions/`, outputs in `paper_draft/urban_results/realism/`):
#
# - **Where fires start**: ignition density from the FPA-FOD record of US wildfires 1992–2024 (kernel density, 500 m,
#   plus 20% spread evenly over burnable cells; `ignition_density.py`).
# - **Weather**: hourly observations at Oakland airport (KOAK) 1973–2025. A Diablo hour has wind from 330° to 100°,
#   at least 15 mph and relative humidity at most 30% (`diablo_events.py`). Eight of the fire-season (September to
#   December) events, spread evenly by severity and including 20 October 1991, drive the fires hour by hour with
#   WindNinja wind fields and fuel moisture of each hour (`event_winds.py`); 2,048 ignitions per event, 480 minutes.
# - **How often**: thirteen fires of at least 100 acres burned in the East Bay hills in 1923–2025, seven under
#   Diablo winds (`paper_draft/inputs/history/east_bay_hills_fires.csv`). The yearly rate of fires is set so that
#   the predicted number of large fires matches this record (`annual_burn.py`). The model with this rate predicts
#   more buildings burned per year than the record shows (no firefighting is simulated), so every loss is reported
#   as a range: the model as run, and scaled down so that buildings burned per year match the record.
# - **Insurance**: average homeowners premium, dwelling coverage and policy count of 2021–2023 by ZIP code from
#   the California Department of Insurance (SB 824 data), and California FAIR Plan policies (the insurer of last
#   resort) in September 2022 and June 2026 by ZIP code (`paper_draft/inputs/insurance/`).
#
# The expected yearly wildfire loss of an average policy is the yearly burn chance of the ZIP code's buildings times
# its average dwelling coverage, counting a burned house as a total loss. A ZIP code is in the comparison when at
# least half of its buildings lie inside the study squares and it has at least 100 policies.

# %%
import sys
sys.path.insert(0, str(DRAFT / "extensions"))
import insurance_figures as INS

REAL = EXT_URBAN / "realism"
annual = json.loads((REAL / "annual" / "annual_burn.json").read_text())
ign = json.loads((REAL / "ignitions" / "summary.json").read_text())
season_events = pd.read_csv(REAL / "events" / "diablo_events_season.csv")
top_events = json.loads((REAL / "events" / "diablo_events_top.json").read_text())
scale = annual["history"]["buildings_per_year"] / annual["predicted_buildings_burned_per_year"]
ins = INS.load_table(REAL / "annual" / "insurance_zip_annual_burn.csv", DRAFT / "inputs" / "insurance" / "fair_plan_zip.csv")
zones, zone_bounds = INS.load_zones(DRAFT / "inputs" / "insurance" / "zip_zones.geojson", ins["zip"])
SRC_R = "urban_results/realism"

fact("real_ignitions_recorded", ign["points_in_domain"], f"{SRC_R}/ignitions/summary.json, FPA-FOD 1992-2024")
fact("real_ignitions_with_time", ign["with_time"], f"{SRC_R}/ignitions/summary.json")
fact("real_ignitions_in_diablo_hour", ign["in_diablo_hour"], f"{SRC_R}/ignitions/summary.json")
fact("real_ignition_mass_oakland", ign["city_mass"]["Oakland"], "share of the ignition density in Oakland")
fact("real_events_season", len(season_events), f"{SRC_R}/events/diablo_events_season.csv")
fact("real_events_used", len(top_events), f"{SRC_R}/events/diablo_events_top.json")
fact("real_events_years", f"{min(e['event'][1:5] for e in top_events)}-{max(e['event'][1:5] for e in top_events)}", "years of the 8 events")
fact("real_fires_diablo", annual["diablo"]["fires"], f"{SRC_R}/annual/annual_burn.json")
fact("real_fires_onshore", annual["onshore"]["fires"], f"{SRC_R}/annual/annual_burn.json")
fact("real_history_years", annual["years"], "1923-2025")
fact("real_history_large_diablo", annual["history"]["large_diablo"], "fires of at least 100 acres")
fact("real_history_large_other", annual["history"]["large_other"], "fires of at least 100 acres")
fact("real_history_buildings", annual["history"]["buildings_destroyed"], "single-family homes plus apartment buildings")
fact("real_history_buildings_per_year", annual["history"]["buildings_per_year"], "1923-2025")
fact("real_q_large_diablo", annual["diablo"]["q_large"], "share of Diablo fires that reach 100 acres")
fact("real_rate_diablo", annual["rate_per_year"]["diablo_fires"], "Diablo ignitions per year in the domain")
fact("real_rate_diablo_ci", "{:.3f}-{:.3f}".format(*annual["rate_per_year"]["diablo_fires_90ci"]), "90% interval, Poisson on 7 fires")
fact("real_predicted_buildings_per_year", annual["predicted_buildings_burned_per_year"], "model as run")
fact("real_over_record", 1 / scale, "predicted over recorded buildings burned per year")
fact("real_scale", scale, "factor that matches the record")
fact("real_p_mean_building_cells", annual["annual_prob_building_cells"]["mean"], "mean yearly burn chance of building cells")
fact("real_p99_building_cells", annual["annual_prob_building_cells"]["p50_p90_p99_max"][2], "99th percentile")

fact("ins_zips", len(ins), "ZIP codes compared")
fact("ins_zips_fair", int(ins.fair_growth.notna().sum()), "ZIP codes with FAIR Plan counts in both years")
groups = INS.group_summary(ins, scale)
for name in ("Hills", "Flats"):
    g, k = groups[name], name.lower()
    fact(f"ins_{k}_zips", len(g["zips"]), "ZIP codes")
    fact(f"ins_{k}_burned_per_1000", g["risk"], "buildings burned per 1,000 per year, weighted by policies")
    fact(f"ins_{k}_premium", g["premium"], "average premium, dollars per year")
    fact(f"ins_{k}_rate", g["rate"], "premium per $1,000 of dwelling coverage")
    fact(f"ins_{k}_share", f"{100 * g['share_lo']:.0f}-{100 * g['share_hi']:.0f}", "wildfire loss over premium, percent")
    fact(f"ins_{k}_fair_growth", g["fair"], "FAIR Plan policies June 2026 over September 2022")
fact("ins_risk_ratio", groups["Hills"]["risk"] / groups["Flats"]["risk"], "hills over flats")
both = ins.dropna(subset=["fair_growth"])
rho_fair = spearmanr(both.p_annual, both.fair_growth)
fact("ins_spearman_risk_fair", rho_fair.statistic, "ZIP codes with both FAIR Plan counts")
fact("ins_spearman_risk_fair_p", rho_fair.pvalue, "two-sided")
fact("ins_spearman_risk_insurer_high", spearmanr(ins.p_annual, ins.share_high_extreme).statistic,
     "model against the insurers' share of policies in high or extreme wildfire risk (SB 824)")
fact("ins_spearman_risk_rate", spearmanr(ins.p_annual, ins.rate_per_1000).statistic, "model against premium per $1,000")
X = np.column_stack([np.ones(len(ins)), ins.cov_a / 1000])
coef, *_ = np.linalg.lstsq(X, ins.premium, rcond=None)
resid = ins.premium - X @ coef
fact("ins_premium_base", coef[0], "premium = base + slope x coverage/1000")
fact("ins_premium_slope", coef[1], "dollars per $1,000 of coverage")
fact("ins_premium_r2", 1 - resid.var() / ins.premium.var(), "coverage alone")
fact("ins_spearman_resid_risk", spearmanr(resid, ins.p_annual).statistic, "premium left after coverage against modeled risk")
top2 = ins.sort_values("wildfire_eal", ascending=False).head(2)
fact("ins_top_zips", " and ".join(INS.NAMES[z] for z in top2.zip), "highest expected wildfire loss")
fact("ins_top_share", f"{100 * (top2.wildfire_eal_share_of_premium * scale).min():.0f}-{100 * top2.wildfire_eal_share_of_premium.max():.0f}",
     "wildfire loss over premium in those two, percent")

# %% [markdown]
# ### Figures 13–16: where the risk is, and what the insurance market shows

# %%
numbers = {"scale_to_buildings_record": scale}
with plt.rc_context(INS.STYLE):
    for draw in (lambda: INS.fig1(REAL / "annual" / "annual_burn_buildings.npz", zones, zone_bounds,
                                  FIGDIR / "fig13_burn_chance.png", numbers, paper=True),
                 lambda: INS.fig2(ins, zones, zone_bounds, FIGDIR / "fig14_risk_vs_fair.png", numbers, paper=True),
                 lambda: INS.fig3(ins, scale, FIGDIR / "fig15_premium_vs_loss.png", numbers, paper=True),
                 lambda: INS.fig4(ins, scale, FIGDIR / "fig16_hills_flats.png", numbers, paper=True)):
        draw()
        plt.show()
for label, n in numbers["fig1_buildings_per_class"].items():
    fact("ins_buildings_" + {"less than 1 in 10,000 years": "below_1e4", "1 in 10,000 to 1 in 1,000 years": "1e4_1e3",
                             "1 in 1,000 to 1 in 200 years": "1e3_200", "more often than 1 in 200 years": "above_200"}[label],
         n, "building count by yearly burn chance, inside the compared ZIP codes")
stored = json.loads((REAL / "figures" / "figure_numbers.json").read_text())
assert stored["fig1_buildings_per_class"] == numbers["fig1_buildings_per_class"]
assert abs(stored["fig4_risk_ratio"] - numbers["fig4_risk_ratio"]) < 1e-9
print("[OK] numbers match the stored slide figures (urban_results/realism/figures/figure_numbers.json)")
pd.DataFrame(groups).T.drop(columns="zips").round(3)

# %% [markdown]
# **Figure 13.** Modeled chance that a building burns in a given year, by 30 m cell with at least one building,
# inside the compared ZIP codes (names given for the hill ZIP codes). The risk sits in a narrow band along the ridge
# from Claremont to Montclair; almost all buildings of the flats burn less often than once in 10,000 years.
#
# **Figure 14.** (a) Modeled buildings burned per 1,000 per year in each ZIP code. (b) FAIR Plan policies in June 2026
# over September 2022. Growth is largest in the hills, but several flatland ZIP codes also grew several-fold, and
# the rank correlation over the ZIP codes with both counts is modest.
#
# **Figure 15.** Average homeowners premium of 2021–2023 (grey) and the expected yearly wildfire loss of an average
# policy, as run (light) and matched to the buildings destroyed in 1923–2025 (dark). Hill ZIP codes in bold.
#
# **Figure 16.** Hill against flatland ZIP codes, averages weighted by homeowners policies: (a) modeled risk,
# (b) wildfire loss as a share of the premium, (c) premium per $1,000 of coverage, (d) growth of FAIR Plan policies.
#
# The hills carry about 24 times the modeled risk of the flats, yet paid about the same per dollar of coverage in
# 2021–2023: premiums follow coverage almost exactly, the small remainder rises only weakly with modeled risk, and
# the premium per $1,000 of coverage does not rise with it. Insurers'
# own risk scores agree with the model's ranking of ZIP codes. Policies moved to the FAIR Plan faster in the hills.
# The data are averages by ZIP code before the 2025 rate filings and do not show individual pricing.

# %% [markdown]
# ## 17. Register of numbers quoted in the paper

# %%
def tex_forms(value):
    """The ways a number can be printed in the paper: \\fact{key}, \\fact[int]{key}, \\fact[pct]{key}, ..."""
    if isinstance(value, str):
        return {"": re.sub(r"(?<=\d)-(?=\d)", "--", value)}      # ranges get an en dash
    v = float(value)
    if not np.isfinite(v):
        return dict.fromkeys(["", "int", "one", "two", "three", "pct", "pctone"], "n/a")
    return {"": f"{v:.4g}", "int": f"{round(v):,}", "one": f"{v:.1f}", "two": f"{v:.2f}", "three": f"{v:.3f}",
            "pct": f"{100 * v:.0f}", "pctone": f"{100 * v:.1f}"}


(DRAFT / "paper").mkdir(exist_ok=True)
with open(DRAFT / "paper" / "facts.tex", "w", encoding="utf-8") as tex:
    tex.write("% Generated by notebooks/paper_draft_results.ipynb. Do not edit by hand.\n")
    tex.write("\\newcommand{\\fact}[2][]{\\csname fact@#2@#1\\endcsname}\n")
    for item in FACTS:
        for form, text in tex_forms(item["value"]).items():
            tex.write(f"\\expandafter\\def\\csname fact@{item['key']}@{form}\\endcsname{{{text}}}\n")

facts = pd.DataFrame(FACTS)
facts["value"] = facts.value.map(lambda v: f"{v:.4g}" if isinstance(v, float) else str(v))
facts.to_csv(DRAFT / "RESULTS_FACTS.csv", index=False)
print(f"{len(facts)} facts written to paper_draft/RESULTS_FACTS.csv; figures in paper_figures/")
with pd.option_context("display.max_rows", None, "display.max_colwidth", 80):
    display(facts)
