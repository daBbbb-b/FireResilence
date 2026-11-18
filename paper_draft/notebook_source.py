# Source of notebooks/paper_draft_results.ipynb. Edit here, then run paper_draft/build_notebook.py.

# %% [markdown]
# # Wildfire egress vulnerability of Berkeley–Oakland neighbourhood squares
#
# Results notebook for the CE C263H Assignment 5 paper draft (team REKINDLE).
#
# **What it does.** It reads the result tables that are tracked in this repository and produces every
# number and figure used in the paper draft. It does not rerun the fire simulations or the road-network
# computation: those need ELMFIRE and about 90 MB of raw inputs kept on the team drive, and are run by
# `experiment_v4/src` (see `experiment_v4/README.md`).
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
V4 = ROOT / "experiment_v4" / "output"
RES = V4 / "strict_local_v2_resampled"
PROFILE = RES / "square_profile"
DRAFT = ROOT / "paper_draft"
FIGDIR = ROOT / "paper_figures"
FIGDIR.mkdir(exist_ok=True)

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
fires = pd.concat([pd.read_csv(p) for p in sorted(RES.glob("G1500_*.csv"))], ignore_index=True)
fires = fires.sort_values(["grid_id", "ignition_rank", "wind", "minute"]).reset_index(drop=True)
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
# Exposure `P` is the number of residents assigned to road nodes that fire reaches within 120 minutes (within
# 60 m, the rule that also closes roads), averaged over fires. The V4 tables count residents inside the burned
# footprint instead, which gives very small numbers because most simulated fires stay in vegetation; that count is
# kept as `P_burn` and compared in section 6. The node-based count comes from
# `paper_draft/extensions/extended_egress.py`, which reuses the V4 functions.
#
# The cell recomputes everything from the per-fire tables and checks it against the stored V4 tables.

# %%
curves = fires.groupby(["grid_id", "minute"])[METRICS].mean()
auc = pd.DataFrame(
    {m: curves[m].unstack("minute").apply(lambda row: np.trapezoid(row.to_numpy(), x=MINUTES) / 120, axis=1)
     for m in METRICS})
stored_auc = pd.read_csv(RES / "square_auc.csv").set_index("grid_id")
assert np.allclose(auc, stored_auc[METRICS], equal_nan=True), "AUC differs from square_auc.csv"

indicators = pd.read_csv(PROFILE / "square_indicators.csv").set_index("grid_id")
exposure_by_fire = pd.read_csv(PROFILE / "exposed_population_by_fire.csv")
EXT = DRAFT / "extension_results"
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
assert np.allclose(scores.V, stored.vulnerability, equal_nan=True)
assert np.allclose(P_burn_normalised, stored.exposure_normalized)
assert (v4_code.dropna().astype(int) == stored["class"].dropna().astype(int)).all()
scores["class_label_v4"] = (high.H.map({True: "H", False: "L"}) + v4_high_P.map({True: "H", False: "L"})
                            + high.V.map({True: "H", False: "L"})).where(defined)
for label, count in scores.class_label_v4.value_counts().items():
    fact(f"v4_class_{label}_squares", int(count), "classes with the V4 exposure definition (equal to the V4 README)")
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
fact("P_people_max", float(scores.P_people.max()), "extension_results/reference120_fires.csv pop_closed")
fact("P_people_sum_over_squares", float(scores.P_people.sum()), "extension_results/reference120_fires.csv pop_closed")
fact("P_zero_squares", int((scores.P_people == 0).sum()), "extension_results/reference120_fires.csv pop_closed")
fact("P_burn_max", float(scores.P_burn.max()), "exposed_population_by_fire.csv")
fact("P_burn_sum_over_squares", float(scores.P_burn.sum()), "exposed_population_by_fire.csv")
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


fig, axs = plt.subplots(2, 2, figsize=(7.2, 7.4), layout="constrained")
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
axs[1, 1].legend(handles=[
    Patch(color=HV_COLOURS["LL"], label="low H, low V"), Patch(color=HV_COLOURS["LH"], label="low H, high V"),
    Patch(color=HV_COLOURS["HL"], label="high H, low V"), Patch(color=HV_COLOURS["HH"], label="high H, high V"),
    Line2D([], [], marker="o", color=BLACK, linestyle="", markersize=3.2, label="high exposure P"),
    Patch(facecolor="white", edgecolor=GREY, hatch="///", label="V undefined")],
    loc="upper right", bbox_to_anchor=(1.02, 1.0), frameon=False, fontsize=7, ncol=1)
for ax in axs.flat:  # 3 km scale bar
    ax.plot([0, 3], [-0.1, -0.1], color=BLACK, linewidth=2, clip_on=False)
    ax.text(1.5, 0.15, "3 km", ha="center", va="bottom", fontsize=7)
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
axs[0].set_ylim(0.78, 1.005)
axs[0].legend(handles=[
    Line2D([], [], color=BLACK, linewidth=1.6, label="all squares, mean"),
    Patch(color=GREY, alpha=0.35, label="all squares, 10–90%"),
    Line2D([], [], color=RED, linewidth=1.6, label="23 most vulnerable"),
    Line2D([], [], color=RED, linewidth=0.9, linestyle="--", label="  Diablo wind"),
    Line2D([], [], color=RED, linewidth=0.9, linestyle=":", label="  onshore wind")],
    loc="lower left", frameon=False, fontsize=6.5)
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
          frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0.2, 1.03))

ax = axs[1]
labels = ["H", "P", "V", "S", "C", "R", "E"]
image = ax.imshow(spearman.to_numpy(), vmin=-1, vmax=1, cmap="PuOr_r")
ax.set_xticks(range(7), labels); ax.set_yticks(range(7), labels)
for i in range(7):
    for j in range(7):
        value = spearman.to_numpy()[i, j]
        ax.text(j, i, f"{value:.1f}".replace("-0.0", "0.0"), ha="center", va="center", fontsize=6,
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
    ax.text(count + 0.8, i, str(count), va="center", fontsize=7)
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
# mean rule with two alternatives: at or above the median (strictly above zero for hazard, whose median is zero),
# and the top quarter of squares.

# %%
def classify(rule):
    if rule == "mean":
        cut = scores.loc[defined, AXES3].mean()
        flags = scores[AXES3].ge(cut)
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
for name, key in [("vulnerability", "V"), ("exposed_population_120", "P"), ("composite_score", "Q")]:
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
axs[1].legend(frameon=False, fontsize=6.5, loc="lower right")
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
ax.legend(frameon=False, title="Features", title_fontsize=7); ax.set_title("(a) Cluster quality", loc="left")

for ax, k, title in zip(axs[1:], (2, 3), ("(b) K = 2", "(c) K = 3")):
    lab = labels_k["four AUCs", k]
    order = lab.value_counts().index          # largest cluster first
    for rank, (cluster, colour) in enumerate(zip(order, [GREY, RED, BLUE])):
        members = (lab == cluster).to_numpy()
        ax.scatter(components[members, 0], components[members, 1], s=12, color=colour, alpha=0.8, linewidth=0,
                   label=f"cluster {rank + 1} (n = {members.sum()})")
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.0%})"); ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.0%})")
    ax.legend(frameon=False, fontsize=6.5); ax.set_title(title, loc="left")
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
# highest loss and the 12 with the most affected residents (2 in both). In each square 10 road corridors are chosen
# on ignitions 1–16 and tested on ignitions 17–32. Loss is the share of road nodes that either burn or lose every
# route to an exit within 120 minutes (a simpler indicator than the four AUCs above). Options:
#
# - **A**: the 10 chosen corridors never close, and neither do the junctions at their ends;
# - **A-arc**: the same 10 corridors never close, but their end junctions can still burn;
# - **A-random**, **A-random-arc**: the same with 10 random corridors;
# - **B60**, **B30**: wildland fuel is removed within 60 m or 30 m of the chosen corridors and the fires are simulated again.
#
# The effect is the mean over squares of (baseline − option) on the held-out fires; the interval is a bootstrap over
# ignitions within each square (2,000 resamples), as in the original analysis.

# %%
heldout = pd.read_csv(DRAFT / "inputs/mitigation/heldout_fires_by_radius.csv")
targets = pd.read_csv(ROOT / "contrib_priority_mitigation/fire_results/targets.csv").set_index("grid_id")
TARGET_SETS = {"high-loss squares": targets.index[targets.in_T1_high_risk],
               "most-affected squares": targets.index[targets.in_T2_most_affected],
               "all 22 squares": targets.index}
OPTIONS = ["A", "A-arc", "A-random", "A-random-arc", "B60", "B30"]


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
v4_fires = pd.concat([pd.read_csv(EXT / f"mitigation_{o}_fires.csv").assign(option=o) for o in ["baseline"] + V4_OPTIONS],
                     ignore_index=True)
v4_fires["V"] = 1 - v4_fires[METRICS].mean(axis=1)
v4_fires["residents"] = v4_fires.pop_unsafe - v4_fires.pop_unsafe_at_0       # residents who lost every safe route

rows = []
for set_name, members in TARGET_SETS.items():
    sub = v4_fires[v4_fires.grid_id.isin(members)]
    base = sub[sub.option == "baseline"].groupby("grid_id")[["V", "residents"]].mean()
    for option in V4_OPTIONS:
        effect, low, high_ = paired_effect(sub, option, "V")
        after = sub[sub.option == option].groupby("grid_id")[["V", "residents"]].mean()
        rows.append({"squares": set_name, "option": option, "baseline V x100": 100 * base.V.mean(),
                     "reduction of V x100": effect, "low": low, "high": high_,
                     "share of V removed": effect / (100 * base.V.mean()),
                     "baseline residents without safe route": base.residents.sum(),
                     "residents regaining a safe route": (base.residents - after.residents).sum(),
                     "share of residents": (base.residents - after.residents).sum() / base.residents.sum()})
mitigation_v4 = pd.DataFrame(rows).set_index(["squares", "option"])
union_v4 = mitigation_v4.loc["all 22 squares"]
fact("mitigation_v4_baseline_V_22", float(union_v4["baseline V x100"].iloc[0] / 100), "extension_results/mitigation_baseline_fires.csv")
fact("mitigation_v4_baseline_residents_22", float(union_v4["baseline residents without safe route"].iloc[0]), "extension_results/mitigation_baseline_fires.csv")
for option in V4_OPTIONS:
    fact(f"mitigation_v4_{option}_share_of_V_removed_22", float(union_v4.loc[option, "share of V removed"]), "extension_results")
    fact(f"mitigation_v4_{option}_share_of_residents_22", float(union_v4.loc[option, "share of residents"]), "extension_results")
    fact(f"mitigation_v4_{option}_residents_22", float(union_v4.loc[option, "residents regaining a safe route"]), "extension_results")
for set_name, key in [("high-loss squares", "T1"), ("most-affected squares", "T2")]:
    for option in ["A", "A-arc", "B60"]:
        fact(f"mitigation_v4_{option}_share_of_V_removed_{key}", float(mitigation_v4.loc[(set_name, option), "share of V removed"]), "extension_results")
mitigation_v4.round(3)

# %%
OPTION_STYLE = {"A": ("10 chosen corridors\n+ their junctions", BLUE, ""), "A-arc": ("10 chosen corridors,\nroads only", BLUE, "///"),
                "A-random": ("10 random corridors\n+ their junctions", GREY, ""), "A-random-arc": ("10 random corridors,\nroads only", GREY, "///"),
                "B60": ("Clear fuel within 60 m", GREEN, ""), "B30": ("Clear fuel within 30 m", GREEN, "///")}
fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.0), layout="constrained", width_ratios=[1.1, 1.1, 0.9])
y = np.arange(len(OPTIONS))[::-1]
ax = axs[0]
for position, option in zip(y, OPTIONS):
    row = union.loc[option]
    label, colour, hatch = OPTION_STYLE[option]
    ax.barh(position, row["reduction pp"], color=colour if not hatch else "white", edgecolor=colour, hatch=hatch, linewidth=1)
    ax.errorbar(row["reduction pp"], position, xerr=[[row["reduction pp"] - row["low"]], [row["high"] - row["reduction pp"]]],
                color=BLACK, linewidth=0.9, capsize=2)
ax.set_yticks(y, [OPTION_STYLE[o][0] for o in OPTIONS], fontsize=7)
ax.axvline(union["baseline loss %"].iloc[0], color=RED, linewidth=0.9, linestyle="--")
ax.text(union["baseline loss %"].iloc[0] - 0.15, y[-1] - 0.45, "loss without intervention", color=RED, fontsize=6.5,
        rotation=90, ha="right", va="bottom")
ax.set_xlabel("Loss reduction (pp)"); ax.set_title("(a) Road nodes", loc="left")

ax = axs[1]   # share of the baseline removed, under three ways of measuring the loss
measures_shown = [
    ("road nodes", GREY, (union["reduction pp"] / union["baseline loss %"]).reindex(V4_OPTIONS)),
    ("V (four indicators)", BLACK, union_v4["share of V removed"].reindex(V4_OPTIONS)),
    ("residents", ORANGE, union_v4["share of residents"].reindex(V4_OPTIONS)),
]
positions = np.arange(len(V4_OPTIONS))[::-1]
for k, (label, colour, values) in enumerate(measures_shown):
    ax.barh(positions + 0.26 * (1 - k), 100 * values.to_numpy(), height=0.24, color=colour, label=label)
ax.set_yticks(positions, ["corridors\n+ junctions", "corridors,\nroads only", "clear 60 m", "clear 30 m"], fontsize=7)
ax.set_xlabel("Share of baseline loss removed (%)"); ax.set_xlim(0, 100)
ax.legend(frameon=False, fontsize=6.5, loc="lower right")
ax.set_title("(b) Three loss measures", loc="left")

ax = axs[2]
for option, colour, marker, style, label in [("A-arc", BLUE, "o", "-", "roads only"), ("B60", GREEN, "s", "-", "clear 60 m"),
                                             ("B30", GREEN, "s", ":", "clear 30 m")]:
    ax.plot(by_radius.columns, by_radius.loc[option], color=colour, marker=marker, markersize=4, linestyle=style, label=label)
ax.set_xticks([30, 60, 90, 120]); ax.set_xlabel("Contact distance (m)")
ax.set_ylabel("Loss reduction (pp)"); ax.set_ylim(0, None); ax.grid(alpha=0.25, linewidth=0.5)
ax.legend(frameon=False, fontsize=6.5, loc="upper right"); ax.set_title("(c) Sensitivity", loc="left")
fig.savefig(FIGDIR / "fig6_mitigation.png")
plt.show()
by_radius.round(2)

# %% [markdown]
# **Figure 6.** Effect of idealised interventions in the 22 target squares, measured on fires that were not used to
# choose the corridors. (a) Reduction of the loss (share of road nodes burned or cut off from every exit within 120
# minutes) with 95% bootstrap intervals; the dashed line is the loss without intervention. Filled bars protect
# corridors together with their end junctions or clear a 60 m band; hatched bars protect the road only or clear a
# 30 m band. (b) Share of the baseline loss removed under three measures: road nodes lost, the vulnerability V built
# from the four egress indicators, and residents left without a safe route. (c) Dependence on the assumed distance
# at which fire closes a road. Most of the benefit of "protecting a corridor" comes from keeping its end junctions,
# which are themselves origins, from burning; protecting the road alone removes between a tenth and a third of the
# loss, depending on the measure. Fuel clearing works when the cleared band is at least as wide as the contact
# distance.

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
# The classes above count residents at road nodes that fire reaches. The V4 tables count residents inside the
# burned footprint, which gives small numbers because most simulated fires stay in vegetation. A third count adds
# the residents whose node is intact but who have no route that stays open long enough to leave the square.
# The table compares the definitions at 120 minutes.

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
    fact(f"exposure_{key}_sum", float(exposure_table.loc[name, "sum over squares"]), "extension_results/reference120_fires.csv")
    fact(f"exposure_{key}_max", float(exposure_table.loc[name, "largest square"]), "extension_results/reference120_fires.csv")
    fact(f"exposure_{key}_spearman_with_main", float(exposure_table.loc[name, "Spearman with main definition"]), "extension_results")
    fact(f"exposure_{key}_class_agreement", float(exposure_table.loc[name, "squares keeping their class"]), "extension_results")
    fact(f"exposure_{key}_HHH_squares", int(exposure_table.loc[name, "squares in class HHH"]), "extension_results")
cut_off = exposure["without a safe route"].sum() - scores.P_people.sum()
fact("residents_cut_off_but_not_reached", float(cut_off), "without a safe route minus reached by fire")
fact("share_cut_off_among_unsafe", float(cut_off / exposure["without a safe route"].sum()), "extension_results")
exposure_table.round(2)

# %% [markdown]
# ## 7. Register of numbers quoted in the paper

# %%
def tex_forms(value):
    """The ways a number can be printed in the paper: \\fact{key}, \\fact[int]{key}, \\fact[pct]{key}, ..."""
    if isinstance(value, str):
        return {"": re.sub(r"(?<=\d)-(?=\d)", "--", value)}      # ranges get an en dash
    v = float(value)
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
