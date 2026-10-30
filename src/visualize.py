"""English scientific figures, result notebook, and a fully local SVG map viewer."""
from __future__ import annotations

import json

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from .common import atomic_json, log, path


def geojson(frame):
    # Vectorized geometry serialization avoids GeoDataFrame.iterfeatures' slow
    # per-row construction for hundreds of local intersection networks.
    props = records(pd.DataFrame(frame.drop(columns=[frame.geometry.name])))
    geometries = shapely.to_geojson(frame.geometry.array)
    return {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": p, "geometry": json.loads(g) if g else None}
        for p, g in zip(props, geometries)]}


def plotting(cfg, communities, raw, summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False})
    land = communities.set_geometry("geometry")
    # Tiny residual land fragments in a county-wide water block group must not
    # zoom the overview out to the whole Bay. All units stay in saved data.
    view_bounds = land.loc[land.land_area_m2 >= 1000].total_bounds
    def extent(ax):
        x0, y0, x1, y1 = view_bounds
        pad = max(x1-x0, y1-y0) * 0.04
        ax.set_xlim(x0-pad, x1+pad)
        ax.set_ylim(y0-pad, y1+pad)
    fig, axes = plt.subplots(1, 2, figsize=(12, 7), constrained_layout=True)
    for ax, column, title in zip(axes, ["population_density_km2", "income_estimate"],
                                 ["Population density (people / km²)", "Area-weighted income proxy (2024 USD)"]):
        land.plot(column=column, ax=ax, cmap="YlGnBu", legend=True,
                  norm=PowerNorm(gamma=0.5) if column == "population_density_km2" else None,
                  edgecolor="white", linewidth=0.15, missing_kwds={"color": "#ddd", "label": "Missing"})
        ax.set_title(title)
        ax.set_axis_off()
        extent(ax)
    fig.suptitle("Berkeley–Oakland | 1.5 km squares | Area-weighted ACS 2024 attributes")
    fig.savefig(path("output/grid1500/figures/static_attributes.png"), dpi=180)
    plt.close(fig)

    final = summary.loc[summary.time_min == max(cfg["times_min"])]
    merged = land.merge(final, on="GEOID", how="left")
    fig, axes = plt.subplots(1, 3, figsize=(16, 7), constrained_layout=True)
    for ax, column, title in zip(axes, ["connectivity_mean", "efficiency_mean", "affected_area_fraction_mean"],
                                 ["Connectivity", "Distance efficiency retention", "Affected land fraction"]):
        merged.plot(column=column, ax=ax, cmap="YlOrRd" if "affected" in column else "YlGnBu",
                    vmin=0, vmax=1, legend=True, edgecolor="white", linewidth=0.15,
                    missing_kwds={"color": "#ddd", "label": "Missing / invalid"})
        ax.set_title(title)
        ax.set_axis_off()
        extent(ax)
    fig.suptitle("120 minutes | Mean of 10 independent local ignitions per 1.5 km grid\nEach study grid has its own fire scenarios")
    fig.savefig(path("output/grid1500/figures/final_mean_maps.png"), dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    completed = final.dropna(subset=["efficiency_mean"])
    examples = completed.nsmallest(3, "efficiency_mean").GEOID.tolist()
    for metric, ax in zip(["connectivity", "efficiency"], axes):
        for geoid in examples:
            data = summary.loc[summary.GEOID == geoid].sort_values("time_min")
            ax.plot(data.time_min, data[f"{metric}_mean"], marker="o", label=str(geoid))
            ax.fill_between(data.time_min, data[f"{metric}_min"], data[f"{metric}_max"], alpha=0.12)
        ax.set(xlabel="Minutes since ignition (0 = no-fire baseline)", ylabel=metric.capitalize(),
               ylim=(-0.02, 1.02), title="Connectivity" if metric == "connectivity" else "Shortest-path distance retention")
        ax.grid(alpha=0.15)
        if examples:
            ax.legend(title="Three lowest mean efficiency grids", fontsize=8)
    fig.suptitle("10-ignition mean and min–max envelope (not a confidence interval)")
    fig.savefig(path("output/grid1500/figures/dynamic_metrics.png"), dpi=180)
    plt.close(fig)


HTML = path("src/map_template.html").read_text(encoding="utf-8")


def records(frame):
    # pandas handles NaN -> null and numpy scalar conversion correctly.
    return json.loads(frame.to_json(orient="records"))


def write_asset(task):
    geoid, b, community_geojson, metric_records = task
    folder = path(f"output/grid1500/simulations/{geoid}")
    local = path(f"data/processed/grid1500/networks/{geoid}")
    edges = gpd.read_parquet(local / "edges.parquet")[["edge_id", "geometry"]]
    edges.geometry = shapely.set_precision(edges.geometry.simplify(2), 0.1)
    nodes = gpd.read_parquet(local / "nodes.parquet").reset_index()
    nodes = nodes.rename(columns={nodes.columns[0]: "node_id"})
    nodes = nodes[["node_id", "is_origin", "is_destination", "geometry"]]
    fires = gpd.read_parquet(folder / "fires.parquet")
    fires.geometry = shapely.set_precision(fires.geometry.simplify(2), 0.1)
    payload = {"GEOID": str(geoid), "cities": b.cities, "population": None if pd.isna(b.population_estimate) else float(b.population_estimate),
               "income": None if pd.isna(b.income_estimate) else float(b.income_estimate), "density": None if pd.isna(b.population_density_km2) else float(b.population_density_km2),
               "community": community_geojson,
               "edges": geojson(edges), "nodes": geojson(nodes),
               "ignitions": geojson(gpd.read_parquet(folder / "ignitions.parquet")),
               "fires": geojson(fires),
               "metrics": metric_records,
               "failures": records(pd.read_parquet(folder / "failures.parquet"))}
    path(f"output/grid1500/maps/assets/{geoid}.js").write_text("window.receiveCommunity(" + json.dumps(payload, separators=(",", ":"), allow_nan=False) + ");", encoding="utf-8")
    return geoid


def viewer(cfg, communities, raw, summary):
    overview = communities[["GEOID", "cities", "land_area_m2", "geometry"]].copy()
    overview.geometry = shapely.set_precision(overview.geometry.simplify(4), 0.1)
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(geoid, communities.loc[communities.GEOID == geoid].iloc[0],
             geojson(overview.loc[overview.GEOID == geoid]),
             records(raw.loc[raw.GEOID == geoid])) for geoid in raw.GEOID.unique()]
    # Independent local map assets can be rendered concurrently; scientific
    # simulation and OD results are already fixed and are never modified here.
    with ProcessPoolExecutor(max_workers=4) as pool:
        for position, _ in enumerate(pool.map(write_asset, jobs, chunksize=2), 1):
            if position % 50 == 0:
                log(f"Map assets: {position}/{len(jobs)}")
    write_viewer_page(cfg, communities, raw, summary)


def write_viewer_page(cfg, communities, raw, summary):
    from .map_basemap import write_basemap
    write_basemap(communities)
    overview = communities[["GEOID", "cities", "land_area_m2", "geometry"]].copy()
    overview.geometry = shapely.set_precision(overview.geometry.simplify(4), 0.1)
    html = HTML.replace("__OVERVIEW__", json.dumps(geojson(overview), separators=(",", ":")))
    html = html.replace("__SUMMARY__", json.dumps(records(summary), separators=(",", ":")))
    eligible = communities.loc[communities.GEOID.isin(raw.loc[raw.status == "ok", "GEOID"])]
    initial = str(eligible.nlargest(1, "population_estimate").iloc[0].GEOID) if len(eligible) else str(communities.iloc[0].GEOID)
    html = html.replace("__SETTINGS__", json.dumps({"scenarios": cfg["scenarios"], "times_min": cfg["times_min"], "initial_grid": initial}))
    path("output/grid1500/maps/explorer.html").write_text(html, encoding="utf-8")



def refresh_viewer():
    """Refresh HTML and context layers without recalculating simulations/assets."""
    from .common import config, initialize
    initialize()
    units = gpd.read_parquet(path("data/processed/grid1500/units/units.parquet"))
    raw = pd.read_parquet(path("output/grid1500/summaries/all_metrics.parquet"))
    summary = pd.read_parquet(path("output/grid1500/summaries/monte_carlo_summary.parquet"))
    write_viewer_page(config(), units, raw, summary)
    return path("output/grid1500/maps/explorer.html")


def notebook():
    import nbformat as nbf
    path("notebooks").mkdir(exist_ok=True)
    n = nbf.v4.new_notebook()
    n.cells = [nbf.v4.new_markdown_cell("# Berkeley–Oakland 1.5 km internal-OD grid example\n\nResults are independent local ignition experiments, not a shared regional fire. Each study grid has 10 scenarios and five time snapshots. Figures and labels are in English."),
        nbf.v4.new_code_cell("from pathlib import Path\nimport pandas as pd\nfrom IPython.display import display, Image, FileLink\nROOT = Path.cwd()\nif ROOT.name == 'notebooks':\n    ROOT = ROOT.parent\nassert (ROOT / 'configs/default.json').exists(), 'Start Jupyter from project/ or project/notebooks/'\nraw = pd.read_parquet(ROOT / 'output/grid1500/summaries/all_metrics.parquet')\nsummary = pd.read_parquet(ROOT / 'output/grid1500/summaries/monte_carlo_summary.parquet')\nstatic = pd.read_csv(ROOT / 'data/processed/grid1500/units/static_attributes.csv', dtype={'GEOID': str})\ndisplay(static.head(), summary.head())"),
        nbf.v4.new_code_cell("import json\ndisplay(json.loads((ROOT / 'output/grid1500/summaries/run_report.json').read_text(encoding='utf-8')))\ndisplay(raw.groupby('status').size())"),
        nbf.v4.new_code_cell("for name in ['static_attributes', 'final_mean_maps', 'dynamic_metrics']:\n    display(Image(filename=str(ROOT / f'output/grid1500/figures/{name}.png')))"),
        nbf.v4.new_markdown_cell("## Inspect a study grid\nChoose a grid_id from the static table (GEOID is a compatibility alias). Efficiency is mean normal/disrupted shortest **road distance**, with zero for unreachable baseline OD pairs. Population exposure assumes uniform density. Gray polygons represent missing/invalid metrics."),
        nbf.v4.new_code_cell("geoid = raw.loc[raw.status.eq('ok'), 'GEOID'].iloc[0]\ndisplay(raw.loc[raw.GEOID.eq(geoid)])\n# Open output/grid1500/maps/explorer.html directly in a browser for the offline interactive map.\nprint(ROOT / 'output/grid1500/maps/explorer.html')")]
    n.metadata.kernelspec = {"display_name": "Python 3 (society)", "language": "python", "name": "python3"}
    nbf.write(n, path("notebooks/grid1500_results.ipynb"))


def render(cfg, communities):
    raw = pd.read_parquet(path("output/grid1500/summaries/all_metrics.parquet"))
    summary = pd.read_parquet(path("output/grid1500/summaries/monte_carlo_summary.parquet"))
    plotting(cfg, communities, raw, summary)
    viewer(cfg, communities, raw, summary)
    notebook()
    log("Figures, offline map explorer, and result notebook ready")
