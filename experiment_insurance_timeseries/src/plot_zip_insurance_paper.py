"""Render the ZIP insurance comparison at the paper's full figure width."""

import argparse
import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.lines import Line2D
from matplotlib.markers import MarkerStyle
from matplotlib.patches import Patch, Rectangle
from matplotlib.path import Path as MarkerPath
from matplotlib.ticker import PercentFormatter
from shapely import make_valid, union_all
from shapely.geometry import Point, box, shape

from plot_insurance_timeseries import ROOT, build_rows, ratio, read_csv


ZIPS = ("94707", "94709", "94703", "94708", "94704", "94705")
CONTEXT_LABELS = ("94804", "94805", "94803", "94530", "94706", "94710", "94702")
YEARS = range(2021, 2027)
INK, INK2, LINE = "#0b0b0b", "#52514e", "#c3c2b7"
SURFACE, NODATA = "#fcfcfb", "#e1e0d9"
BLUE, ORANGE = "#1c5cab", "#eb6834"
PREMIUM_AXIS = "#a44623"
SUMMITS = (
    ("Wildcat Peak", -122.26216, 37.91924),
    ("Grizzly Peak", -122.233800283, 37.882049342),
    ("Vollmer Peak", -122.2219123, 37.8832587),
)
SERIES = (
    ("voluntary_policy_change", "Voluntary market (Δ policies)", INK2, "o"),
    ("fair_plan_policy_change", "FAIR Plan (Δ policies)", BLUE, "o"),
    ("average_premium_growth_yoy", "Average premium growth (%)", ORANGE, "s"),
)
STYLE = {
    "font.family": "DejaVu Sans", "font.size": 7.5, "text.color": INK,
    "axes.edgecolor": LINE, "axes.labelcolor": INK, "axes.titlecolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.facecolor": SURFACE,
    "figure.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
    "hatch.linewidth": 0.55,
}


def insurance_rows():
    counts = {(r["zip"], r["year"]): r for r in build_rows({}, zip_codes=ZIPS)}
    premiums = {
        (r["zip"], int(r["year"])): ratio(float(r["earned_premium_usd"]), float(r["earned_exposure"]))
        for r in read_csv("sb824_homeowners_zip_year.csv")
        if r["earned_premium_usd"] and r["earned_exposure"]
    }
    rows = []
    for code in ZIPS:
        for year in YEARS:
            current = counts[code, year]
            prior = counts[code, year - 1]
            total = current.get("market_new_plus_renewed")
            prior_total = prior.get("market_new_plus_renewed")
            premium = premiums.get((code, year))
            prior_premium = premiums.get((code, year - 1))
            change = total - prior_total if total is not None and prior_total is not None else None
            growth = ratio(premium - prior_premium, prior_premium) if premium is not None and prior_premium else None
            rows.append({
                "zip": code, "year": year,
                "voluntary_new_plus_renewed": total,
                "voluntary_policy_change": change,
                "fair_plan_in_force_sep30": current.get("fair_plan_policies_sep30"),
                "fair_plan_policy_change": current.get("fair_plan_change"),
                "average_premium_growth_yoy": growth,
            })
    return rows


def features(filename, key):
    with (ROOT / "inputs" / filename).open(encoding="utf-8") as source:
        records = json.load(source)["features"]
    return {key(record): make_valid(shape(record["geometry"])) for record in records}


def paint(ax, geometry, color, edge, linewidth):
    for part in getattr(geometry, "geoms", (geometry,)):
        if part.geom_type != "Polygon":
            continue
        ax.fill(*part.exterior.xy, facecolor=color, edgecolor=edge, lw=linewidth)
        for hole in part.interiors:
            ax.fill(*hole.xy, facecolor=SURFACE, edgecolor=edge, lw=linewidth)


def map_axes(ax, extent):
    west, south, east, north = extent.bounds
    ax.set(xlim=(west, east), ylim=(south, north))
    ax.set_aspect(1 / math.cos(math.radians((south + north) / 2)))
    ax.set_axis_off()


def regional_map(ax, counties, detail, scale=1):
    extent = box(-122.65, 37.43, -121.40, 38.10)
    map_axes(ax, extent)
    for code, geometry in counties.items():
        is_east_bay = code in {"06001", "06013"}
        paint(ax, geometry.intersection(extent), NODATA if is_east_bay else "#f0f0ed", SURFACE, 0.45)
    west, south, east, north = detail.bounds
    ax.add_patch(Rectangle((west, south), east - west, north - south,
                           fill=False, edgecolor=INK2, lw=0.65))
    ax.text(-121.91, 37.95, "Contra Costa", ha="center", va="center", fontsize=6.3 * scale)
    ax.text(-121.81, 37.66, "Alameda", ha="center", va="center", fontsize=6.3 * scale)


def local_map(ax, zones, extent, show_summits=False, hills_file=None, hatch_pattern=None,
              relief_strength=None, scale=1, context_labels=CONTEXT_LABELS):
    map_axes(ax, extent)
    for code, geometry in sorted(zones.items(), key=lambda item: item[0] in ZIPS):
        if code not in ZIPS:
            paint(ax, geometry.intersection(extent), NODATA, SURFACE, 0.29)
    for code in ZIPS:
        paint(ax, zones[code].intersection(extent), "#cde2fb", INK2, 0.42)
    if relief_strength is not None:
        from terrain_hill_symbols import shaded_relief

        land = union_all([geometry.intersection(extent) for geometry in zones.values()])
        lon, lat, relief = shaded_relief(hills_file, extent, land, strength=relief_strength)
        ax.pcolormesh(lon, lat, relief, shading="nearest", rasterized=True, zorder=1.5)
    elif hatch_pattern:
        from terrain_hill_symbols import hill_area_grid

        land = union_all([geometry.intersection(extent) for geometry in zones.values()])
        lon, lat, mask = hill_area_grid(hills_file, extent, land)
        hatching = ax.contourf(lon, lat, mask.astype(float), levels=(0.5, 1.5),
                              colors="none", hatches=[hatch_pattern], zorder=1.5)
        hatching.set_edgecolor("#ffffff")
        hatching.set_linewidth(0)
    elif hills_file is not None:
        from terrain_hill_symbols import hill_centers

        land = union_all([geometry.intersection(extent) for geometry in zones.values()])
        centers = hill_centers(hills_file, extent, land)
        hill = MarkerStyle(MarkerPath([(-1, -0.3), (-0.38, 0.55), (0.24, -0.3),
                                       (0.03, 0), (0.41, 0.43), (1, -0.3)],
                                      [MarkerPath.MOVETO, MarkerPath.LINETO, MarkerPath.LINETO,
                                       MarkerPath.MOVETO, MarkerPath.LINETO, MarkerPath.LINETO]))
        longitudes, latitudes = zip(*centers)
        ax.plot(longitudes, latitudes, linestyle="none", marker=hill, ms=7.5,
                markeredgewidth=0.8, markeredgecolor="#786647", markerfacecolor="none",
                zorder=2.5)
    label_overrides = {"94702": (-122.291, 37.859), "94706": (-122.298, 37.891)}
    for code in context_labels:
        area = zones[code].intersection(extent)
        if area.area < 0.00018:
            continue
        label = Point(label_overrides[code]) if code in label_overrides else None
        point = label if label is not None and area.contains(label) else area.representative_point()
        ax.text(point.x, point.y, code, ha="center", va="center", fontsize=6.2 * scale, color=INK2)
    if show_summits:
        for _, lon, lat in SUMMITS:
            ax.plot(lon, lat, marker="^", ms=4.8, markerfacecolor="#665945",
                    markeredgecolor=SURFACE, markeredgewidth=0.55, linestyle="none", zorder=4)


def zip_chart(ax, code, rows, scale=1):
    premium_ax = ax.twinx()
    count_limits = (-200, 350)
    percent_limits = (-8, 14)
    ax.set(xlim=(2020.86, 2026.14), ylim=count_limits, xticks=list(YEARS), yticks=(-200, 0, 150, 300))
    premium_ax.set(ylim=percent_limits, yticks=(-8, 0, 6, 12))
    ax.set_title(code, loc="left", fontsize=9 * scale, pad=3 * scale)
    premium_ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    ax.tick_params(axis="x", length=2, width=0.55, pad=2 * scale, labelsize=6.2 * scale)
    ax.tick_params(axis="y", length=2, width=0.55, pad=2 * scale, labelsize=6.5 * scale)
    premium_ax.tick_params(axis="y", length=2, width=0.55, pad=2 * scale, labelsize=6.5 * scale,
                           colors=PREMIUM_AXIS)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.5)
        spine.set_edgecolor(INK2)
    for spine in premium_ax.spines.values():
        spine.set_visible(False)

    for key, _, color, marker in SERIES:
        is_percent = key == "average_premium_growth_yoy"
        target = premium_ax if is_percent else ax
        limits = percent_limits if is_percent else count_limits
        factor = 100 if is_percent else 1
        values = [factor * row[key] if row[key] is not None else math.nan for row in rows]
        if any(not limits[0] <= value <= limits[1] for value in values if math.isfinite(value)):
            raise ValueError(f"{code} values exceed the axis for {key}")
        target.plot(list(YEARS), values, color=color, marker=marker, lw=0.9 * scale, ms=2.5 * scale,
                    markeredgewidth=0.65 * scale,
                    markerfacecolor=SURFACE if key == "fair_plan_policy_change" else color)


def connect(fig, local, chart, left, position, scale=1):
    origin = fig.transFigure.inverted().transform(local.transData.transform(position))
    endpoint = fig.transFigure.inverted().transform(chart.transAxes.transform((1.19 if left else -0.19, 0.53)))
    elbow_x = 0.345 if left else 0.674
    fig.add_artist(Line2D((origin[0], elbow_x, endpoint[0]), (origin[1], endpoint[1], endpoint[1]),
                          transform=fig.transFigure, color=INK2, lw=0.45 * scale, zorder=5,
                          marker="o", markevery=[0], ms=2 * scale, markeredgewidth=0))
    return origin


def render(rows, output, show_summits=False, hills_file=None, hatch_hills=False,
           hatch_legend=False, hatch_dense=False, relief_strength=None, slides=False):
    zctas = features("berkeley_highres_zctas.geojson", lambda rec: rec["properties"]["zip"])
    with (ROOT / "inputs" / "berkeley_water_2024.geojson").open(encoding="utf-8") as source:
        water = union_all([
            make_valid(shape(record["geometry"])) for record in json.load(source)["features"]
            if record["properties"]["MTFCC"] == "H2051"
        ])
    zctas = {code: geometry.difference(water) for code, geometry in zctas.items()}
    counties = features("east_bay_counties.geojson", lambda rec: rec["id"])
    detail = box(-122.355, 37.815, -122.202, 37.955)
    style = {**STYLE, "hatch.linewidth": 0.36} if hatch_legend else STYLE
    hatch_pattern = "////" if hatch_hills or hatch_legend else None
    if hatch_dense:
        hatch_pattern = "///////"
    scale = 2 if slides else 1
    context_labels = tuple(code for code in CONTEXT_LABELS if code != "94702") if slides else CONTEXT_LABELS
    with plt.rc_context(style):
        fig = plt.figure(figsize=(12.8, 7.2) if slides else (7.2, 4.85))
        regional = fig.add_axes((0.385, 0.746, 0.23, 0.217))
        local = fig.add_axes((0.320, 0.130, 0.371, 0.611))
        regional_map(regional, counties, detail, scale=scale)
        local_map(local, zctas, detail, show_summits=show_summits,
                  hills_file=hills_file, hatch_pattern=hatch_pattern, relief_strength=relief_strength,
                  scale=1.6 if slides else 1, context_labels=context_labels)
        if hatch_legend or hatch_dense:
            terrain_key = Patch(facecolor="#cecdc3", edgecolor="white", linewidth=0, hatch=hatch_pattern)
            local.legend([terrain_key], ["Hilly terrain"], loc="upper right",
                         bbox_to_anchor=(1, -0.018), borderaxespad=0, borderpad=0,
                         handlelength=2.5, handleheight=1.0, fontsize=6.6, frameon=False)
        charts = {}
        for index, code in enumerate(ZIPS):
            left = index < 3
            chart = fig.add_axes((0.063 if left else 0.728, (0.724, 0.436, 0.148)[index % 3], 0.209, 0.195))
            zip_chart(chart, code, [row for row in rows if row["zip"] == code], scale=scale)
            charts[code] = (chart, left)

        labels = {
            "94707": (-122.2817, 37.8952), "94709": (-122.2689, 37.8793),
            "94703": (-122.2772, 37.8573), "94708": (-122.2622, 37.9072),
            "94704": (-122.2615, 37.8682), "94705": (-122.2315, 37.8583),
        }
        for code, (chart, left) in charts.items():
            geometry = zctas[code]
            position = labels[code]
            if not geometry.contains(Point(position)):
                location = geometry.representative_point()
                position = (location.x, location.y)
            origin_x, origin_y = connect(fig, local, chart, left, position, scale=scale)
            fig.text(origin_x, origin_y + 0.011, code, ha="center", va="bottom", fontsize=7 * scale, zorder=6,
                     path_effects=[patheffects.withStroke(linewidth=1.8 * scale, foreground=SURFACE)])

        handles = [
            Line2D([], [], color=color, marker=marker, linewidth=scale, ms=3 * scale,
                   markerfacecolor=SURFACE if key == "fair_plan_policy_change" else color)
            for key, _, color, marker in SERIES
        ]
        fig.legend(handles, [series[1] for series in SERIES], loc="lower center",
                   bbox_to_anchor=(0.5, 0.018), ncol=3, frameon=False, handlelength=1.7, columnspacing=1.4,
                   fontsize=STYLE["font.size"] * scale)
        filename = "insurance_zip_map_paper"
        if show_summits:
            filename = "insurance_zip_map_summits"
        if relief_strength is not None and relief_strength >= 2:
            filename = "insurance_zip_map_relief_bold"
        elif relief_strength is not None:
            filename = "insurance_zip_map_relief_strong" if relief_strength > 1 else "insurance_zip_map_relief"
        elif hatch_dense:
            filename = "insurance_zip_map_hatched_dense"
        elif hatch_legend:
            filename = "insurance_zip_map_hatched_legend"
        elif hatch_hills:
            filename = "insurance_zip_map_hatched"
        elif hills_file is not None:
            filename = "insurance_zip_map_hills"
        if slides:
            filename = "insurance_zip_map_slides"
        fig.savefig(output / f"{filename}.pdf")
        fig.savefig(output / f"{filename}.png", dpi=300)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    terrain = parser.add_mutually_exclusive_group()
    terrain.add_argument("--summits", action="store_true", help="Render the separate summit-marker version")
    terrain.add_argument("--hills", action="store_true", help="Render the separate hill-area symbol version")
    terrain.add_argument("--hatch-hills", action="store_true", help="Render the separate hatched terrain version")
    terrain.add_argument("--hatch-legend", action="store_true", help="Render finer terrain hatching with a map legend")
    terrain.add_argument("--hatch-dense", action="store_true", help="Render denser terrain hatching with a map legend")
    terrain.add_argument("--relief", action="store_true", help="Render a shaded relief basemap")
    terrain.add_argument("--relief-strong", action="store_true", help="Render a higher-contrast shaded relief basemap")
    terrain.add_argument("--relief-bold", action="store_true", help="Render deeper shadows and brighter terrain highlights")
    terrain.add_argument("--slides", action="store_true", help="Render a 16:9 shaded relief figure with larger type")
    args = parser.parse_args()
    output = args.output or ROOT / "output" / ("zip_map_summits" if args.summits else "zip_map_paper")
    hills_file = None
    relief_strength = 1.65 if args.relief_strong else 1.0 if args.relief else None
    if args.relief_bold or args.slides:
        relief_strength = 2.65
    if args.hills or args.hatch_hills or args.hatch_legend or args.hatch_dense or relief_strength is not None:
        from terrain_hill_symbols import TERRAIN_GRID

        hills_file = TERRAIN_GRID
        folder = "zip_map_hills"
        if args.slides:
            folder = "zip_map_slides"
        elif args.relief_bold:
            folder = "zip_map_relief_bold"
        elif args.relief_strong:
            folder = "zip_map_relief_strong"
        elif args.relief:
            folder = "zip_map_relief"
        elif args.hatch_dense:
            folder = "zip_map_hatched_dense"
        elif args.hatch_legend:
            folder = "zip_map_hatched_legend"
        elif args.hatch_hills:
            folder = "zip_map_hatched"
        output = args.output or ROOT / "output" / folder
    output.mkdir(parents=True, exist_ok=True)
    rows = insurance_rows()
    render(rows, output, show_summits=args.summits, hills_file=hills_file,
           hatch_hills=args.hatch_hills, hatch_legend=args.hatch_legend, hatch_dense=args.hatch_dense,
           relief_strength=relief_strength, slides=args.slides)
    if not args.summits and hills_file is None:
        with (output / "insurance_zip_map_paper.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
