"""Draw five ZIP-level insurance charts around the study-area map."""

import argparse
import csv
import json
import math
import os
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

from plot_insurance_timeseries import ROOT, build_rows, font, numeric_limits, ratio, read_csv


CARDS = {
    "94707": (82, 342), "94709": (82, 780), "94703": (82, 1218),
    "94708": (1740, 522), "94705": (1740, 1022),
}
CARD_WIDTH, CARD_HEIGHT = 708, 398
YEARS = range(2020, 2027)
MAP_BOX = (820, 335, 1710, 1640)
MAP_EXTENT = (-122.323, 37.835, -122.207, 37.930)
INK, GRAY, GRID = "#22333C", "#536469", "#E1E8E8"
DECLINE, PREMIUM, FAIR, DOLLARS = "#27568C", "#B34732", "#027E78", "#66528A"
SERIES = (
    ("voluntary_policy_decline_yoy", DECLINE),
    ("average_premium_growth_yoy", PREMIUM),
    ("fair_plan_policy_change", FAIR),
)
RATE_TICKS = (-4, 0, 4, 8, 12, 16)
COUNT_TICKS = (-100, 0, 100, 200, 300, 400)


def insurance_rows():
    counts = {(r["zip"], r["year"]): r for r in build_rows({})}
    premiums = {
        (r["zip"], int(r["year"])): ratio(float(r["earned_premium_usd"]), float(r["earned_exposure"]))
        for r in read_csv("sb824_homeowners_zip_year.csv")
        if r["earned_premium_usd"] and r["earned_exposure"]
    }
    rows = []
    for code in CARDS:
        for year in YEARS:
            current = counts[code, year]
            prior = counts[code, year - 1]
            total = current.get("market_new_plus_renewed")
            prior_total = prior.get("market_new_plus_renewed")
            premium = premiums.get((code, year))
            prior_premium = premiums.get((code, year - 1))
            # CDI changed the voluntary-market reporting basis at the 2020 boundary.
            decline = ratio(prior_total - total, prior_total) if year > 2020 and total is not None and prior_total is not None else None
            growth = ratio(premium - prior_premium, prior_premium) if premium is not None and prior_premium else None
            rows.append({
                "zip": code, "year": year,
                "voluntary_new_plus_renewed": total,
                "voluntary_policy_decline_yoy": decline,
                "fair_plan_in_force_sep30": current.get("fair_plan_policies_sep30"),
                "fair_plan_policy_change": current.get("fair_plan_change"),
                "average_annual_premium_usd": premium,
                "average_premium_growth_yoy": growth,
            })
    return rows


def headline_font():
    windows = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
    for name in (windows / "georgiab.ttf", "DejaVuSerif-Bold.ttf"):
        try:
            return ImageFont.truetype(str(name), 70)
        except OSError:
            continue
    return font(70, bold=True)


def point_in_ring(point, ring):
    px, py = point
    inside = False
    for (x1, y1), (x2, y2) in zip(ring, ring[1:]):
        if (y1 > py) != (y2 > py) and px < x1 + (x2 - x1) * (py - y1) / (y2 - y1):
            inside = not inside
    return inside


def label_position(rings):
    ring = rings[0]
    edges = list(zip(ring, ring[1:]))
    areas = [x1 * y2 - x2 * y1 for (x1, y1), (x2, y2) in edges]
    scale = 3 * sum(areas)
    center = tuple(sum((a[i] + b[i]) * area for (a, b), area in zip(edges, areas)) / scale for i in (0, 1))
    if point_in_ring(center, ring) and not any(point_in_ring(center, hole) for hole in rings[1:]):
        return center
    xs, ys = zip(*ring)
    candidates = [
        (x, y) for x in range(round(min(xs)), round(max(xs)), 8)
        for y in range(round(min(ys)), round(max(ys)), 8)
        if point_in_ring((x, y), ring) and not any(point_in_ring((x, y), hole) for hole in rings[1:])
    ]
    return min(candidates, key=lambda p: math.dist(p, center))


def draw_map(image, zones):
    left, top, right, bottom = MAP_BOX
    width, height = right - left, bottom - top
    west, south, east, north = MAP_EXTENT
    x_factor = math.cos(math.radians((south + north) / 2))
    scale = min(width / ((east - west) * x_factor), height / (north - south))
    map_image = Image.new("RGB", (width, height), "#F8FAFA")
    draw = ImageDraw.Draw(map_image)
    anchors = {}

    def project(point):
        lon, lat = point[:2]
        return (width / 2 + (lon - (west + east) / 2) * scale * x_factor,
                height / 2 - (lat - (south + north) / 2) * scale)

    for feature in sorted(zones["features"], key=lambda feature: feature["properties"]["zip"] in CARDS):
        code = feature["properties"]["zip"]
        geometry = feature["geometry"]
        polygons = geometry["coordinates"]
        if geometry["type"] == "Polygon":
            polygons = [polygons]
        projected = [[list(map(project, ring)) for ring in polygon] for polygon in polygons]
        selected = code in CARDS
        for polygon in projected:
            draw.polygon(polygon[0], fill="#D6E6E8" if selected else "#EEF1F0",
                         outline="#79989F" if selected else "#D3DCD9", width=3 if selected else 2)
            for hole in polygon[1:]:
                draw.polygon(hole, fill="#F8FAFA", outline="#D3DCD9", width=2)
        if selected:
            rings = max(projected, key=lambda p: len(p[0]))
            px, py = label_position(rings)
            direction = -1 if CARDS[code][0] < left else 1
            offsets = range(63, -1, -1)
            port_x = next(
                px + direction * offset for offset in offsets
                if point_in_ring((px + direction * offset, py), rings[0])
                and not any(point_in_ring((px + direction * offset, py), hole) for hole in rings[1:])
            )
            anchors[code] = (round(px + left), round(py + top), round(port_x + left))

    bar_x, bar_y, bar_width = 58, height - 62, round(scale / 111.2)
    draw.line((bar_x, bar_y, bar_x + bar_width, bar_y), fill=INK, width=3)
    for x in (bar_x, bar_x + bar_width):
        draw.line((x, bar_y - 6, x, bar_y + 6), fill=INK, width=3)
    draw.text((bar_x + bar_width / 2, bar_y + 13), "1 km", anchor="mt", font=font(22), fill=INK)
    draw.text((width - 64, 61), "N", anchor="mb", font=font(25, True), fill=INK)
    draw.line((width - 64, 75, width - 64, 118), fill=INK, width=3)
    draw.polygon(((width - 64, 70), (width - 71, 84), (width - 57, 84)), fill=INK)
    image.paste(map_image, (left, top))
    ImageDraw.Draw(image).rectangle(MAP_BOX, outline="#D9E3E2", width=2)
    return anchors


def draw_lines(draw, rows, key, color, x_pos, y_pos):
    points = [(row["year"], row[key]) for row in rows if row[key] is not None]
    for (prev_year, prev), (year, value) in zip(points, points[1:]):
        if year == prev_year + 1:
            draw.line((x_pos(prev_year), y_pos(prev), x_pos(year), y_pos(value)), fill=color, width=5)
    for year, value in points:
        x, y = x_pos(year), y_pos(value)
        if key == "fair_plan_policy_change":
            draw.ellipse((x - 6, y - 6, x + 6, y + 6), fill="white", outline=color, width=3)
        else:
            draw.ellipse((x - 5, y - 5, x + 5, y + 5), fill=color)


def draw_card(draw, code, rows, dollar_top):
    x, y = CARDS[code]
    draw.rectangle((x, y, x + CARD_WIDTH, y + CARD_HEIGHT), fill="white", outline="#C9D7D8", width=2)
    draw.text((x + 24, y + 16), code, font=font(38, True), fill=INK)
    left, right = x + 78, x + CARD_WIDTH - 72
    top, bottom = y + 82, y + 250

    def xpos(year):
        return round(left + 13 + (right - left - 26) * (year - 2020) / 6)

    def rate_y(value):
        return top + (bottom - top) * (RATE_TICKS[-1] - 100 * value) / (RATE_TICKS[-1] - RATE_TICKS[0])

    def count_y(value):
        return top + (bottom - top) * (COUNT_TICKS[-1] - value) / (COUNT_TICKS[-1] - COUNT_TICKS[0])

    for percent, count in zip(RATE_TICKS, COUNT_TICKS):
        gy = rate_y(percent / 100)
        draw.line((left, gy, right, gy), fill="#A5B7B7" if percent == 0 else GRID, width=2)
        draw.text((left - 10, gy), f"{percent}%", anchor="rm", font=font(21), fill=GRAY)
        draw.text((right + 10, gy), str(count), anchor="lm", font=font(21), fill=FAIR)
    for key, color in SERIES:
        draw_lines(draw, rows, key, color, xpos, count_y if key == SERIES[2][0] else rate_y)

    dollars_top, dollars_bottom = y + 298, y + 357
    draw.line((left, dollars_top, right, dollars_top), fill=GRID, width=2)
    draw.line((left, dollars_bottom, right, dollars_bottom), fill=GRID, width=2)
    draw.text((left - 10, dollars_top), f"${dollar_top / 1000:g}k", anchor="rm", font=font(21), fill=DOLLARS)
    draw.text((left - 10, dollars_bottom), "$0", anchor="rm", font=font(21), fill=DOLLARS)
    draw_lines(draw, rows, "average_annual_premium_usd", DOLLARS, xpos,
               lambda value: dollars_bottom - (dollars_bottom - dollars_top) * value / dollar_top)
    for year in (2020, 2023, 2026):
        draw.text((xpos(year), y + 374), str(year), anchor="mm", font=font(21), fill=GRAY)


def render(rows, zones, output):
    for key, limit, factor in ((SERIES[0][0], RATE_TICKS, 100), (SERIES[1][0], RATE_TICKS, 100),
                               (SERIES[2][0], COUNT_TICKS, 1)):
        if any(not limit[0] <= item[key] * factor <= limit[-1] for item in rows if item[key] is not None):
            raise ValueError(f"Figure axis does not fit {key}")
    dollar_top = numeric_limits([r["average_annual_premium_usd"] for r in rows if r["average_annual_premium_usd"] is not None])[-1]
    image = Image.new("RGB", (2530, 1810), "white")
    draw = ImageDraw.Draw(image)
    draw.text((82, 54), "Residential insurance changes by ZIP code", font=headline_font(), fill=INK)
    draw.text((86, 150), "Berkeley area   |   2020–2026", font=font(37), fill=GRAY)
    draw.line((82, 219, 2448, 219), fill="#C8D5D6", width=2)
    legend = (
        (94, DECLINE, "Voluntary policy decline rate"),
        (654, PREMIUM, "Average premium growth"),
        (1190, FAIR, "FAIR Plan change (policies)"),
        (1740, DOLLARS, "Average annual premium"),
    )
    for x, color, label in legend:
        draw.line((x, 269, x + 46, 269), fill=color, width=6)
        draw.ellipse((x + 18, 263, x + 30, 275), fill=color)
        draw.text((x + 60, 269), label, anchor="lm", font=font(28), fill=INK)
    draw.text((1265, 314), "ZIP code tabulation areas", anchor="mm", fill=GRAY, font=font(25, True))
    anchors = draw_map(image, zones)
    for code, (x, y) in CARDS.items():
        _, py, start_x = anchors[code]
        is_west = x < MAP_BOX[0]
        end_x = x + CARD_WIDTH if is_west else x
        end_y = y + 186
        elbow_x = MAP_BOX[0] + 35 if is_west else MAP_BOX[2] - 35
        points = ((start_x, py), (elbow_x, end_y), (end_x, end_y))
        draw.line(points, fill="white", width=9, joint="curve")
        draw.line(points, fill="#71878C", width=3, joint="curve")
        draw.ellipse((start_x - 5, py - 5, start_x + 5, py + 5), fill="#52727B")
    for code, (px, py, _) in anchors.items():
        draw.text((px, py), code, anchor="mm", font=font(32, True), fill=INK,
                  stroke_width=4, stroke_fill="#D6E6E8")
        draw_card(draw, code, [r for r in rows if r["zip"] == code], dollar_top)

    draw.line((82, 1678, 2448, 1678), fill="#C8D5D6", width=2)
    draw.text((84, 1700), "Upper plots show year-over-year changes. Voluntary policies are new + renewed. FAIR Plan uses September 30 in-force counts.",
              fill=GRAY, font=font(24))
    draw.text((84, 1731), "Positive decline rates indicate fewer voluntary policies. The 2020 comparison crosses a reporting break. Lower plots show USD per policy-year.",
              fill=GRAY, font=font(24))
    draw.text((84, 1762), "Sources: California Department of Insurance, California FAIR Plan, and project ZIP code tabulation area boundaries.",
              fill=GRAY, font=font(24))
    image.save(output, dpi=(300, 300))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "output" / "zip_map")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rows = insurance_rows()
    with (ROOT / "inputs" / "zip_zcta_boundaries.geojson").open(encoding="utf-8") as stream:
        zones = json.load(stream)
    render(rows, zones, args.output / "insurance_zip_map.png")
    with (args.output / "insurance_zip_map.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
