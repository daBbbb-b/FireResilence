"""Build comparable ZIP-level insurance time series from the checked-in inputs."""

import argparse
import csv
import math
import os
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
ZIPS = ("94709", "94707", "94708", "94720", "94705", "94703")
YEARS = tuple(range(2015, 2027))
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
LOSS_COLUMNS = [
    f"{category} Cov{coverage} {peril} Losses"
    for category in ("NonCat", "Cat")
    for coverage in ("A", "C")
    for peril in ("Fire", "Smoke")
]
INK, MUTED, GRID = "#18283A", "#506479", "#DDE6EC"


def read_csv(name):
    with (ROOT / "inputs" / name).open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def sb824_metrics(exposure, premium, covered, loss):
    return {
        "sb824_earned_exposure": exposure,
        "sb824_earned_premium_usd": premium,
        "sb824_coverage_a_weighted_usd": covered,
        "sb824_fire_smoke_loss_total_usd": loss,
        "premium_per_1000_usd": 1000 * premium / covered if covered and premium is not None else None,
        "fire_smoke_loss_per_policy_year_usd": loss / exposure,
    }


def sb824_by_year(path, zip_codes=ZIPS):
    """Read cached CDI pivot rows. Use the All Companies totals for HO only."""
    totals = defaultdict(lambda: [0.0, 0.0, 0.0, 0.0, True])
    with ZipFile(path) as workbook:
        definition = ET.fromstring(workbook.read("xl/pivotCache/pivotCacheDefinition1.xml"))
        fields = {}
        for index, node in enumerate(definition.iter(NS + "cacheField")):
            items = node.find(NS + "sharedItems")
            shared = [element.get("v") for element in items] if items is not None else []
            fields[node.get("name").strip()] = (index, shared)
        required = {"Source", "Policy Type", "ZIP Code", "Calendar Year",
                    "Earned Prem", "Earned Exp", "Avg Cov A", *LOSS_COLUMNS}
        if missing := required - fields.keys():
            raise ValueError(f"Unexpected SB 824 workbook. Missing fields: {sorted(missing)}")

        with workbook.open("xl/pivotCache/pivotCacheRecords1.xml") as stream:
            events = ET.iterparse(stream, events=("start", "end"))
            _, root = next(events)
            for event, record in events:
                if event != "end" or record.tag != NS + "r":
                    continue

                def value(name):
                    index, shared = fields[name]
                    cell = record[index]
                    raw = cell.get("v")
                    return shared[int(raw)] if cell.tag == NS + "x" else raw

                if value("Policy Type") == "HO" and value("Source") == "All Companies":
                    zip_code = value("ZIP Code")
                    if zip_code in zip_codes:
                        year = int(float(value("Calendar Year")))
                        if 0 <= year < 100:
                            year += 2000
                        exposure = float(value("Earned Exp") or 0)
                        premium = value("Earned Prem")
                        coverage = value("Avg Cov A")
                        losses = [value(name) for name in LOSS_COLUMNS]
                        if exposure > 0:
                            row = totals[zip_code, year]
                            row[0] += float(premium or 0)
                            row[1] += exposure
                            row[2] += float(coverage or 0) * exposure
                            row[3] += sum(float(loss or 0) for loss in losses)
                            row[4] &= premium is not None and coverage is not None
                root.remove(record)

    if not totals:
        raise ValueError("No positive earned exposures for the requested ZIPs in the SB 824 workbook.")
    return {
        key: sb824_metrics(exposure, premium if complete else None, covered if complete else None, loss)
        for key, (premium, exposure, covered, loss, complete) in totals.items()
    }


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def build_rows(annual, zip_codes=ZIPS):
    voluntary = {}
    for filename in ("voluntary_market_2015_2021.csv", "voluntary_market_counts.csv"):
        voluntary.update({(r["zip"], int(r["year"])): r for r in read_csv(filename)})
    fair = {
        (r["zip"], int(r["as_of"][:4])): int(r["residential_policies"])
        for r in read_csv("fair_plan_counts.csv") if r["as_of"].endswith("-09-30")
    }
    rows = []
    for zip_code in zip_codes:
        for year in YEARS:
            row = {"zip": zip_code, "year": year}
            if counts := voluntary.get((zip_code, year)):
                new, renewed, nonrenewed = (int(counts[k]) for k in ("new", "renewed", "nonrenewed"))
                market_total = new + renewed
                row.update(
                    market_new=new, market_renewed=renewed, market_nonrenewed=nonrenewed,
                    market_new_plus_renewed=market_total,
                    new_rate=ratio(new, market_total),
                    nonrenewal_rate=ratio(nonrenewed, renewed + nonrenewed),
                )
            current = fair.get((zip_code, year))
            prior = fair.get((zip_code, year - 1))
            if current is not None:
                row["fair_plan_policies_sep30"] = current
            if current is not None and prior is not None:
                change = current - prior
                row["fair_plan_change"] = change
                row["fair_plan_growth_bounded"] = ratio(change, max(current, prior))
                row["fair_plan_growth_yoy_unbounded"] = ratio(change, prior)
            row.update(annual.get((zip_code, year), {}))
            rows.append(row)
    return rows


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    for name in ("sb824_earned_exposure", "premium_per_1000_usd",
                 "fire_smoke_loss_per_policy_year_usd"):
        if name not in fields:
            fields.append(name)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def font(size, bold=False):
    windows = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
    candidates = [
        windows / ("arialbd.ttf" if bold else "arial.ttf"),
        "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf",
    ]
    for candidate in candidates:
        try:
            return ImageFont.truetype(str(candidate), size)
        except OSError:
            continue
    return ImageFont.load_default(size=size)


def numeric_limits(values):
    low, high = min([0, *values]), max([0, *values])
    if high == low:
        return (0, 1)
    span = high - low
    magnitude = 10 ** math.floor(math.log10(max(span / 4, 0.01)))
    step = next(magnitude * option for option in (1, 2, 2.5, 5, 10)
                if magnitude * option >= span / 4)
    return tuple(index * step for index in range(math.floor(low / step), math.ceil(high / step) + 1))


def draw_panel(draw, top, rows, key, label, detail, color, ticks, dollars, years=YEARS, x_bounds=(156, 1128)):
    left, right = x_bounds
    y_top, y_bottom = top + 62, top + 165
    draw.text((52, top), label, fill=INK, font=font(25, True))
    draw.text((52, top + 32), detail, fill=MUTED, font=font(17))

    def x(year):
        return round(left + 12 + (right - left - 24) * (year - years[0]) / (years[-1] - years[0]))

    def y(value):
        return round(y_bottom - (y_bottom - y_top) * (value - ticks[0]) / (ticks[-1] - ticks[0]))

    policy_count = key.startswith("market_") or key == "fair_plan_policies_sep30"
    for tick in ticks:
        row_y = y(tick)
        if policy_count:
            tick_label = f"{tick:,.0f}"
        else:
            tick_label = f"${tick:,.2f}".rstrip("0").rstrip(".") if dollars else f"{tick:.2f}".rstrip("0").rstrip(".")
        draw.line((left, row_y, right, row_y), fill=GRID, width=2)
        draw.text((left - 13, row_y), tick_label, anchor="rm", fill=MUTED, font=font(16))
    for year in years:
        draw.text((x(year), y_bottom + 12), str(year), anchor="mt", fill=MUTED, font=font(16))

    values = [(row["year"], row[key]) for row in rows if row.get(key) is not None]
    voluntary_market = key.startswith("market_") or key in ("new_rate", "nonrenewal_rate")
    if voluntary_market:
        boundary = (x(2019) + x(2020)) // 2
        for mark_y in range(y_top, y_bottom, 10):
            draw.line((boundary, mark_y, boundary, min(y_bottom, mark_y + 5)), fill="#72879A", width=2)
    for (prev_year, prev), (year, value) in zip(values, values[1:]):
        if year == prev_year + 1 and not (voluntary_market and year == 2020):
            draw.line((x(prev_year), y(prev), x(year), y(value)), fill=color, width=4)
    for year, value in values:
        point_x, point_y = x(year), y(value)
        draw.ellipse((point_x - 5, point_y - 5, point_x + 5, point_y + 5), fill=color)
        if policy_count:
            point_label = f"{value:,}"
        elif dollars:
            point_label = f"${value:,.2f}" if key == "premium_per_1000_usd" else f"${value:,.0f}"
        else:
            point_label = f"{value:.3f}"
        draw.text((point_x, point_y - 9), point_label, anchor="mb", fill=INK,
                  font=font(16, True), stroke_width=2, stroke_fill="#FFFFFF")
    if not values:
        draw.text(((left + right) // 2, (y_top + y_bottom) // 2), "No comparable observations",
                  fill=MUTED, anchor="mm", font=font(17))


def plot_all(directory, rows, mode="rates"):
    money_keys = ("premium_per_1000_usd", "fire_smoke_loss_per_policy_year_usd")
    market_key = "market_new_plus_renewed" if mode == "market_totals" else "market_new"
    fair_key = "fair_plan_policies_sep30"
    count_keys = (market_key, "market_nonrenewed", fair_key)
    bounds = {
        key: numeric_limits([row[key] for row in rows if row.get(key) is not None])
        for key in (*money_keys, *count_keys)
    }
    positive_rates = (0, 0.25, 0.5, 0.75, 1)
    panels = [
        ("new_rate", "01  Voluntary market | new policy rate", "New / (new + renewed)", "#006D77", positive_rates),
        ("nonrenewal_rate", "02  Voluntary market | non-renewal rate",
         "Non-renewed / (renewed + non-renewed)", "#9B4927", positive_rates),
        (money_keys[0], "03  Homeowners premium per $1,000 of Coverage A",
         "USD per $1,000 of dwelling coverage", "#27588C", bounds[money_keys[0]]),
        (money_keys[1], "04  Reported fire and smoke losses",
         "USD per earned homeowners policy-year", "#A43F47", bounds[money_keys[1]]),
        ("fair_plan_growth_bounded", "05  FAIR Plan | annual policy growth",
         "Sep-to-Sep change / larger of current and prior policy counts", "#625496", (-1, -0.5, 0, 0.5, 1)),
    ]
    if mode != "rates":
        panels[0] = (count_keys[0], "01  Voluntary market | new policies",
                     "Policies written during the calendar year", "#006D77", bounds[count_keys[0]])
        panels[1] = (count_keys[1], "02  Voluntary market | non-renewed policies",
                     "Policies reported as non-renewed during the calendar year", "#9B4927", bounds[count_keys[1]])
        panels[4] = (count_keys[2], "05  FAIR Plan | residential policies in force",
                     "Number of active residential policies on September 30", "#625496", bounds[count_keys[2]])
    if mode == "market_totals":
        market_comparison_ticks = numeric_limits(
            [row[key] for row in rows for key in (market_key, fair_key) if key in row]
        )
        panels[0] = (market_key, "01  Voluntary market | new and renewed policies",
                     "New policies plus renewals during the calendar year", "#006D77", market_comparison_ticks)
        panels[4] = (*panels[4][:-1], market_comparison_ticks)

    subtitle, prefix = {
        "rates": ("Residential insurance trends", "insurance"),
        "counts": ("Residential insurance trends | policy counts", "insurance_counts"),
        "market_totals": ("Residential insurance trends | voluntary market and FAIR Plan", "insurance_market_totals"),
    }[mode]
    for zip_code in ZIPS:
        subset = [row for row in rows if row["zip"] == zip_code]
        image = Image.new("RGB", (1180, 1305), "#FFFFFF")
        draw = ImageDraw.Draw(image)
        draw.rectangle((0, 0, 1180, 8), fill="#006D77")
        draw.text((52, 33), f"ZIP {zip_code}", fill=INK, font=font(50, True))
        draw.text((54, 91), subtitle, fill=MUTED, font=font(24))
        scale_note = ("Panels 01 and 05 share the same scale across all ZIP codes."
                      if mode == "market_totals" else "Identical axes for each metric across the six ZIP codes.")
        draw.text((54, 124), scale_note, fill=MUTED, font=font(17))
        for index, panel in enumerate(panels):
            draw_panel(draw, 174 + 208 * index, subset, *panel, dollars=panel[0] in money_keys)
        caption = "Sources: CDI Residential Policy Counts, CDI SB 824, and California FAIR Plan."
        draw.text((54, 1212), caption, fill=MUTED, font=font(16))
        draw.text((54, 1237), "Dashed marker: CDI changed its policy-count reporting in 2020.",
                  fill=MUTED, font=font(16))
        if zip_code == "94720":
            draw.text((54, 1263), "Small counts: only 1-4 voluntary policies per year and 0-1 FAIR Plan policies.",
                      fill=INK, font=font(16, True))
        image.save(directory / f"{prefix}_{zip_code}.png", dpi=(150, 150))


def annual_changes(rows, include_average=False, policy_growth=False):
    by_year = {(row["zip"], row["year"]): row for row in rows}
    selected = []
    for row in rows:
        year = row["year"]
        if year < 2020:
            continue
        prior = by_year.get((row["zip"], year - 1), {})
        market = row.get("market_new_plus_renewed")
        prior_market = prior.get("market_new_plus_renewed")
        premium = row.get("premium_per_1000_usd")
        prior_premium = prior.get("premium_per_1000_usd")
        # The 2020 regular-market count comes from a different CDI release than 2019.
        market_change = market - prior_market if year > 2020 and market is not None and prior_market is not None else None
        premium_growth = premium / prior_premium - 1 if premium is not None and prior_premium else None
        result = {
            "zip": row["zip"],
            "year": year,
            "market_new_plus_renewed": market,
            "market_new_plus_renewed_change": market_change,
            "fair_plan_policies_sep30": row.get("fair_plan_policies_sep30"),
            "fair_plan_change": row.get("fair_plan_change"),
        }
        if policy_growth:
            result["market_new_plus_renewed_growth_yoy"] = (
                ratio(market_change, prior_market) if market_change is not None else None
            )
        else:
            result.update(premium_per_1000_usd=premium, premium_per_1000_growth_yoy=premium_growth)
        if include_average:
            earned_premium = row.get("sb824_earned_premium_usd")
            exposure = row.get("sb824_earned_exposure")
            result.update(
                sb824_earned_premium_usd=earned_premium,
                sb824_earned_exposure=exposure,
                average_annual_premium_usd=ratio(earned_premium, exposure) if earned_premium is not None else None,
            )
        selected.append(result)
    return selected


def plot_changes(directory, rows, include_average=False, policy_growth=False):
    growth_key, growth_label, right_title = (
        ("market_new_plus_renewed_growth_yoy", "Voluntary policies: YoY growth", "Voluntary policy growth")
        if policy_growth else
        ("premium_per_1000_growth_yoy", "Premium per $1,000: YoY growth", "Premium growth")
    )
    growth_color = "#A54624"
    series = (
        ("market_new_plus_renewed_change", "Voluntary market: new + renewed", "#006D77"),
        ("fair_plan_change", "FAIR Plan: policies in force", "#625496"),
        (growth_key, growth_label, growth_color),
    )
    count_keys = (series[0][0], series[1][0])
    count_max = max(abs(row[key]) for row in rows for key in count_keys if row[key] is not None)
    growth_max = max((abs(row[growth_key]) for row in rows if row[growth_key] is not None), default=0)
    count_ceiling = numeric_limits([-count_max, count_max])[-1]
    growth_ceiling = numeric_limits([-growth_max, growth_max])[-1]
    average_key = "average_annual_premium_usd"
    average_ticks = numeric_limits([row[average_key] for row in rows if row.get(average_key) is not None])
    left, right, top, bottom = 119, 1035, 214, 522
    footer_offset = 240 if include_average else 0

    def x(year):
        return round(left + 16 + (right - left - 32) * (year - 2020) / 6)

    def y(fraction):
        return round((top + bottom) / 2 - (bottom - top) / 2 * fraction)

    for zip_code in ZIPS:
        subset = [row for row in rows if row["zip"] == zip_code]
        image = Image.new("RGB", (1180, 704 + footer_offset), "#FFFFFF")
        draw = ImageDraw.Draw(image)
        draw.rectangle((0, 0, 1180, 8), fill="#006D77")
        draw.text((50, 29), f"ZIP {zip_code}  |  Annual insurance changes", fill=INK, font=font(38, True))
        draw.text((51, 90), "Change from the previous year  |  2020–2026", fill=MUTED, font=font(22))
        for (key, label, color), legend_x in zip(series, (55, 420, 774)):
            draw.line((legend_x, 151, legend_x + 26, 151), fill=color, width=5)
            draw.text((legend_x + 34, 151), label, anchor="lm", fill=INK, font=font(18))

        draw.text((left, 181), "Policy count change", fill=INK, font=font(19, True))
        draw.text((right, 181), right_title, anchor="ra", fill=growth_color, font=font(19, True))
        for fraction in (-1, -0.5, 0, 0.5, 1):
            row_y = y(fraction)
            draw.line((left, row_y, right, row_y), fill="#8598A8" if not fraction else GRID, width=2)
            draw.text((left - 13, row_y), f"{count_ceiling * fraction:,.0f}",
                      anchor="rm", fill=MUTED, font=font(17))
            draw.text((right + 13, row_y), f"{growth_ceiling * fraction:.1%}",
                      anchor="lm", fill=growth_color, font=font(17))
        for year in range(2020, 2027):
            draw.text((x(year), bottom + 12), str(year), anchor="mt", fill=MUTED, font=font(17))

        points = {}
        for key, _, color in series:
            ceiling = growth_ceiling if key == growth_key else count_ceiling
            observed = [(row["year"], y(row[key] / ceiling)) for row in subset if row[key] is not None]
            points[key] = observed
            for (prior_year, prior_y), (year, current_y) in zip(observed, observed[1:]):
                if year == prior_year + 1:
                    draw.line((x(prior_year), prior_y, x(year), current_y), fill=color, width=4)
        for key, _, color in series:
            for year, point_y in points[key]:
                point_x = x(year)
                if key == growth_key:
                    draw.polygon(((point_x, point_y - 6), (point_x + 6, point_y),
                                  (point_x, point_y + 6), (point_x - 6, point_y)), fill=color)
                elif key == count_keys[1]:
                    draw.ellipse((point_x - 7, point_y - 7, point_x + 7, point_y + 7), outline=color, width=3)
                else:
                    draw.ellipse((point_x - 4, point_y - 4, point_x + 4, point_y + 4), fill=color)

        if include_average:
            draw_panel(
                draw, 581, subset, average_key, "Average annual homeowners premium",
                "SB 824 earned premium in USD per earned policy-year | 2020–2023",
                "#27588C", average_ticks, dollars=True, years=range(2020, 2027), x_bounds=(left + 4, right - 4),
            )
        draw.text((51, 578 + footer_offset), "Voluntary counts use calendar years. FAIR Plan counts use September 30 snapshots.",
                  fill=MUTED, font=font(17))
        draw.text((51, 605 + footer_offset), "2020 voluntary change is omitted at the CDI reporting break. FAIR Plan has a 2020 baseline.",
                  fill=MUTED, font=font(17))
        draw.text((51, 632 + footer_offset), "Sources: CDI Residential Policy Counts, CDI SB 824, and California FAIR Plan.",
                  fill=MUTED, font=font(17))
        if zip_code == "94720":
            draw.text((51, 659 + footer_offset), "Very small counts. SB 824 reports one earned homeowners policy-year in each year.",
                      fill=MUTED, font=font(17))
        if policy_growth:
            prefix = "insurance_policy_growth"
        else:
            prefix = "insurance_average_premium" if include_average else "insurance_annual_changes"
        image.save(directory / f"{prefix}_{zip_code}.png", dpi=(150, 150))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sb824", type=Path, help="Official CDI SB 824 Excel workbook for annual dollar series")
    parser.add_argument("--output", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--counts", dest="mode", action="store_const", const="counts",
                       help="Plot counts for panels 01, 02 and 05")
    modes.add_argument("--market-totals", dest="mode", action="store_const", const="market_totals",
                       help="Compare voluntary new plus renewed policies and FAIR Plan policy counts")
    modes.add_argument("--annual-changes", dest="mode", action="store_const", const="annual_changes",
                       help="Overlay policy count changes and premium growth")
    modes.add_argument("--average-premium", dest="mode", action="store_const", const="average_premium",
                       help="Add the average annual homeowners premium below the annual changes")
    modes.add_argument("--policy-growth", dest="mode", action="store_const", const="policy_growth",
                       help="Use voluntary policy growth on the right axis and show the average premium below")
    parser.set_defaults(mode="rates")
    args = parser.parse_args()
    if args.sb824:
        annual = sb824_by_year(args.sb824)
    else:
        annual = {}
        for row in read_csv("sb824_homeowners_zip_year.csv"):
            keys = ("earned_exposure", "earned_premium_usd", "coverage_a_weighted_usd", "fire_smoke_loss_total_usd")
            values = [float(row[key]) if row[key] else None for key in keys]
            annual[row["zip"], int(row["year"])] = sb824_metrics(*values)
    rows = build_rows(annual)
    default_output = ROOT / "output"
    if args.mode != "rates":
        default_output /= args.mode
    output = args.output or default_output
    output.mkdir(parents=True, exist_ok=True)
    if args.mode in ("annual_changes", "average_premium", "policy_growth"):
        include_average = args.mode != "annual_changes"
        policy_growth = args.mode == "policy_growth"
        changes = annual_changes(rows, include_average=include_average, policy_growth=policy_growth)
        filename = f"insurance_{args.mode}.csv"
        with (output / filename).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(changes[0]))
            writer.writeheader()
            writer.writerows(changes)
        plot_changes(output, changes, include_average=include_average, policy_growth=policy_growth)
        return
    if args.mode != "counts":
        write_csv(output / "insurance_timeseries.csv", rows)
    plot_all(output, rows, mode=args.mode)


if __name__ == "__main__":
    main()
