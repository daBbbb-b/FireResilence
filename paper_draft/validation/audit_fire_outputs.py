"""Dependency-free audit of the *stored* paper-draft fire and road output tables.

This is not a rerun of ELMFIRE and does not prove observed fire-rate fidelity
or a single contiguous burn perimeter. See README.md in this directory.

Usage (from anywhere):
    python3 paper_draft/validation/audit_fire_outputs.py
    python3 paper_draft/validation/audit_fire_outputs.py --out /tmp/fire-audit.json
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
METRICS = ("safety", "connectivity", "reliability", "efficiency")
SNAPSHOT_TIMES = list(range(0, 121, 10))
UNDEFINED_EFFICIENCY_SQUARE = "G1500_379_2782"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def trapezoid_13(values: list[float]) -> float:
    """Normalized trapezoid AUC for 13 equally spaced time observations."""
    if len(values) != len(SNAPSHOT_TIMES):
        raise ValueError("expected 13 snapshots")
    return (values[0] / 2 + sum(values[1:-1]) + values[-1] / 2) / 12


def check_tunnel_row(row: dict[str, str], tolerance: float = 1e-6) -> list[str]:
    """Check the arithmetic in one stored historic-perimeter comparison."""
    burned = int(row["burned_cells"])
    perimeter = int(row["perimeter_cells"])
    overlap = int(row["overlap_cells"])
    expected = {
        "burned_km2": burned * 0.0009,
        "recall": overlap / perimeter if perimeter else math.nan,
        "precision": overlap / burned if burned else math.nan,
        "iou": overlap / (burned + perimeter - overlap)
        if burned + perimeter - overlap else math.nan,
    }
    errors = []
    for field, target in expected.items():
        observed = float(row[field])
        if not (math.isnan(observed) and math.isnan(target)) and not math.isclose(
            observed, target, rel_tol=tolerance, abs_tol=tolerance
        ):
            errors.append(f"{field}: {observed} != {target}")
    return errors


def audit(results: Path, facts_file: Path) -> dict:
    failures: list[str] = []
    notes: list[str] = []

    def require(condition: bool, message: str) -> None:
        if not condition:
            failures.append(message)

    facts = {row["key"]: row["value"] for row in read_csv(facts_file)}
    snapshots = sorted((results / "snapshots").glob("G1500_*.csv"))
    draws = read_csv(results / "snapshots" / "ignition_draws.csv")
    summary = read_csv(results / "reference120_fires.csv")
    summary_by_key = {
        (r["grid_id"], int(r["ignition_rank"]), r["wind"]): r for r in summary
    }
    require(len(summary) == len(summary_by_key), "duplicate keys in reference120_fires.csv")

    sample_keys: set[tuple[str, int, str]] = set()
    snapshot_rows = 0
    auc_mismatches: list[str] = []
    endpoint_mismatches: list[str] = []
    increasing: list[str] = []
    nonfinite: set[tuple[str, int, str, str]] = set()

    for path in snapshots:
        grid = path.stem
        groups: dict[tuple[str, int, str], list[dict[str, str]]] = defaultdict(list)
        for r in read_csv(path):
            snapshot_rows += 1
            key = (r["grid_id"], int(r["ignition_rank"]), r["wind"])
            require(r["grid_id"] == grid, f"{path.name}: embedded square name mismatch")
            groups[key].append(r)
        require(len(groups) == 64, f"{grid}: expected 64 fire samples, got {len(groups)}")
        for key, rows in groups.items():
            sample_keys.add(key)
            rows.sort(key=lambda r: int(r["minute"]))
            times = [int(r["minute"]) for r in rows]
            require(times == SNAPSHOT_TIMES, f"{key}: invalid/duplicate/missing snapshot times")
            target = summary_by_key.get(key)
            if target is None:
                failures.append(f"{key}: missing from reference120_fires.csv")
                continue
            require(
                all(r["source_ignition_rank"] == target["source_ignition_rank"] for r in rows),
                f"{key}: source ignition does not match summary",
            )
            for field in METRICS:
                values = [float(r[field]) for r in rows]
                if any(not math.isfinite(v) for v in values):
                    nonfinite.add((*key, field))
                    require(
                        grid == UNDEFINED_EFFICIENCY_SQUARE and field == "efficiency"
                        and all(math.isnan(v) for v in values)
                        and (target[field] == "" or math.isnan(float(target[field]))),
                        f"{key}: unexpected nonfinite {field}",
                    )
                    continue
                if any(not (0.0 <= v <= 1.0 + 1e-8) for v in values):
                    failures.append(f"{key}: {field} outside [0,1]")
                if any(b > a + 1e-8 for a, b in zip(values, values[1:])):
                    increasing.append(f"{key}: {field} increased")
                computed = trapezoid_13(values)
                if not math.isclose(computed, float(target[field]), abs_tol=5e-6):
                    auc_mismatches.append(f"{key}: {field}")
            for field in (
                "origin_count", "n_closed", "n_unsafe", "pop_total", "pop_closed", "pop_unsafe"
            ):
                value = float(rows[-1][field])
                expected = float(target[field])
                if not math.isclose(value, expected, rel_tol=1e-6, abs_tol=1e-4):
                    endpoint_mismatches.append(f"{key}: {field}")

    unique_draws = len({(r["grid_id"], int(r["source_ignition_rank"])) for r in draws})
    resampled = sum(r["resampled"].lower() == "true" for r in draws)
    require(len(snapshots) == 111, f"expected 111 squares, got {len(snapshots)}")
    require(len(draws) == len(snapshots) * 32, "each square must have 32 ignition draws")
    require(len(sample_keys) == len(snapshots) * 64, "expected 64 unique samples/square")
    require(sample_keys == set(summary_by_key), "snapshot sample keys differ from 120-min summary")
    require(len(draws) - unique_draws == resampled, "resampled flags do not match source reuse")
    require(not auc_mismatches, f"{len(auc_mismatches)} AUC mismatches: {auc_mismatches[:3]}")
    require(not endpoint_mismatches, f"{len(endpoint_mismatches)} endpoint mismatches")
    require(not increasing, f"{len(increasing)} fire indicator increases: {increasing[:3]}")
    require(
        len(nonfinite) == 64, f"expected 64 documented undefined Efficiency samples, got {len(nonfinite)}"
    )

    fires_total = len(sample_keys)
    distinct_fires = unique_draws * 2
    reused_fires = fires_total - distinct_fires
    observed = {
        "n_squares": len(snapshots),
        "snapshot_rows": snapshot_rows,
        "fire_samples_total": fires_total,
        "distinct_fires_simulated": distinct_fires,
        "fire_samples_reused": reused_fires,
    }
    for key, actual in observed.items():
        require(int(facts[key]) == actual, f"RESULTS_FACTS.csv {key} mismatch: {facts[key]} vs {actual}")

    spill = read_csv(results / "spill120_pairs.csv")
    cross = [r for r in spill if r["grid_id"] != r["unit"]]
    cross_fires = {r["fire"] for r in cross}
    require(len(cross) > 0, "no cross-square fire contact rows")
    require(
        len({(r["fire"], r["grid_id"], int(r["horizon"])) for r in spill}) == len(spill),
        "duplicate spill120 fire-square-horizon entries",
    )
    notes.append(
        "Cross-square pairs evidence fire exposure outside an ignition's square, "
        "not a spatial connectivity proof for a single fire perimeter."
    )
    # Different analysis horizons must not be silently conflated. Safety and
    # pop_unsafe use future closures through the selected horizon, whereas
    # connectivity, reliability, efficiency and observed closed nodes at t=120
    # should be unchanged between the 120- and 240-minute evaluations.
    extended = read_csv(results / "ref240_fires.csv")
    by_horizon: dict[tuple[str, int, str], dict[int, dict]] = defaultdict(dict)
    for r in extended:
        key = (r["grid_id"], int(r["ignition_rank"]), r["wind"])
        h = int(r["horizon"])
        require(h not in by_horizon[key], f"{key}: repeated horizon {h}")
        by_horizon[key][h] = r
    require(set(by_horizon) == set(summary_by_key), "ref240 sample keys mismatch")
    safety_horizon_changes = 0
    future_road_effects = 0
    for key, variants in by_horizon.items():
        require(set(variants) == {120, 180, 240}, f"{key}: missing 120/180/240 horizon")
        if 120 not in variants:
            continue
        earlier, longer = summary_by_key[key], variants[120]
        for field in ("connectivity", "reliability", "efficiency", "n_closed", "pop_closed"):
            a, b = earlier[field], longer[field]
            if a == "" and b == "":
                continue
            require(
                math.isclose(float(a), float(b), rel_tol=1e-6, abs_tol=1e-6),
                f"{key}: inconsistent {field} at t=120 across horizons",
            )
        if not math.isclose(float(earlier["safety"]), float(longer["safety"]), abs_tol=1e-6):
            safety_horizon_changes += 1
            require(
                float(longer["safety"]) <= float(earlier["safety"]) + 1e-8,
                f"{key}: longer lookahead improved Safety unexpectedly",
            )
        if float(longer["pop_unsafe"]) > float(earlier["pop_unsafe"]) + 1e-6:
            future_road_effects += 1
        for field in METRICS:
            values = [float(variants[h][field] or "nan") for h in (120, 180, 240)]
            if all(math.isfinite(v) for v in values):
                require(
                    all(b <= a + 1e-8 for a, b in zip(values, values[1:])),
                    f"{key}: {field} normalized AUC increased with horizon",
                )
    notes.append(
        "Safety at t<=120 depends on whether closures after t=120 are considered; "
        "this follows the closure(horizon) cap in extended_egress.py. "
        "It is not evidence by itself that 120- and 240-minutes fire rasters differ."
    )
    tunnel = read_csv(results / "tunnel_benchmark.csv")
    benchmark_failures = []
    benchmark_groups = defaultdict(list)
    for row in tunnel:
        benchmark_groups[(row["inputs"], row["case"])].append(row)
        benchmark_failures.extend(check_tunnel_row(row))
    for key, group in benchmark_groups.items():
        group.sort(key=lambda r: int(r["minute"]))
        if [int(r["minute"]) for r in group] != [60, 120, 240, 480]:
            benchmark_failures.append(f"{key}: benchmark horizons incomplete")
        if any(int(b["burned_cells"]) < int(a["burned_cells"])
               for a, b in zip(group, group[1:])):
            benchmark_failures.append(f"{key}: burned area decreased")
    require(not benchmark_failures, f"{len(benchmark_failures)} benchmark errors: {benchmark_failures[:3]}")

    report = {
        "scope": "stored CSVs only; no ELMFIRE execution, input rasters, or physical calibration",
        "status": "PASS" if not failures else "FAIL",
        "source": "paper_draft/urban_results",
        "counts": {
            **observed,
            "ignition_draws": len(draws),
            "reused_ignition_draws": resampled,
            "undefined_efficiency_sample_groups": len(nonfinite),
            "auc_mismatches": len(auc_mismatches),
            "endpoint_mismatches": len(endpoint_mismatches),
            "metric_increases": len(increasing),
            "spill120_pairs": len(spill),
            "spill120_cross_square_pairs": len(cross),
            "spill120_cross_square_fires": len(cross_fires),
            "extended_240_rows": len(extended),
            "safety_changed_at_120_with_240_horizon": safety_horizon_changes,
            "increased_unsafe_population_at_120_with_240_horizon": future_road_effects,
            "tunnel_benchmark_rows": len(tunnel),
            "tunnel_benchmark_groups": len(benchmark_groups),
        },
        "unverified": [
            "ELMFIRE binary, patched source and original wind/fuel/building input files",
            "fire arrival raster temporal/geospatial continuity and raster georeferencing",
            "historical first-hour spread-speed and perimeter predictive validity",
            "modelled 60-m road closure rule and traffic congestion",
        ],
        "notes": notes,
        "failures": failures[:30],
        "failure_count": len(failures),
    }
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=REPO / "paper_draft/urban_results")
    parser.add_argument("--facts", type=Path, default=REPO / "paper_draft/RESULTS_FACTS.csv")
    parser.add_argument("--out", type=Path, help="write JSON report, creating parent directories")
    args = parser.parse_args()
    report = audit(args.results, args.facts)
    result = json.dumps(report, indent=2, ensure_ascii=False) + "\n"
    print(result, end="")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(result, encoding="utf-8")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
