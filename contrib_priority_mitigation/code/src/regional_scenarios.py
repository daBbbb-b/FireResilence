"""Reproducible, prospectively stratified regional ignition sampling (METHOD-006)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import shapely

from src.fire_arrival import CELL_M, CRS_EPSG, traversable_fuel_mask


RNG_ENTROPY = 20261029
MAX_SEEDS_PER_CITY = 256
CITY_NAMES = ("Berkeley", "Oakland")


def build_ignition_manifest(
    elevation_m: np.ndarray,
    fuel_code: np.ndarray,
    within_buffer: np.ndarray,
    berkeley_polygon,
    oakland_polygon,
    *,
    first_x_center_m: float,
    first_y_center_m: float,
    cell_size_m: float = CELL_M,
    crs_epsg: int = CRS_EPSG,
    entropy: int = RNG_ENTROPY,
    max_seeds_per_city: int = MAX_SEEDS_PER_CITY,
) -> dict:
    """Freeze sorted eligible row-major cells and nested city-stratified draws.

    A candidate must be a finite-elevation, traversable LF2024 cell centre
    strictly inside the municipal union buffered by 1 km. Its city stratum is
    the nearest municipal polygon; exact distance ties go to Berkeley. The
    256-per-city permutations are generated once from the four predeclared
    SeedSequence child streams, with two reserved for later resampling and
    auxiliary analyses.
    """
    elevation = np.asarray(elevation_m, dtype=np.float64)
    fuel = np.asarray(fuel_code)
    inside = np.asarray(within_buffer, dtype=bool)
    if elevation.ndim != 2 or elevation.shape != fuel.shape or fuel.shape != inside.shape:
        raise ValueError("Elevation, fuel and routing-buffer arrays must share one 2D grid")
    if not np.issubdtype(fuel.dtype, np.integer):
        raise ValueError("FBFM40 fuel codes must be integer categories")
    if inside.any() and not np.isfinite(elevation[inside]).all():
        raise ValueError("Every in-buffer DEM cell must have finite elevation")
    if (not math.isfinite(first_x_center_m) or not math.isfinite(first_y_center_m)
            or not math.isfinite(cell_size_m) or cell_size_m != CELL_M
            or crs_epsg != CRS_EPSG):
        raise ValueError("Ignition pool requires the fixed 30-m EPSG:26910 grid")
    if (berkeley_polygon is None or oakland_polygon is None
            or berkeley_polygon.is_empty or oakland_polygon.is_empty
            or not berkeley_polygon.is_valid or not oakland_polygon.is_valid):
        raise ValueError("Both municipal polygons must be valid and nonempty")
    if not isinstance(entropy, int) or entropy < 0:
        raise ValueError("SeedSequence entropy must be a nonnegative integer")
    if not isinstance(max_seeds_per_city, int) or not 1 <= max_seeds_per_city <= 256:
        raise ValueError("max_seeds_per_city must be an integer in [1, 256]")

    burnable = traversable_fuel_mask(fuel, inside) & np.isfinite(elevation)
    flat = np.flatnonzero(burnable)
    rows, cols = np.divmod(flat, fuel.shape[1])
    x = first_x_center_m + cols.astype(np.float64) * CELL_M
    y = first_y_center_m - rows.astype(np.float64) * CELL_M
    city_union = shapely.union_all([berkeley_polygon, oakland_polygon])
    near_cities = shapely.contains_xy(city_union.buffer(1000.0), x, y)
    candidate_flat = flat[near_cities]
    candidate_points = shapely.points(x[near_cities], y[near_cities])
    berkeley_distance = shapely.distance(berkeley_polygon, candidate_points)
    oakland_distance = shapely.distance(oakland_polygon, candidate_points)
    assigned_berkeley = berkeley_distance <= oakland_distance
    candidates = {
        "Berkeley": np.sort(candidate_flat[assigned_berkeley]).astype(np.int64),
        "Oakland": np.sort(candidate_flat[~assigned_berkeley]).astype(np.int64),
    }
    counts = {city: int(len(values)) for city, values in candidates.items()}
    if any(counts[city] < max_seeds_per_city for city in CITY_NAMES):
        raise ValueError(
            f"Insufficient ignition candidates for nested panel: {counts}; "
            f"need at least {max_seeds_per_city} per city"
        )

    root = np.random.SeedSequence(entropy)
    children = root.spawn(4)
    sampled = {}
    for city, child in zip(CITY_NAMES, children[:2], strict=True):
        generator = np.random.Generator(np.random.PCG64(child))
        sampled[city] = generator.permutation(candidates[city])[:max_seeds_per_city]
    spawn_keys = [list(child.spawn_key) for child in children]

    def sample_records(city: str) -> list[dict]:
        records = []
        for rank, flat_index in enumerate(sampled[city].tolist(), start=1):
            row, col = divmod(int(flat_index), fuel.shape[1])
            records.append({
                "seed_rank": rank,
                "flat_cell_index": int(flat_index),
                "row": row,
                "col": col,
                "x_center_m": float(first_x_center_m + col * CELL_M),
                "y_center_m": float(first_y_center_m - row * CELL_M),
            })
        return records

    return {
        "schema_version": 1,
        "method": "METHOD-003/006 balanced conditional city-stratified ignition pool",
        "entropy": entropy,
        "bit_generator": "PCG64",
        "numpy_version": np.__version__,
        "seed_sequence_spawn_keys": spawn_keys,
        "child_stream_order": [
            "Berkeley cell permutation",
            "Oakland cell permutation",
            "paired-block resampling",
            "auxiliary analyses",
        ],
        "max_nested_seeds_per_city": max_seeds_per_city,
        "candidate_rule": (
            "Finite-elevation, traversable LF2024 FBFM40 cell centres strictly "
            "inside the Berkeley/Oakland municipal union buffered by 1000 m; "
            "assigned to nearest municipal polygon, exact ties to Berkeley."
        ),
        "candidate_counts": counts,
        "candidate_row_major_flat_indices": {
            city: values.tolist() for city, values in candidates.items()
        },
        "sampled_ignitions": {
            city: sample_records(city) for city in CITY_NAMES
        },
        "fire_scenario": {
            "reference_rate_m_min": 6.0,
            "wind_profiles": [
                {"name": "diablo", "downwind_bearing_grid_deg": 225.0, "wind_k": float(np.log(2.0))},
                {"name": "onshore", "downwind_bearing_grid_deg": 90.0, "wind_k": float(np.log(1.5))},
            ],
            "snapshot_minutes": list(range(0, 241, 15)),
        },
        "weights": {
            "city_strata": {"Berkeley": 0.5, "Oakland": 0.5},
            "wind_profiles_within_city": 0.5,
            "interpretation": "Balanced conditional design weights, not incident frequencies.",
        },
    }


def write_ignition_manifest(manifest: dict, path: Path) -> None:
    """Atomically write the complete candidate and nested-draw receipt."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    try:
        partial.write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def nested_sample(manifest: dict, seeds_per_city: int) -> tuple[dict, ...]:
    """Return deterministic city-major ignition records for a nested prefix."""
    if (not isinstance(seeds_per_city, int) or not 1 <= seeds_per_city
            or seeds_per_city > int(manifest["max_nested_seeds_per_city"])):
        raise ValueError("seeds_per_city exceeds the manifest nested sample size")
    result = []
    for city in CITY_NAMES:
        records = manifest["sampled_ignitions"][city]
        if len(records) < seeds_per_city:
            raise ValueError(f"Manifest lacks {seeds_per_city} {city} ignitions")
        for record in records[:seeds_per_city]:
            result.append({"city": city, **record})
    return tuple(result)


STATUS_UNSNAPPED = 0
STATUS_PREEXISTING_INACCESSIBLE = 1
STATUS_NEWLY_ISOLATED_ORIGIN_FAILED = 2
STATUS_NEWLY_ISOLATED_ROUTE_OR_GATEWAY = 3
STATUS_STILL_REACHABLE = 4
STATUS_LABELS = {
    STATUS_UNSNAPPED: "unsnapped",
    STATUS_PREEXISTING_INACCESSIBLE: "preexisting_inaccessible",
    STATUS_NEWLY_ISOLATED_ORIGIN_FAILED: "newly_isolated_origin_failed",
    STATUS_NEWLY_ISOLATED_ROUTE_OR_GATEWAY: "newly_isolated_route_or_gateway",
    STATUS_STILL_REACHABLE: "still_reachable",
}


def classify_block_groups(
    origin_nodes: tuple[int | None, ...],
    baseline_reachable: frozenset[int],
    current_reachable: frozenset[int],
    failed_nodes: frozenset[int],
) -> np.ndarray:
    """Map graph reachability back to each fixed BG row without deduping BGs."""
    if not current_reachable.issubset(baseline_reachable):
        raise ValueError("Failure-only snapshots cannot create new baseline access")
    if not failed_nodes.isdisjoint(current_reachable):
        raise ValueError("A failed origin node cannot remain reachable")
    status = np.empty(len(origin_nodes), dtype=np.uint8)
    for index, node in enumerate(origin_nodes):
        if node is None:
            code = STATUS_UNSNAPPED
        elif node not in baseline_reachable:
            code = STATUS_PREEXISTING_INACCESSIBLE
        elif node in current_reachable:
            code = STATUS_STILL_REACHABLE
        elif node in failed_nodes:
            code = STATUS_NEWLY_ISOLATED_ORIGIN_FAILED
        else:
            code = STATUS_NEWLY_ISOLATED_ROUTE_OR_GATEWAY
        status[index] = code
    return status

