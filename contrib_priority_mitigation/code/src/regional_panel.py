"""Integrated fixed-cohort regional fire/road-access scenario panel.

The outputs are conditional topological access proxies under the prospective
METHOD-003/004 assumptions. They are not observed road closures, verified
safe exits, traffic capacity, or evacuation outcomes.
"""

from __future__ import annotations

from collections.abc import Hashable, Iterable

import networkx as nx
import numpy as np

from src.exit_reachability import EdgeId, directed_exit_reachable_nodes
from src.road_exposure import RoadExposureIndex, exposure_times, failure_mask
from src.regional_scenarios import (
    STATUS_LABELS,
    STATUS_NEWLY_ISOLATED_ORIGIN_FAILED,
    STATUS_NEWLY_ISOLATED_ROUTE_OR_GATEWAY,
    STATUS_PREEXISTING_INACCESSIBLE,
    STATUS_STILL_REACHABLE,
    STATUS_UNSNAPPED,
    classify_block_groups,
)


SNAPSHOT_MINUTES = tuple(range(0, 241, 15))
NEW_LOSS_CODES = frozenset({
    STATUS_NEWLY_ISOLATED_ORIGIN_FAILED,
    STATUS_NEWLY_ISOLATED_ROUTE_OR_GATEWAY,
})


def baseline_population_cohort(
    origin_nodes: Iterable[Hashable | None],
    populations: np.ndarray,
    baseline_reachable_nodes: frozenset[Hashable],
) -> tuple[np.ndarray, float, np.ndarray]:
    """Return per-BG baseline access, valid weights, and fixed denominator."""
    origins = tuple(origin_nodes)
    people = np.asarray(populations, dtype=np.float64)
    if people.ndim != 1 or len(people) != len(origins):
        raise ValueError("Population weights must align one-to-one with BG origins")
    if np.isinf(people).any() or (people[np.isfinite(people)] < 0).any():
        raise ValueError("Population estimates must be nonnegative finite values or NaN")
    baseline_access = np.fromiter(
        (node is not None and node in baseline_reachable_nodes for node in origins),
        dtype=bool,
        count=len(origins),
    )
    valid_weight = np.isfinite(people)
    denominator = float(people[baseline_access & valid_weight].sum())
    return baseline_access, denominator, valid_weight


def run_regional_field(
    graph: nx.MultiDiGraph,
    exposure_index: RoadExposureIndex,
    arrival_minutes: np.ndarray,
    origin_nodes: Iterable[Hashable | None],
    populations: np.ndarray,
    exits: Iterable[Hashable],
    baseline_reachable_nodes: frozenset[Hashable],
    *,
    scenario_id: str,
    block_id: str,
    city: str,
    seed_rank: int,
    ignition_row: int,
    ignition_col: int,
    wind_name: str,
    wind_bearing_deg: float,
    wind_k: float,
    reference_rate_m_min: float,
    scenario_weight: float,
    snapshots: tuple[int, ...] = SNAPSHOT_MINUTES,
) -> tuple[np.ndarray, list[dict], list[dict]]:
    """Evaluate one shared fire field over all BGs and fixed time snapshots.

    Reachability is recomputed only when a cumulative failure mask changes.
    The intact-graph reachable set is supplied by the caller and remains
    fixed across all fields. Duplicate BG-to-node origins retain separate rows.
    """
    if not isinstance(graph, nx.MultiDiGraph):
        raise TypeError("A directed MultiDiGraph is required")
    if not snapshots or tuple(sorted(set(snapshots))) != snapshots:
        raise ValueError("Snapshots must be a nonempty, strictly increasing tuple")
    if snapshots[0] < 0 or snapshots[-1] > 240:
        raise ValueError("Snapshots must lie in the 0-240 minute model horizon")
    if not scenario_id or not block_id or city not in {"Berkeley", "Oakland"}:
        raise ValueError("Scenario identifiers and a known city stratum are required")
    if seed_rank < 1 or not (0 < scenario_weight <= 1):
        raise ValueError("Seed rank and design weight are invalid")

    origins = tuple(origin_nodes)
    people = np.asarray(populations, dtype=np.float64)
    exits_tuple = tuple(exits)
    baseline_access, denominator, valid_weight = baseline_population_cohort(
        origins, people, baseline_reachable_nodes
    )
    if len(origins) == 0 or people.shape != (len(origins),):
        raise ValueError("The full BG cohort must be nonempty and aligned")
    if not exits_tuple:
        raise ValueError("At least one fixed candidate gateway is required")

    exposure = exposure_times(exposure_index, arrival_minutes)
    edge_arrival = exposure.edge_arrival_min
    node_arrival = exposure.node_arrival_min
    edge_finite = int(np.isfinite(edge_arrival).sum())
    node_finite = int(np.isfinite(node_arrival).sum())
    mask_cache: dict[tuple[frozenset[EdgeId], frozenset[Hashable]], frozenset[Hashable]] = {}
    status_rows: list[np.ndarray] = []
    metric_rows: list[dict] = []
    previous_reachable = baseline_reachable_nodes
    previous_failed_edges: frozenset[EdgeId] = frozenset()
    previous_failed_nodes: frozenset[Hashable] = frozenset()
    first_loss_minute: list[int | None] = [None] * len(origins)
    first_loss_type: list[str] = ["not_at_risk"] * len(origins)

    for minute in snapshots:
        mask = failure_mask(exposure, minute)
        if not previous_failed_edges.issubset(mask.failed_edges):
            raise AssertionError("Road-arc failure masks must be cumulative")
        if not previous_failed_nodes.issubset(mask.failed_nodes):
            raise AssertionError("Road-node failure masks must be cumulative")
        key = (mask.failed_edges, mask.failed_nodes)
        current_reachable = mask_cache.get(key)
        if current_reachable is None:
            current_reachable = directed_exit_reachable_nodes(
                graph, exits_tuple,
                failed_nodes=mask.failed_nodes,
                failed_edges=mask.failed_edges,
            )
            if not current_reachable.issubset(baseline_reachable_nodes):
                raise AssertionError("Failure-only scenarios cannot create baseline access")
            mask_cache[key] = current_reachable
        if not current_reachable.issubset(previous_reachable):
            raise AssertionError("Cumulative failures cannot restore directed access")

        status = classify_block_groups(
            origins,
            baseline_reachable_nodes,
            current_reachable,
            mask.failed_nodes,
        )
        status_rows.append(status)
        unique, counts = np.unique(status, return_counts=True)
        status_counts = {int(code): int(count) for code, count in zip(unique, counts, strict=True)}
        newly = np.isin(status, tuple(NEW_LOSS_CODES))
        new_people = float(people[newly & baseline_access & valid_weight].sum())
        if denominator == 0:
            loss_fraction = None
        else:
            loss_fraction = new_people / denominator
        metric_rows.append({
            "scenario_id": scenario_id,
            "block_id": block_id,
            "city_stratum": city,
            "seed_rank": seed_rank,
            "ignition_row": ignition_row,
            "ignition_col": ignition_col,
            "wind_profile": wind_name,
            "wind_bearing_grid_deg": wind_bearing_deg,
            "wind_anisotropy_k": wind_k,
            "reference_rate_m_min": reference_rate_m_min,
            "scenario_weight": scenario_weight,
            "snapshot_min": minute,
            "reached_wildland_cells_within_240min": int(
                np.isfinite(arrival_minutes).sum()
            ),
            "finite_contact_edges": edge_finite,
            "finite_contact_nodes": node_finite,
            "failed_directed_arcs": len(mask.failed_edges),
            "failed_nodes": len(mask.failed_nodes),
            "failed_candidate_gateways": len(set(exits_tuple).intersection(mask.failed_nodes)),
            "bg_rows_total": len(origins),
            "bg_rows_unsnapped": status_counts.get(STATUS_UNSNAPPED, 0),
            "bg_rows_preexisting_inaccessible": status_counts.get(STATUS_PREEXISTING_INACCESSIBLE, 0),
            "bg_rows_newly_isolated_origin_failed": status_counts.get(STATUS_NEWLY_ISOLATED_ORIGIN_FAILED, 0),
            "bg_rows_newly_isolated_route_or_gateway": status_counts.get(STATUS_NEWLY_ISOLATED_ROUTE_OR_GATEWAY, 0),
            "bg_rows_still_reachable": status_counts.get(STATUS_STILL_REACHABLE, 0),
            "baseline_accessible_bg_rows": int(baseline_access.sum()),
            "baseline_accessible_valid_population_estimate": denominator,
            "newly_isolated_full_bg_population_estimate": new_people,
            "newly_isolated_population_fraction_of_fixed_baseline": loss_fraction,
            "unique_failure_masks_evaluated_so_far": len(mask_cache),
        })

        newly_isolated_now = np.isin(status, tuple(NEW_LOSS_CODES)) & baseline_access
        for i in np.flatnonzero(newly_isolated_now):
            if first_loss_minute[int(i)] is None:
                first_loss_minute[int(i)] = minute
                first_loss_type[int(i)] = STATUS_LABELS[int(status[int(i)])]
        previous_reachable = current_reachable
        previous_failed_edges = mask.failed_edges
        previous_failed_nodes = mask.failed_nodes

    status_matrix = np.stack(status_rows, axis=0).astype(np.uint8, copy=False)
    first_rows: list[dict] = []
    for i, node in enumerate(origins):
        event_minute = first_loss_minute[i]
        if not baseline_access[i]:
            censor = "undefined_preexisting_or_unsnapped"
            lower, upper = None, None
        elif event_minute is None:
            censor = "right_censored_gt_240"
            lower, upper = 240, None
        elif event_minute == 0:
            censor = "immediate_at_t0"
            lower, upper = 0, 0
        else:
            censor = "interval_censored"
            lower, upper = event_minute - 15, event_minute
        first_rows.append({
            "scenario_id": scenario_id,
            "block_id": block_id,
            "city_stratum": city,
            "seed_rank": seed_rank,
            "GEOID_index": i,
            "origin_node_id": node,
            "population_full_bg_estimate": float(people[i]) if valid_weight[i] else None,
            "baseline_accessible": bool(baseline_access[i]),
            "first_isolation_minute_sampled": event_minute,
            "first_isolation_censoring": censor,
            "first_isolation_interval_lower_min": lower,
            "first_isolation_interval_upper_min": upper,
            "first_isolation_reporting_type": first_loss_type[i],
        })
    return status_matrix, metric_rows, first_rows

