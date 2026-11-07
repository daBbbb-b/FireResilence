"""METHOD-004 exact-geometry road/node exposure to shared fire-arrival grids.

The contact index is built once from the fixed road graph and valid wildland
cell centres. Scenario-specific arrival times are applied later, so contact
membership is independent of ignition, wind, rate, and arrival outcomes.
This is an uncalibrated graph-closure proxy, not a thermal-safety threshold or
an observed road closure.
"""

from __future__ import annotations

from collections.abc import Callable, Hashable
from dataclasses import dataclass
import math
from pathlib import Path

import networkx as nx
import numpy as np
import shapely
from pyproj import CRS
from shapely import Point
from shapely.strtree import STRtree

from src.exit_reachability import EdgeId
from src.fire_arrival import CRS_EPSG, CELL_M, HORIZON_MIN, traversable_fuel_mask


def _node_order(node: Hashable) -> tuple[str, str]:
    return type(node).__name__, str(node)


def _edge_order(edge: EdgeId) -> tuple[tuple[str, str], ...]:
    return tuple(_node_order(part) for part in edge)


def _edge_geometry(graph: nx.MultiDiGraph, edge: EdgeId):
    u, v, key = edge
    value = graph.edges[u, v, key].get("geometry")
    substituted = value is None
    if isinstance(value, str):
        try:
            geometry = shapely.from_wkt(value)
        except Exception as exc:
            raise ValueError(f"Invalid WKT for directed edge {edge!r}") from exc
    elif value is None:
        geometry = shapely.LineString([
            (float(graph.nodes[u]["x"]), float(graph.nodes[u]["y"])),
            (float(graph.nodes[v]["x"]), float(graph.nodes[v]["y"])),
        ])
    else:
        geometry = value
    if (geometry is None or geometry.is_empty or not geometry.is_valid
            or geometry.geom_type not in {"LineString", "MultiLineString"}):
        raise ValueError(f"Directed edge {edge!r} needs a valid nonempty line geometry")
    coordinates = shapely.get_coordinates(geometry)
    if (len(coordinates) < 2 or not np.isfinite(coordinates).all()
            or geometry.length <= 0):
        raise ValueError(f"Directed edge {edge!r} has invalid or degenerate coordinates")
    return geometry, substituted


@dataclass(frozen=True)
class RoadExposureIndex:
    """Scenario-independent cell contacts for exact directed OSM IDs."""

    edge_ids: tuple[EdgeId, ...]
    edge_cell_indices: tuple[np.ndarray, ...]
    node_ids: tuple[Hashable, ...]
    node_cell_indices: tuple[np.ndarray, ...]
    valid_cell_flat_indices: np.ndarray
    grid_shape: tuple[int, int]
    contact_radius_m: float
    geometry_substitution_count: int
    unique_edge_footprints: int


@dataclass(frozen=True)
class RoadExposureTimes:
    """Earliest finite fire arrival contacting each directed arc and node."""

    edge_ids: tuple[EdgeId, ...]
    edge_arrival_min: np.ndarray
    node_ids: tuple[Hashable, ...]
    node_arrival_min: np.ndarray
    contact_radius_m: float


@dataclass(frozen=True)
class RoadFailureMask:
    failed_edges: frozenset[EdgeId]
    failed_nodes: frozenset[Hashable]


def build_road_exposure_index(
    graph: nx.MultiDiGraph,
    elevation_m: np.ndarray,
    fuel_code: np.ndarray,
    within_buffer: np.ndarray,
    *,
    first_x_center_m: float,
    first_y_center_m: float,
    cell_size_m: float = CELL_M,
    crs_epsg: int = CRS_EPSG,
    contact_radius_m: float = 60.0,
    progress_callback: Callable[[dict[str, int]], None] | None = None,
) -> RoadExposureIndex:
    """Precompute exact point-to-road/node contacts for valid fuel cells.

    Grid row increases southward and column eastward, matching METHOD-003.
    The STRtree dwithin predicate performs exact Euclidean distance checks;
    results are not based on sampled road vertices or endpoint-only
    approximations. Missing OSM edge geometry is replaced by its straight
    projected endpoint segment and counted explicitly.
    """
    if not isinstance(graph, nx.MultiDiGraph) or graph.number_of_edges() == 0:
        raise TypeError("A nonempty directed MultiDiGraph is required")
    if CRS.from_user_input(graph.graph.get("crs")) != CRS.from_epsg(CRS_EPSG):
        raise ValueError("Road graph must use EPSG:26910")
    if (not math.isfinite(first_x_center_m) or not math.isfinite(first_y_center_m)
            or not math.isfinite(cell_size_m) or cell_size_m != CELL_M
            or crs_epsg != CRS_EPSG):
        raise ValueError("Grid must use finite EPSG:26910 30-m cell centres")
    if not math.isfinite(contact_radius_m) or contact_radius_m < 0:
        raise ValueError("Contact radius must be finite and nonnegative")

    elevation = np.asarray(elevation_m, dtype=np.float64)
    fuel = np.asarray(fuel_code)
    inside = np.asarray(within_buffer, dtype=bool)
    if elevation.ndim != 2 or elevation.shape != fuel.shape or elevation.shape != inside.shape:
        raise ValueError("Elevation, fuel and routing-buffer arrays must share one 2D grid")
    if not np.issubdtype(fuel.dtype, np.integer):
        raise ValueError("FBFM40 fuel codes must be stored as integer categories")
    if inside.any() and not np.isfinite(elevation[inside]).all():
        raise ValueError("Every in-buffer DEM cell must have finite elevation")
    eligible = traversable_fuel_mask(fuel, inside) & np.isfinite(elevation)
    flat = np.flatnonzero(eligible)
    if not len(flat):
        raise ValueError("No valid traversable wildland cell centres in the routing buffer")

    ncols = fuel.shape[1]
    rows, cols = np.divmod(flat, ncols)
    x = first_x_center_m + cols.astype(np.float64) * cell_size_m
    y = first_y_center_m - rows.astype(np.float64) * cell_size_m
    cell_points = shapely.points(x, y)
    tree = STRtree(cell_points)

    node_ids = tuple(sorted(graph.nodes, key=_node_order))
    node_cells: list[np.ndarray] = []
    for position, node in enumerate(node_ids, start=1):
        try:
            node_x = float(graph.nodes[node]["x"])
            node_y = float(graph.nodes[node]["y"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"Road node {node!r} lacks projected coordinates") from exc
        if not math.isfinite(node_x) or not math.isfinite(node_y):
            raise ValueError(f"Road node {node!r} has invalid projected coordinates")
        hits = tree.query(Point(node_x, node_y), predicate="dwithin", distance=contact_radius_m)
        node_cells.append(np.sort(flat[np.asarray(hits, dtype=np.int64)]).astype(np.int64, copy=False))
        if progress_callback is not None and (position % 1000 == 0 or position == len(node_ids)):
            progress_callback({"phase": "nodes", "completed": position, "total": len(node_ids)})

    edge_ids = tuple(sorted(graph.edges(keys=True), key=_edge_order))
    footprint_cache: dict[bytes, np.ndarray] = {}
    edge_cells: list[np.ndarray] = []
    substitutions = 0
    for position, edge in enumerate(edge_ids, start=1):
        geometry, substituted = _edge_geometry(graph, edge)
        substitutions += int(substituted)
        canonical_wkb = shapely.normalize(geometry).wkb
        contacts = footprint_cache.get(canonical_wkb)
        if contacts is None:
            hits = tree.query(geometry, predicate="dwithin", distance=contact_radius_m)
            contacts = np.sort(flat[np.asarray(hits, dtype=np.int64)]).astype(np.int64, copy=False)
            footprint_cache[canonical_wkb] = contacts
        edge_cells.append(contacts)
        if progress_callback is not None and (position % 1000 == 0 or position == len(edge_ids)):
            progress_callback({"phase": "edges", "completed": position, "total": len(edge_ids)})

    return RoadExposureIndex(
        edge_ids=edge_ids,
        edge_cell_indices=tuple(edge_cells),
        node_ids=node_ids,
        node_cell_indices=tuple(node_cells),
        valid_cell_flat_indices=flat.astype(np.int64, copy=False),
        grid_shape=tuple(int(v) for v in fuel.shape),
        contact_radius_m=float(contact_radius_m),
        geometry_substitution_count=substitutions,
        unique_edge_footprints=len(footprint_cache),
    )


def save_road_exposure_index(index: RoadExposureIndex, path: Path) -> None:
    """Persist a deterministic, integer-OSM-ID contact index for later scenarios."""
    path = Path(path)
    if not all(isinstance(value, (int, np.integer)) for edge in index.edge_ids for value in edge):
        raise ValueError("Serialized OSM edge IDs must be integers")
    if not all(isinstance(value, (int, np.integer)) for value in index.node_ids):
        raise ValueError("Serialized OSM node IDs must be integers")
    edge_ids = np.asarray(index.edge_ids, dtype=np.int64).reshape((-1, 3))
    node_ids = np.asarray(index.node_ids, dtype=np.int64)

    def pack(groups: tuple[np.ndarray, ...]) -> tuple[np.ndarray, np.ndarray]:
        lengths = np.fromiter((len(values) for values in groups), dtype=np.int64, count=len(groups))
        indptr = np.empty(len(groups) + 1, dtype=np.int64)
        indptr[0] = 0
        np.cumsum(lengths, out=indptr[1:])
        flat = (np.concatenate(groups).astype(np.int64, copy=False)
                if indptr[-1] else np.empty(0, dtype=np.int64))
        return indptr, flat

    edge_indptr, edge_cells = pack(index.edge_cell_indices)
    node_indptr, node_cells = pack(index.node_cell_indices)
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    try:
        with partial.open("wb") as stream:
            np.savez_compressed(
                stream,
                schema_version=np.asarray(1, dtype=np.int16),
                edge_ids=edge_ids,
                edge_indptr=edge_indptr,
                edge_cell_flat_indices=edge_cells,
                node_ids=node_ids,
                node_indptr=node_indptr,
                node_cell_flat_indices=node_cells,
                valid_cell_flat_indices=np.asarray(index.valid_cell_flat_indices, dtype=np.int64),
                grid_shape=np.asarray(index.grid_shape, dtype=np.int64),
                contact_radius_m=np.asarray(index.contact_radius_m, dtype=np.float64),
                geometry_substitution_count=np.asarray(index.geometry_substitution_count, dtype=np.int64),
                unique_edge_footprints=np.asarray(index.unique_edge_footprints, dtype=np.int64),
            )
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def load_road_exposure_index(path: Path) -> RoadExposureIndex:
    """Load and validate the versioned, object-free regional contact-index cache."""
    with np.load(Path(path), allow_pickle=False) as saved:
        if int(saved["schema_version"]) != 1:
            raise ValueError("Unsupported road-exposure index schema version")
        edge_ids_array = np.asarray(saved["edge_ids"], dtype=np.int64)
        node_ids_array = np.asarray(saved["node_ids"], dtype=np.int64)
        valid = np.asarray(saved["valid_cell_flat_indices"], dtype=np.int64)
        shape = tuple(int(value) for value in np.asarray(saved["grid_shape"]).tolist())
        if edge_ids_array.ndim != 2 or edge_ids_array.shape[1] != 3:
            raise ValueError("Serialized edge IDs must have shape (n, 3)")
        if node_ids_array.ndim != 1 or len(set(node_ids_array.tolist())) != len(node_ids_array):
            raise ValueError("Serialized node IDs must be unique one-dimensional integers")
        if len(set(map(tuple, edge_ids_array.tolist()))) != len(edge_ids_array):
            raise ValueError("Serialized directed edge IDs must be unique")
        if len(shape) != 2 or min(shape) <= 0:
            raise ValueError("Serialized grid shape must contain two positive dimensions")
        if valid.ndim != 1 or (len(valid) and (
            (valid < 0).any() or (valid >= shape[0] * shape[1]).any()
            or not np.all(valid[1:] > valid[:-1])
        )):
            raise ValueError("Serialized valid cell indices must be sorted, unique and in range")

        def unpack(pointer_name: str, cells_name: str, count: int) -> tuple[np.ndarray, ...]:
            indptr = np.asarray(saved[pointer_name], dtype=np.int64)
            flat = np.asarray(saved[cells_name], dtype=np.int64)
            if (indptr.ndim != 1 or len(indptr) != count + 1 or indptr[0] != 0
                    or indptr[-1] != len(flat) or (np.diff(indptr) < 0).any()):
                raise ValueError("Serialized contact offsets are malformed")
            if len(flat) and ((flat < 0).any() or (flat >= shape[0] * shape[1]).any()):
                raise ValueError("Serialized contact cell index is outside the grid")
            groups = tuple(flat[indptr[i]:indptr[i + 1]].copy() for i in range(count))
            if any(len(group) > 1 and not np.all(group[1:] > group[:-1]) for group in groups):
                raise ValueError("Serialized contact cells must be sorted and unique per feature")
            return groups

        edge_cells = unpack("edge_indptr", "edge_cell_flat_indices", len(edge_ids_array))
        node_cells = unpack("node_indptr", "node_cell_flat_indices", len(node_ids_array))
        if (not np.isfinite(float(saved["contact_radius_m"]))
                or float(saved["contact_radius_m"]) < 0):
            raise ValueError("Serialized contact radius must be finite and nonnegative")
        if len(edge_ids_array) != len(edge_cells) or len(node_ids_array) != len(node_cells):
            raise ValueError("Serialized feature and contact counts differ")
        return RoadExposureIndex(
            edge_ids=tuple(tuple(int(value) for value in row) for row in edge_ids_array),
            edge_cell_indices=edge_cells,
            node_ids=tuple(int(value) for value in node_ids_array),
            node_cell_indices=node_cells,
            valid_cell_flat_indices=valid.copy(),
            grid_shape=shape,
            contact_radius_m=float(saved["contact_radius_m"]),
            geometry_substitution_count=int(saved["geometry_substitution_count"]),
            unique_edge_footprints=int(saved["unique_edge_footprints"]),
        )


def exposure_times(index: RoadExposureIndex, arrival_minutes: np.ndarray) -> RoadExposureTimes:
    """Apply one scenario's arrivals to fixed contacts; infinity means no contact."""
    arrival = np.asarray(arrival_minutes, dtype=np.float64)
    if arrival.shape != index.grid_shape:
        raise ValueError("Fire-arrival grid shape differs from the contact index")
    valid_values = arrival.ravel()[index.valid_cell_flat_indices]
    if np.isnan(valid_values).any() or np.isneginf(valid_values).any() or (valid_values < 0).any():
        raise ValueError("Eligible fire-arrival cells must be nonnegative or positive infinity")
    finite_values = valid_values[np.isfinite(valid_values)]
    if (finite_values > HORIZON_MIN).any():
        raise ValueError("Finite fire-arrival values cannot exceed the 240-minute model horizon")

    def earliest(contacts: tuple[np.ndarray, ...]) -> np.ndarray:
        result = np.full(len(contacts), np.inf, dtype=np.float64)
        flat_arrival = arrival.ravel()
        for i, cells in enumerate(contacts):
            if len(cells):
                values = flat_arrival[cells]
                finite = values[np.isfinite(values)]
                if len(finite):
                    result[i] = float(finite.min())
        return result

    return RoadExposureTimes(
        edge_ids=index.edge_ids,
        edge_arrival_min=earliest(index.edge_cell_indices),
        node_ids=index.node_ids,
        node_arrival_min=earliest(index.node_cell_indices),
        contact_radius_m=index.contact_radius_m,
    )


def failure_mask(
    exposure: RoadExposureTimes,
    elapsed_min: float,
    *,
    lead_min: float = 0.0,
    arc_only: bool = False,
) -> RoadFailureMask:
    """Return cumulative closures at one snapshot, with inclusive time ties."""
    if not math.isfinite(elapsed_min) or not 0 <= elapsed_min <= HORIZON_MIN:
        raise ValueError("Elapsed time must be between zero and 240 minutes")
    if not math.isfinite(lead_min) or not 0 <= lead_min <= HORIZON_MIN:
        raise ValueError("Closure lead must be between zero and 240 minutes")

    def failed(ids, times):
        cutoff = np.maximum(0.0, times - lead_min)
        return frozenset(identifier for identifier, at in zip(ids, cutoff, strict=True)
                         if math.isfinite(float(at)) and at <= elapsed_min)

    return RoadFailureMask(
        failed_edges=failed(exposure.edge_ids, exposure.edge_arrival_min),
        failed_nodes=frozenset() if arc_only else failed(exposure.node_ids, exposure.node_arrival_min),
    )
