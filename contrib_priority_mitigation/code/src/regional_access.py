"""Prospective METHOD-001/002 road-origin and outward-gateway policies.

All geometry is in EPSG:26910 metres. A nominated gateway is a *candidate*
outward road connection, not a verified fire-safe exit or a travel destination.
One road node per full Census BG is a topological proxy, not its residents.
This module neither simulates fire nor estimates evacuation outcomes.
"""

from __future__ import annotations

from collections.abc import Hashable
from dataclasses import dataclass
import json
import math

import geopandas as gpd
import networkx as nx
import numpy as np
from pyproj import CRS
import shapely
from shapely.geometry import MultiPolygon, Polygon
from shapely.strtree import STRtree


CRS_UTM10 = CRS.from_epsg(26910)
MAJOR_HIGHWAYS = frozenset(
    f"{name}{suffix}"
    for name in ("motorway", "trunk", "primary", "secondary", "tertiary")
    for suffix in ("", "_link")
)


def _node_order(node: Hashable) -> tuple[str, str]:
    """Total ordering independent of graph insertion order and Python hash salt."""
    return type(node).__name__, str(node)


def highway_classes(value: object) -> tuple[str, ...]:
    """Read scalar, list-valued, or JSON-list OSM highway tags without guessing."""
    if value is None:
        return ()
    if isinstance(value, str) and value.lstrip().startswith("["):
        try:
            value = json.loads(value)
        except json.JSONDecodeError:
            return ()
    if isinstance(value, (list, tuple, set, frozenset)):
        return tuple(sorted({v for v in value if isinstance(v, str)}))
    return (value,) if isinstance(value, str) else ()


def _projected_graph_points(
    graph: nx.MultiDiGraph,
) -> tuple[list[Hashable], list, dict[Hashable, int]]:
    if not isinstance(graph, nx.MultiDiGraph):
        raise TypeError("An EPSG:26910 directed MultiDiGraph is required")
    if CRS.from_user_input(graph.graph.get("crs")) != CRS_UTM10:
        raise ValueError("Road graph CRS must be EPSG:26910")
    ids = sorted(graph.nodes, key=_node_order)
    if not ids:
        raise ValueError("Cannot sample an empty road graph")
    xy = np.array(
        [(float(graph.nodes[n]["x"]), float(graph.nodes[n]["y"])) for n in ids],
        dtype=float,
    )
    if not np.isfinite(xy).all():
        raise ValueError("Road node coordinates must be finite")
    return ids, list(shapely.points(xy[:, 0], xy[:, 1])), {n: i for i, n in enumerate(ids)}


def _projected_polygon(value, label: str) -> None:
    if value is None or value.is_empty or not value.is_valid:
        raise ValueError(f"{label} must be a valid, nonempty geometry in metres")


@dataclass(frozen=True)
class GatewaySelection:
    node_ids: tuple[Hashable, ...]
    crossings: tuple[dict, ...]


def nominate_outward_gateways(
    graph: nx.MultiDiGraph,
    city_union,
    routing_region,
    high_fhsz_union,
    *,
    screen_m: float = 2000,
    boundary_margin_m: float = 500,
    hazard_setback_m: float = 500,
    allowed_highways: frozenset[str] = MAJOR_HIGHWAYS,
) -> GatewaySelection:
    """Select *directed* screenline-crossing road endpoints, before any fire.

    A link (u -> v, key) qualifies when u is covered by city.buffer(screen_m)
    and v is not, its highway tag is eligible, its endpoint is at least
    boundary_margin_m inside the routing polygon, and it lies farther than
    hazard_setback_m from mapped High/Very High FHSZ. All outward crossings
    are retained in the audit, even if filtered out.
    """
    ids, points, lookup = _projected_graph_points(graph)
    for label, geometry in (("Cities", city_union), ("Routing region", routing_region),
                            ("High+ FHSZ", high_fhsz_union)):
        _projected_polygon(geometry, label)
    if not 0 < screen_m or boundary_margin_m < 0 or hazard_setback_m < 0:
        raise ValueError("Screenline must be positive; setbacks cannot be negative")
    screen = city_union.buffer(screen_m)
    if not routing_region.covers(screen):
        raise ValueError("Outward screenline must lie within acquired road region")
    inside = shapely.covers(screen, points)
    region_boundary = routing_region.boundary
    audit = []
    selected = set()
    arcs = sorted(graph.edges(keys=True, data=True),
                  key=lambda e: (_node_order(e[0]), _node_order(e[1]), _node_order(e[2])))
    for u, v, key, data in arcs:
        if not (inside[lookup[u]] and not inside[lookup[v]]):
            continue
        endpoint = points[lookup[v]]
        classes = highway_classes(data.get("highway"))
        class_ok = bool(allowed_highways.intersection(classes))
        in_region = bool(routing_region.covers(endpoint))
        margin = float(region_boundary.distance(endpoint))
        hazard_distance = float(high_fhsz_union.distance(endpoint))
        margin_ok = in_region and margin >= boundary_margin_m
        hazard_ok = hazard_distance > hazard_setback_m
        accepted = class_ok and margin_ok and hazard_ok
        if accepted:
            selected.add(v)
        audit.append({
            "source_node": str(u), "target_node": str(v), "edge_key": str(key),
            "highway_classes": ";".join(classes),
            "class_ok": class_ok, "in_routing_region": in_region,
            "routing_boundary_distance_m": margin,
            "boundary_margin_ok": margin_ok,
            "high_fhsz_distance_m": hazard_distance,
            "hazard_setback_ok": hazard_ok, "accepted": accepted,
        })
    if not selected:
        raise ValueError("No outward candidate gateways survive declared filters")
    return GatewaySelection(tuple(sorted(selected, key=_node_order)), tuple(audit))


@dataclass(frozen=True)
class RoadOrigin:
    geoid: str
    node_id: Hashable | None
    snap_status: str  # inside, exterior, unsnapped
    representative_x: float
    representative_y: float
    point_to_node_m: float | None
    polygon_to_node_m: float | None


def _representative_point(geom):
    if isinstance(geom, Polygon):
        components = [geom]
    elif isinstance(geom, MultiPolygon):
        components = list(geom.geoms)
    else:
        raise ValueError("BG geometry must be Polygon or MultiPolygon")
    _projected_polygon(geom, "Block-group polygon")
    component = max(components, key=lambda part: part.area)
    return component.representative_point()


def snap_block_group_origins(
    graph: nx.MultiDiGraph,
    block_groups: gpd.GeoDataFrame,
    *,
    max_exterior_m: float = 250,
) -> tuple[RoadOrigin, ...]:
    """Choose one deterministic full-BG road-node proxy; never force a snap.

    Uses an STRtree over the *original* graph nodes. Interior nodes are
    ranked by distance to an interior point of the largest polygon component;
    exterior fallbacks are ranked by full-polygon distance, then point
    distance, then stable OSM ID, with a strict 250-m eligibility bound.
    """
    ids, points, _ = _projected_graph_points(graph)
    if block_groups.crs is None or CRS.from_user_input(block_groups.crs) != CRS_UTM10:
        raise ValueError("BG polygons must use EPSG:26910")
    if max_exterior_m < 0 or not math.isfinite(max_exterior_m):
        raise ValueError("Exterior snap distance must be finite and nonnegative")
    if "GEOID" not in block_groups or block_groups.GEOID.isna().any():
        raise ValueError("Block groups must include nonmissing GEOID")
    geoids = block_groups.GEOID.astype(str).tolist()
    if len(set(geoids)) != len(geoids) or any(not (len(g) == 12 and g.isdecimal()) for g in geoids):
        raise ValueError("Expected unique, 12-digit full-BG GEOIDs")
    tree = STRtree(points)
    origins = []
    for geoid, geom in sorted(zip(geoids, block_groups.geometry, strict=True)):
        rep = _representative_point(geom)
        internal = tree.query(geom, predicate="covers")
        if len(internal):
            chosen = min((int(i) for i in internal),
                         key=lambda i: (rep.distance(points[i]), _node_order(ids[i])))
            status = "inside"
        else:
            nearby = tree.query(geom.buffer(max_exterior_m), predicate="intersects")
            candidates = [int(i) for i in nearby
                          if geom.distance(points[int(i)]) <= max_exterior_m]
            chosen = (min(candidates, key=lambda i: (
                geom.distance(points[i]), rep.distance(points[i]), _node_order(ids[i])
            )) if candidates else None)
            status = "exterior" if chosen is not None else "unsnapped"
        origins.append(RoadOrigin(
            geoid, ids[chosen] if chosen is not None else None, status,
            float(rep.x), float(rep.y),
            float(rep.distance(points[chosen])) if chosen is not None else None,
            float(geom.distance(points[chosen])) if chosen is not None else None,
        ))
    return tuple(origins)
