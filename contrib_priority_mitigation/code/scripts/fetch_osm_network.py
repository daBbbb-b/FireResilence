"""Fetch a directed, regional OSM drive graph for Berkeley/Oakland.

The network covers the TIGER-derived *routing buffer*, not each analysis unit
in isolation. This stage does not define safe exits, assign populations, or
model wildfire/evacuation outcomes. Live OSM changes; cache the downloaded
GraphML to reproduce the actual network used in later analysis.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path

import geopandas as gpd
import networkx as nx
import numpy as np
from pyproj import CRS
import shapely

if __package__:
    from .fetch_tiger_units import ANALYSIS_CRS
else:  # supports the documented `python scripts/fetch_osm_network.py` invocation
    from fetch_tiger_units import ANALYSIS_CRS


GRAPH_FILENAME = "berkeley_oakland_drive_5km.graphml"
LAYER_FILENAME = "berkeley_oakland_drive_5km.gpkg"
OSM_COPYRIGHT = "© OpenStreetMap contributors; ODbL 1.0"
OSM_LICENCE_URL = "https://www.openstreetmap.org/copyright"


def study_geometries(units_path: Path):
    """Return city and 5-km routing polygons in EPSG:26910, WGS84 query polygon."""
    if not units_path.is_file():
        raise FileNotFoundError(
            f"Missing TIGER study units {units_path}; run python scripts/fetch_tiger_units.py first"
        )
    regions = gpd.read_file(units_path, layer="study_area")
    if regions.crs is None or CRS.from_user_input(regions.crs) != CRS.from_user_input(ANALYSIS_CRS):
        raise ValueError(f"Expected projected TIGER regions in {ANALYSIS_CRS}")
    if len(regions) != 2 or set(regions["zone"]) != {"cities", "routing_buffer"}:
        raise ValueError("TIGER study_area must contain cities and routing_buffer exactly once")
    city = regions.loc[regions.zone == "cities", "geometry"].iloc[0]
    region = regions.loc[regions.zone == "routing_buffer", "geometry"].iloc[0]
    if city.is_empty or region.is_empty or not city.is_valid or not region.is_valid:
        raise ValueError("TIGER city and routing-buffer geometries must be nonempty and valid")
    if not region.covers(city):
        raise ValueError("Routing buffer must cover both study cities")
    query = gpd.GeoSeries([region], crs=ANALYSIS_CRS).to_crs("EPSG:4326").iloc[0]
    return city, region, query


def validate_graph(graph: nx.MultiDiGraph) -> None:
    """Fail on a wrong CRS, an undirected graph or unusable edge weights."""
    if not isinstance(graph, nx.MultiDiGraph):
        raise ValueError("OSM drive network must be a directed MultiDiGraph")
    if graph.number_of_nodes() == 0 or graph.number_of_edges() == 0:
        raise ValueError("OSM drive network must contain nodes and edges")
    if "crs" not in graph.graph or CRS.from_user_input(graph.graph["crs"]) != CRS.from_user_input(ANALYSIS_CRS):
        raise ValueError(f"OSM drive network must be projected to {ANALYSIS_CRS}")
    for node_id, attrs in graph.nodes(data=True):
        try:
            valid = math.isfinite(float(attrs["x"])) and math.isfinite(float(attrs["y"]))
        except (KeyError, TypeError, ValueError):
            valid = False
        if not valid:
            raise ValueError(f"Node {node_id} lacks valid projected coordinates")
    for u, v, key, attrs in graph.edges(keys=True, data=True):
        try:
            length = float(attrs["length"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"Edge {(u, v, key)} lacks numeric length") from exc
        if not math.isfinite(length) or length < 0:
            raise ValueError(f"Edge {(u, v, key)} has invalid length")


def summarize_graph(graph: nx.MultiDiGraph, city_polygon, buffer_polygon) -> dict:
    """Count directed city/buffer connections, not claimed evacuation exits."""
    validate_graph(graph)
    ids = list(graph.nodes)
    xy = np.array([(float(graph.nodes[n]["x"]), float(graph.nodes[n]["y"])) for n in ids])
    pts = shapely.points(xy[:, 0], xy[:, 1])
    in_city = shapely.covers(city_polygon, pts)
    in_buffer = shapely.covers(buffer_polygon, pts)
    city_nodes = {n: bool(inside) for n, inside in zip(ids, in_city, strict=True)}
    outbound = sum(city_nodes[u] and not city_nodes[v] for u, v in graph.edges())
    inbound = sum(not city_nodes[u] and city_nodes[v] for u, v in graph.edges())
    weak_components = [len(c) for c in nx.weakly_connected_components(graph)]
    return {
        "nodes": graph.number_of_nodes(),
        "directed_edges": graph.number_of_edges(),
        "city_nodes": int(np.count_nonzero(in_city)),
        "outside_city_nodes": int(np.count_nonzero(~in_city)),
        "nodes_in_routing_buffer": int(np.count_nonzero(in_buffer)),
        "nodes_outside_buffer_on_truncated_edges": int(np.count_nonzero(~in_buffer)),
        "directed_edges_out_of_cities": outbound,
        "directed_edges_into_cities": inbound,
        "weak_components": len(weak_components),
        "largest_weak_component_nodes": max(weak_components),
        "largest_weak_component_fraction": max(weak_components) / graph.number_of_nodes(),
    }


def _scalar(value):
    """Convert variable-width OSM tags into interoperable GeoPackage attributes."""
    if isinstance(value, (list, tuple, set, dict)):
        return json.dumps(sorted(value) if isinstance(value, set) else value, ensure_ascii=False)
    return value


def write_gis_layers(graph: nx.MultiDiGraph, destination: Path) -> None:
    """Write a spatial index of the exact cached graph, without replacing GraphML."""
    import osmnx as ox

    nodes, edges = ox.graph_to_gdfs(graph, fill_edge_geometry=True)
    nodes = nodes.reset_index()
    edges = edges.reset_index()
    node_cols = [c for c in ("osmid", "x", "y", "street_count", "geometry") if c in nodes]
    edge_cols = [
        c for c in ("u", "v", "key", "osmid", "length", "highway", "oneway", "name",
                  "lanes", "maxspeed", "bridge", "tunnel", "ref", "geometry") if c in edges
    ]
    nodes = nodes[node_cols].copy()
    edges = edges[edge_cols].copy()
    for layer in (nodes, edges):
        for col in layer.columns.drop("geometry"):
            if layer[col].dtype == "object":
                layer[col] = layer[col].map(_scalar)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temp = destination.with_name(destination.stem + ".partial.gpkg")
    temp.unlink(missing_ok=True)
    try:
        nodes.to_file(temp, layer="nodes", driver="GPKG")
        edges.to_file(temp, layer="edges", driver="GPKG")
        temp.replace(destination)
    finally:
        temp.unlink(missing_ok=True)


def build(data_root: Path, *, offline: bool = False, overpass_url: str | None = None) -> dict:
    import osmnx as ox

    city, buffer_polygon, query_polygon = study_geometries(
        data_root / "processed" / "tiger2024" / "berkeley_oakland_units.gpkg"
    )
    graph_file = data_root / "processed" / "osm" / GRAPH_FILENAME
    map_file = graph_file.with_name(LAYER_FILENAME)
    receipt_file = graph_file.with_name("receipt.json")
    ox.settings.use_cache = True
    ox.settings.cache_folder = str(data_root / "raw" / "osm" / "osmnx_cache")
    ox.settings.requests_timeout = 300
    ox.settings.http_user_agent = "CE263H-Wildfire-Egress-Research/0.1 (academic research; OSMnx)"
    if overpass_url is not None:
        if not overpass_url.startswith("https://"):
            raise ValueError("Overpass URL must use HTTPS")
        ox.settings.overpass_url = overpass_url.rstrip("/")

    if graph_file.exists():
        graph = ox.load_graphml(graph_file)
        source_status = "cached-graphml"
    elif offline:
        raise FileNotFoundError(f"Offline OSM run needs the saved GraphML: {graph_file}")
    else:
        # OSMnx honours oneway and builds a MultiDiGraph. Retain disconnected
        # components: dropping them would silently discard potentially isolated roads.
        graph = ox.graph_from_polygon(
            query_polygon, network_type="drive", simplify=True,
            retain_all=True, truncate_by_edge=True,
        )
        graph = ox.project_graph(graph, to_crs=ANALYSIS_CRS)
        graph.graph["osm_retrieved_utc"] = datetime.now(timezone.utc).isoformat()
        graph.graph["osm_overpass_url"] = ox.settings.overpass_url
        graph.graph["source_network_type"] = "drive"
        validate_graph(graph)
        graph_file.parent.mkdir(parents=True, exist_ok=True)
        temp = graph_file.with_name(graph_file.stem + ".partial.graphml")
        try:
            ox.save_graphml(graph, filepath=temp)
            # Verify the future offline path before promoting an irreversible snapshot.
            validate_graph(ox.load_graphml(temp))
            temp.replace(graph_file)
        finally:
            temp.unlink(missing_ok=True)
        source_status = "downloaded"

    counts = summarize_graph(graph, city, buffer_polygon)
    if not counts["city_nodes"] or not counts["outside_city_nodes"]:
        raise ValueError("Network must contain roads both within and outside Berkeley/Oakland")
    if not counts["directed_edges_out_of_cities"]:
        raise ValueError("No city-to-context directed road edge: inspect Overpass query coverage")
    write_gis_layers(graph, map_file)
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "osm_retrieved_utc": graph.graph.get("osm_retrieved_utc", "unrecorded"),
        "source_status": source_status,
        "source": "OpenStreetMap via OSMnx and Overpass API",
        "overpass_url": graph.graph.get("osm_overpass_url", ox.settings.overpass_url),
        "attribution": OSM_COPYRIGHT,
        "licence_url": OSM_LICENCE_URL,
        "osm_network_type": "drive",
        "directed": True,
        "retain_disconnected_components": True,
        "truncate_by_edge": True,
        "routing_context": "2024 TIGER city polygons with 5 km buffer; routes may leave each analysis unit",
        "query_crs": "EPSG:4326",
        "output_crs": ANALYSIS_CRS,
        "graphml": str(graph_file),
        "graphml_bytes": graph_file.stat().st_size,
        "geopackage": str(map_file),
        "geopackage_bytes": map_file.stat().st_size,
        "metrics": counts,
        "warning": "Not a safe-exit designation, traffic capacity, fire model, or evacuation result",
    }
    receipt_file.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=Path(__file__).resolve().parents[1] / "data")
    parser.add_argument("--offline", action="store_true", help="Forbid downloads, use saved GraphML snapshot")
    parser.add_argument("--overpass-url", help="Alternate HTTPS Overpass endpoint, only used for a new fetch")
    args = parser.parse_args()
    print(json.dumps(build(args.data_root, offline=args.offline, overpass_url=args.overpass_url), indent=2))


if __name__ == "__main__":
    main()
