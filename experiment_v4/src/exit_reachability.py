"""Topological access to explicitly designated exits on a directed road graph.

No real-world exits, fire arrival, road closures, or population are selected
here. This policy-neutral kernel operates on synthetic graphs or caller-provided
node/edge failure sets; it is not an evacuation safety or travel-time model.
"""

from __future__ import annotations

from collections import deque
from collections.abc import Hashable, Iterable
from dataclasses import dataclass

import networkx as nx

EdgeId = tuple[Hashable, Hashable, Hashable]


@dataclass(frozen=True)
class ExitReachability:
    """Fixed-baseline, unweighted origin-node access for a failure snapshot.

    preexisting_isolated and newly_isolated are disjoint. isolated includes
    both, including origin nodes that failed. failed_origins may overlap
    either isolation category. None retention means no origin could reach
    an exit even in the intact network.
    """

    baseline_reachable: frozenset[Hashable]
    preexisting_isolated: frozenset[Hashable]
    reachable: frozenset[Hashable]
    isolated: frozenset[Hashable]
    newly_isolated: frozenset[Hashable]
    failed_origins: frozenset[Hashable]
    surviving_exits: frozenset[Hashable]
    retention: float | None


def _reverse_accessible(
    graph: nx.MultiDiGraph,
    exits: frozenset[Hashable],
    failed_nodes: frozenset[Hashable],
    failed_edges: frozenset[EdgeId],
) -> set[Hashable]:
    """Walk predecessors of usable exits; do not copy or alter the network."""
    reachable: set[Hashable] = set(exits - failed_nodes)
    queue = deque(reachable)
    while queue:
        destination = queue.popleft()
        for predecessor, keys in graph.pred[destination].items():
            if predecessor in reachable or predecessor in failed_nodes:
                continue
            if any((predecessor, destination, key) not in failed_edges for key in keys):
                reachable.add(predecessor)
                queue.append(predecessor)
    return reachable


def directed_exit_reachable_nodes(
    graph: nx.MultiDiGraph,
    exits: Iterable[Hashable],
    *,
    failed_nodes: Iterable[Hashable] = (),
    failed_edges: Iterable[EdgeId] = (),
) -> frozenset[Hashable]:
    """Return every graph node with a directed path to a surviving exit.

    This lower-level primitive lets an ensemble cache the intact-network
    reachable set once and evaluate only distinct cumulative failure masks.
    It has the same topology-only interpretation as
    :func:`directed_exit_reachability` and never mutates ``graph``.
    """
    if not isinstance(graph, nx.MultiDiGraph):
        raise TypeError("A directed MultiDiGraph is required; do not use weak connectivity")
    exit_set = frozenset(exits)
    if not exit_set:
        raise ValueError("At least one explicit exit node is required")
    failed_node_set = frozenset(failed_nodes)
    failed_edge_set = frozenset(failed_edges)
    for label, nodes in (("exit", exit_set), ("failed", failed_node_set)):
        missing = nodes.difference(graph)
        if missing:
            raise ValueError(f"Unknown {label} nodes: {missing!r}")
    for edge in failed_edge_set:
        if not isinstance(edge, tuple) or len(edge) != 3 or not graph.has_edge(*edge):
            raise ValueError(f"Unknown directed edge (u, v, key): {edge!r}")
    return frozenset(_reverse_accessible(graph, exit_set, failed_node_set, failed_edge_set))


def directed_exit_reachability(
    graph: nx.MultiDiGraph,
    origins: Iterable[Hashable],
    exits: Iterable[Hashable],
    *,
    failed_nodes: Iterable[Hashable] = (),
    failed_edges: Iterable[EdgeId] = (),
) -> ExitReachability:
    """Evaluate directed reachability to caller-defined, currently usable exits.

    Baseline access is calculated from this graph and the same exits without
    failures. The retention denominator remains fixed when origins, exits or
    road arcs fail. A returned path/access status never certifies fire safety.
    """
    if not isinstance(graph, nx.MultiDiGraph):
        raise TypeError("A directed MultiDiGraph is required; do not use weak connectivity")
    origin_list = tuple(origins)
    if len(origin_list) != len(set(origin_list)):
        raise ValueError("Duplicate origin nodes are not allowed")
    origin_set = frozenset(origin_list)
    exit_set = frozenset(exits)
    if not exit_set:
        raise ValueError("At least one explicit exit node is required")
    failed_node_set = frozenset(failed_nodes)
    failed_edge_set = frozenset(failed_edges)

    for label, nodes in (
        ("origin", origin_set), ("exit", exit_set), ("failed", failed_node_set),
    ):
        missing = nodes.difference(graph)
        if missing:
            raise ValueError(f"Unknown {label} nodes: {missing!r}")
    for edge in failed_edge_set:
        if not isinstance(edge, tuple) or len(edge) != 3 or not graph.has_edge(*edge):
            raise ValueError(f"Unknown directed edge (u, v, key): {edge!r}")

    baseline_nodes = directed_exit_reachable_nodes(graph, exit_set)
    remaining_nodes = directed_exit_reachable_nodes(
        graph, exit_set, failed_nodes=failed_node_set, failed_edges=failed_edge_set
    )
    baseline = frozenset(origin_set.intersection(baseline_nodes))
    current = frozenset(origin_set.intersection(remaining_nodes))
    if not current.issubset(baseline):
        raise AssertionError("Failure-only network change cannot create a new exit path")

    return ExitReachability(
        baseline_reachable=baseline,
        preexisting_isolated=origin_set - baseline,
        reachable=current,
        isolated=origin_set - current,
        newly_isolated=baseline - current,
        failed_origins=origin_set.intersection(failed_node_set),
        surviving_exits=exit_set - failed_node_set,
        retention=len(current) / len(baseline) if baseline else None,
    )
