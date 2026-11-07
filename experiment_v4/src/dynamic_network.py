"""Snapshot centrality and robustness for the strict within-square road graph."""
import heapq
import math

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


def ratio(num, den):
    return num / den if den else np.nan


def centrality(u, v, cost, live, active, pop, sinks=()):
    """Weighted Brandes dependencies, retaining individual parallel arcs."""
    n = len(live)
    adjacency = [[] for _ in range(n)]
    for e in np.flatnonzero(active):
        adjacency[u[e]].append(e)
    nodes = np.zeros((2, n))
    edges = np.zeros((2, len(u)))
    served = 0.0
    for source in np.flatnonzero(live[:len(pop)]):
        distance = np.full(n, np.inf)
        count = np.zeros(n)
        predecessors = [[] for _ in range(n)]
        distance[source], count[source] = 0, 1
        queue, order = [(0, source)], []
        while queue:
            d, a = heapq.heappop(queue)
            if d != distance[a]:
                continue
            order.append(a)
            for e in adjacency[a]:
                b = v[e]
                trial = d + cost[e]
                if math.isclose(trial, distance[b], rel_tol=1e-12, abs_tol=1e-12):
                    count[b] += count[a]
                    predecessors[b].append(e)
                elif trial < distance[b]:
                    distance[b], count[b] = trial, count[a]
                    predecessors[b] = [e]
                    heapq.heappush(queue, (trial, b))
        demand = np.zeros(n)
        if len(sinks):
            best = distance[sinks].min()
            if not np.isfinite(best):
                continue
            nearest = sinks[np.isclose(distance[sinks], best, rtol=1e-12, atol=1e-12)]
            demand[nearest] = 1 / len(nearest)
            served += pop[source]
        else:
            demand[order] = 1
            demand[source] = 0
        dependency = np.zeros(n)
        weight = np.array([1, pop[source]])
        for b in reversed(order):
            for e in predecessors[b]:
                a = u[e]
                flow = count[a] / count[b] * (dependency[b] + demand[b])
                dependency[a] += flow
                edges[:, e] += flow * weight
            if b != source:
                nodes[:, b] += dependency[b] * weight
    return nodes, edges, served


def gini(values):
    if not len(values):
        return np.nan
    values = np.sort(values)
    total = values.sum()
    return (2 * np.arange(1, len(values)+1) @ values / total - len(values)-1) / len(values) if total else 0.


def degradation(u, v, live, active, pop, order, delete_nodes):
    live, active = live.copy(), active.copy()
    curve = []
    for i in range(len(order)+1):
        if i:
            removed = order[i-1]
            if delete_nodes:
                live[removed] = False
                active &= (u != removed) & (v != removed)
            else:
                active[removed] = False
        graph = csr_matrix((np.ones(active.sum()), (u[active], v[active])), shape=(len(pop),len(pop)))
        _, labels = connected_components(graph, directed=True, connection="strong")
        count = np.bincount(labels[live]).max(initial=0)
        people = np.bincount(labels[live], weights=pop[live]).max(initial=0)
        curve.append((count/len(pop), ratio(people,pop.sum())))
    return np.asarray(curve if len(order) else curve*2)


def edge_robustness(u, v, travel, pop):
    live = np.ones(len(pop),bool)
    active = np.ones(len(u),bool)
    _, bc, _ = centrality(u,v,travel,live,active,pop)
    degree = np.bincount(np.r_[u,v],minlength=len(pop))
    ids = np.arange(len(u))
    rng = np.random.default_rng(20261106)
    random = [rng.permutation(ids) for _ in range(20)]
    nd = ids[np.argsort(-(degree[u]+degree[v]),kind="stable")]
    result, records, cache = {}, [], {}
    for strategy in ("BC","RND","ND"):
        for w,weight in [(1,"population")]:
            orders = (random if strategy=="RND" else
                      [nd if strategy=="ND" else ids[np.argsort(-bc[w],kind="stable")]])
            values = []
            x = np.linspace(0,1,len(ids)+1 if len(ids) else 2)
            for repeat,order in enumerate(orders):
                key = order.tobytes()
                if key not in cache:
                    cache[key] = degradation(u,v,live,active,pop,order,False)
                curve = cache[key][:,w]
                values.append(curve)
                records.extend((strategy,weight,repeat,min(i,len(ids)),c,value)
                               for i,(c,value) in enumerate(zip(x,curve)))
            mean = np.mean(values,axis=0)
            if strategy=="RND":
                records.extend((strategy,weight,"mean",min(i,len(ids)),c,value)
                               for i,(c,value) in enumerate(zip(x,mean)))
            result[f"rb_edge_{strategy}_{weight}"] = np.trapezoid(mean,x)
    return result, records
