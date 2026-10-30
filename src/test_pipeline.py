"""Small deterministic tests for scientific invariants: python -m unittest src.test_pipeline."""
import unittest

import geopandas as gpd
import networkx as nx
import numpy as np
import osmnx as ox
import shapely
from scipy.sparse import csr_matrix

from .network import distance_matrix, sparse_graph, internal_network_frames
from .simulate import ignition_seed, metrics
from .study_grid import area_weighted, square_units


class RoutingTests(unittest.TestCase):
    def fixture(self):
        nodes = gpd.GeoDataFrame({"geometry": shapely.points([0, 10, 10, 20], [0, 0, 10, 0])}, crs=26910)
        # Primary 0 -> 1 -> 3 length 20; detour 0 -> 2 -> 3 length 30.
        uv = [(0, 1, 10), (1, 3, 10), (0, 2, 15), (2, 3, 15), (0, 1, 100)]
        edges = gpd.GeoDataFrame([{"u": u, "v": v, "length": d,
                                  "geometry": shapely.LineString([nodes.geometry[u], nodes.geometry[v]])}
                                 for u, v, d in uv], crs=26910)
        return nodes, edges

    def test_directed_parallel_detour_and_disconnection(self):
        n, e = self.fixture()
        a, _ = sparse_graph(n, e)
        d0 = distance_matrix(a, [0], [3])
        self.assertEqual(d0[0, 0], 20)
        self.assertTrue(np.isinf(distance_matrix(a, [3], [0])[0, 0]))
        blocked = np.array([True, False, False, False, True])
        a, _ = sparse_graph(n, e, failed_edges=blocked)
        dt = distance_matrix(a, [0], [3])
        c, efficiency, _, _ = metrics(d0, dt)
        self.assertEqual(c, 1)
        self.assertAlmostEqual(efficiency, 2 / 3)
        blocked[2] = True
        a, _ = sparse_graph(n, e, failed_edges=blocked)
        self.assertEqual(metrics(d0, distance_matrix(a, [0], [3]))[:2], (0, 0))

    def test_fixed_denominator_excludes_only_baseline_unreachable(self):
        d0 = np.array([[10., 20., np.inf]])
        dt = np.array([[20., np.inf, np.inf]])
        self.assertEqual(metrics(d0, dt), (0.5, 0.25, 2, 1))

    def test_road_midsection_burns_without_endpoints(self):
        road = shapely.LineString([(-100, 0), (100, 0)])
        ignition = shapely.Point(0, 0)
        self.assertLessEqual(road.distance(ignition), 10)
        self.assertTrue(all(shapely.Point(p).distance(ignition) > 10 for p in road.coords))

    def test_seed_stable_and_independent(self):
        self.assertEqual(ignition_seed(1, "060010001001", 3), ignition_seed(1, "060010001001", 3))
        self.assertNotEqual(ignition_seed(1, "060010001001", 3), ignition_seed(1, "060010001001", 4))
        self.assertNotEqual(ignition_seed(1, "060010001001", 3), ignition_seed(1, "060010001002", 3))

    def test_removed_node_breaks_incident_roads(self):
        n, e = self.fixture()
        a, _ = sparse_graph(n, e, failed_nodes=np.array([False, True, True, False]))
        self.assertTrue(np.isinf(distance_matrix(a, [0], [3])[0, 0]))

    def test_topological_intersection_merge_keeps_direction_and_geometry(self):
        g = nx.MultiDiGraph(crs="EPSG:26910", simplified=True)
        coordinates = {0: (-100, 0), 1: (0, 0), 2: (8, 0), 3: (108, 0), 4: (0, 100), 5: (8, -100)}
        for k, (x, y) in coordinates.items():
            g.add_node(k, x=x, y=y)
        for u, v in [(0, 1), (1, 2), (2, 3), (4, 1), (2, 5)]:
            line = shapely.LineString([coordinates[u], coordinates[v]])
            g.add_edge(u, v, length=line.length, geometry=line, osmid=100 + u * 10 + v)
        for n, count in ox.stats.count_streets_per_node(g).items():
            g.nodes[n]["street_count"] = count
        merged = ox.consolidate_intersections(g, tolerance=5, rebuild_graph=True, dead_ends=True)
        source = next(n for n, d in merged.nodes(data=True) if d["x"] == -100)
        sink = next(n for n, d in merged.nodes(data=True) if d["x"] == 108)
        self.assertEqual(len(merged), 5)
        self.assertTrue(nx.has_path(merged, source, sink))
        self.assertFalse(nx.has_path(merged, sink, source))
        self.assertTrue(all(d.get("geometry") is not None for *_, d in merged.edges(data=True)))

    def test_no_baseline_od_is_missing(self):
        self.assertTrue(np.isnan(metrics(np.array([[np.inf]]), np.array([[np.inf]]))[0]))

    def test_self_od_does_not_contribute(self):
        baseline = np.array([[0., 10.], [np.inf, 0.]])
        current = np.array([[0., np.inf], [np.inf, 0.]])
        self.assertEqual(metrics(baseline, current), (0, 0, 1, 0))

    def test_area_weighting_is_not_unweighted_mean(self):
        value, coverage = area_weighted([100, 300], [1, 3])
        self.assertEqual(value, 250)
        self.assertEqual(coverage, 1)
        value, coverage = area_weighted([100, np.nan], [1, 3])
        self.assertEqual(value, 100)
        self.assertEqual(coverage, .25)

    def test_boundary_units_remain_full_squares(self):
        units = square_units(shapely.box(100, 100, 1600, 1600))
        self.assertEqual(len(units), 4)
        for unit in units:
            self.assertEqual(unit['geometry'].area, 1500**2)
            x0,y0,x1,y1 = unit['geometry'].bounds
            self.assertEqual((x1-x0,y1-y0),(1500,1500))

    def test_paths_cannot_leave_and_reenter_square(self):
        n = gpd.GeoDataFrame({'x':[2,8,5], 'y':[2,2,8],
                             'is_intersection':[True,True,True]},
                            geometry=shapely.points([2,8,5],[2,2,8]), crs=26910)
        e = gpd.GeoDataFrame([
            {'u':0,'v':1,'key':0,'length':20.,'geometry':shapely.LineString([(2,2),(5,-2),(8,2)])},
            {'u':1,'v':2,'key':0,'length':7.,'geometry':shapely.LineString([(8,2),(5,8)])}
        ],crs=26910).set_index(['u','v','key'])
        nodes, edges = internal_network_frames(shapely.box(0,0,10,10),n,e)
        self.assertEqual(len(nodes),3)  # isolated origin 0 must not disappear
        self.assertEqual(len(edges),1)
        a,lookup = sparse_graph(nodes,edges)
        self.assertTrue(np.isinf(distance_matrix(a,[lookup[0]],[lookup[1]])[0,0]))
        self.assertEqual(distance_matrix(a,[lookup[1]],[lookup[2]])[0,0],7)
        self.assertTrue(nodes.is_origin.equals(nodes.is_destination))


if __name__ == "__main__":
    unittest.main()
