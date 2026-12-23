import unittest
from fractions import Fraction

from paretoedge.core import (
    all_colorings, bnb_epsilon, complete_bipartite, complete_graph,
    cost_point, cycle_graph, epsilon_factor, exact_front_epsilon,
    fractional_lp, front_dp_matching, front_with_witnesses, greedy_coloring,
    grid_graph, hypervolume, is_proper, kempe_component, kempe_neighbors,
    kempe_pareto_search, makespan_maxload_point, makespan_weighted_point,
    pareto_front, path_graph, petersen_graph, random_graph, star_graph,
    supported_points, verify_lp_certificate, weighted_sum_best,
)

COSTS = [(0, 12), (2, 7), (3, 3), (7, 2), (12, 0)]


class TestCensus(unittest.TestCase):
    def test_k5_colorings_count(self):
        n, edges = complete_graph(5)
        # 10 cạnh, mỗi màu là matching tối đa 2 cạnh, 5 màu: 5! * 3? đếm trực tiếp
        cols = all_colorings(n, edges, 5)
        self.assertTrue(all(is_proper(edges, c) for c in cols))
        self.assertEqual(len(cols), 720)

    def test_star_front_singleton(self):
        n, edges = star_graph(6)  # 5 cạnh đôi một kề: dùng đủ 5 màu
        cols = all_colorings(n, edges, 5)
        front, _ = front_with_witnesses(cols, lambda c: cost_point(c, COSTS))
        self.assertEqual(front, [(24, 24)])

    def test_path_front(self):
        n, edges = path_graph(4)
        front = front_dp_matching(n, edges, 5, COSTS)
        cols = all_colorings(n, edges, 5)
        census, _ = front_with_witnesses(cols, lambda c: cost_point(c, COSTS))
        self.assertEqual(front, census)

    def test_dp_matches_census_random(self):
        for seed in range(6):
            n, edges = random_graph(6, 0.5, seed)
            cols = all_colorings(n, edges, 5)
            census, _ = front_with_witnesses(
                cols, lambda c: cost_point(c, COSTS))
            self.assertEqual(front_dp_matching(n, edges, 5, COSTS), census)

    def test_dp_matches_census_grid(self):
        n, edges = grid_graph(3, 3)
        cols = all_colorings(n, edges, 5)
        census, _ = front_with_witnesses(cols, lambda c: cost_point(c, COSTS))
        self.assertEqual(front_dp_matching(n, edges, 5, COSTS), census)

    def test_bipartite_front(self):
        n, edges = complete_bipartite(3, 3)
        front = front_dp_matching(n, edges, 5, COSTS)
        self.assertTrue(front)
        self.assertEqual(front, pareto_front(front))


class TestParetoGeometry(unittest.TestCase):
    def test_supported_unsupported(self):
        front = [(0, 10), (4, 9), (5, 5), (9, 4), (10, 0)]
        sup = supported_points(front)
        self.assertIn((5, 5), sup)
        self.assertNotIn((4, 9), sup)
        self.assertNotIn((9, 4), sup)

    def test_weighted_sum_misses_unsupported(self):
        front = [(0, 10), (4, 9), (5, 5), (9, 4), (10, 0)]
        found = {weighted_sum_best(front, Fraction(k, 40)) for k in range(41)}
        self.assertNotIn((4, 9), found)
        self.assertNotIn((9, 4), found)
        self.assertTrue(found <= set(supported_points(front)))

    def test_hypervolume_exact(self):
        front = [(1, 4), (2, 2), (4, 1)]
        # ref (5,5): (2-1)*(5-4) + (4-2)*(5-2) + (5-4)*(5-1) = 1+6+4
        self.assertEqual(hypervolume(front, (5, 5)), Fraction(11))

    def test_epsilon_factor(self):
        true = [(10, 10), (20, 5)]
        approx = [(11, 10), (20, 6)]
        self.assertEqual(epsilon_factor(approx, true), Fraction(1, 5))
        self.assertEqual(epsilon_factor(true, true), Fraction(0))
        self.assertIsNone(epsilon_factor([(1, 1)], [(0, 5)]))

    def test_front_sorted_nondominated(self):
        pts = [(3, 3), (1, 5), (2, 4), (4, 1), (2, 6), (5, 5)]
        self.assertEqual(pareto_front(pts), [(1, 5), (2, 4), (3, 3), (4, 1)])


class TestMakespanModels(unittest.TestCase):
    def test_points(self):
        col = (0, 1, 0, 2)
        w = [5, 1, 3, 2]
        self.assertEqual(makespan_weighted_point(col, w), (3, 5))
        self.assertEqual(makespan_maxload_point(col, w), (3, 8))

    def test_extra_color_can_help_weighted(self):
        # sao 3 cạnh trọng số 9,1,1: makespan 3 bắt buộc, tổng cố định
        n, edges = star_graph(4)
        cols = all_colorings(n, edges, 4)
        front, _ = front_with_witnesses(
            cols, lambda c: makespan_weighted_point(c, [9, 1, 1]))
        self.assertEqual(len(front), 1)
        self.assertEqual(front[0][0], 3)


class TestKempe(unittest.TestCase):
    def test_neighbors_proper(self):
        n, edges = random_graph(6, 0.5, 3)
        start = greedy_coloring(n, edges, 5, COSTS)
        for nb in kempe_neighbors(edges, start, 5):
            self.assertTrue(is_proper(edges, nb))
            self.assertNotEqual(nb, start)

    def test_component_within_all_colorings(self):
        n, edges = cycle_graph(5)
        cols = set(all_colorings(n, edges, 4))
        start = next(iter(cols))
        comp, dist = kempe_component(edges, start, 4)
        self.assertTrue(comp <= cols)
        self.assertEqual(dist[start], 0)

    def test_kempe_search_recovers_front_small(self):
        n, edges = random_graph(6, 0.5, 3)
        front = front_dp_matching(n, edges, 5, COSTS)
        starts = [greedy_coloring(n, edges, 5, COSTS, Fraction(k, 2))
                  for k in range(3)]
        found, visited = kempe_pareto_search(edges, starts, 5, COSTS)
        self.assertEqual(found, front)
        self.assertGreater(visited, 0)


class TestLP(unittest.TestCase):
    def test_certificate_verifies(self):
        n, edges = random_graph(6, 0.5, 3)
        for lam in [Fraction(0), Fraction(1, 4), Fraction(1, 2),
                    Fraction(3, 4), Fraction(1)]:
            value, x, cert = fractional_lp(n, edges, 5, COSTS, lam)
            self.assertTrue(
                verify_lp_certificate(n, edges, 5, COSTS, lam, value, x, cert))

    def test_lp_lower_bounds_ip(self):
        n, edges = random_graph(6, 0.5, 4)
        cols = all_colorings(n, edges, 5)
        pts = [cost_point(c, COSTS) for c in cols]
        for k in range(5):
            lam = Fraction(k, 4)
            value, _, _ = fractional_lp(n, edges, 5, COSTS, lam)
            ip = min(lam * p[0] + (1 - lam) * p[1] for p in pts)
            self.assertLessEqual(value, ip)

    def test_tampered_certificate_rejected(self):
        n, edges = random_graph(6, 0.5, 3)
        lam = Fraction(1, 2)
        value, x, (u_of, s_of) = fractional_lp(n, edges, 5, COSTS, lam)
        bad_u = list(u_of)
        bad_u[0] += 1
        self.assertFalse(verify_lp_certificate(
            n, edges, 5, COSTS, lam, value, x, (bad_u, s_of)))


class TestBnB(unittest.TestCase):
    def test_epsilon_front_matches_dp(self):
        for seed in range(4):
            n, edges = random_graph(6, 0.5, seed)
            front, nodes = exact_front_epsilon(n, edges, 5, COSTS)
            self.assertEqual(front, front_dp_matching(n, edges, 5, COSTS))
            self.assertGreater(nodes, 0)

    def test_bnb_bound_infeasible(self):
        n, edges = complete_graph(5)
        point, col, nodes, proof = bnb_epsilon(n, edges, 5, COSTS, 0)
        self.assertIsNone(point)
        self.assertTrue(proof)

    def test_bnb_witness_proper_and_within_bound(self):
        n, edges = random_graph(6, 0.5, 3)
        point, col, nodes, proof = bnb_epsilon(n, edges, 5, COSTS, 36)
        self.assertTrue(is_proper(edges, col))
        self.assertLessEqual(point[0], 36)
        self.assertEqual(point, cost_point(col, COSTS))


if __name__ == "__main__":
    unittest.main()
