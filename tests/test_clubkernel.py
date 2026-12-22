import random
import unittest
from collections import Counter

from clubkernel.core import (
    adjacency, bad_pairs, bridge_k2t_c5, bridge_star_cycle6,
    bridge_star_path, brute_min_deletions, cap_leaves,
    cap_leaves_conditional, cap_twins, complete_bipartite, cycle_graph,
    girth, greedy_ball, greedy_grow, grid_graph, heawood_graph, is_star,
    is_two_club, min_deletions_branch, min_deletions_dp,
    packing_lower_bound, path_graph, petersen_graph, random_graph,
    random_tree, reduced_core, remove_good_components, star_graph,
    windmill_graph,
)


class TestGirthAndClusters(unittest.TestCase):
    def test_girth_known(self):
        self.assertEqual(girth(*cycle_graph(5)), 5)
        self.assertEqual(girth(*cycle_graph(6)), 6)
        self.assertEqual(girth(*petersen_graph()), 5)
        self.assertEqual(girth(*heawood_graph()), 6)
        self.assertEqual(girth(*complete_bipartite(3, 3)), 4)
        self.assertEqual(girth(*windmill_graph(3)), 3)
        self.assertIsNone(girth(*path_graph(9)))
        self.assertIsNone(girth(*star_graph(9)))

    def test_two_club_examples(self):
        for fam in [cycle_graph(5), petersen_graph(), star_graph(9),
                    complete_bipartite(2, 8), windmill_graph(4)]:
            n, edges = fam
            self.assertTrue(is_two_club(adjacency(n, edges), (1 << n) - 1))
        for fam in [cycle_graph(6), path_graph(5), heawood_graph(),
                    grid_graph(3, 3)]:
            n, edges = fam
            self.assertFalse(is_two_club(adjacency(n, edges), (1 << n) - 1))


class TestSolvers(unittest.TestCase):
    def test_partition_reformulation_vs_brute(self):
        rng = random.Random(1)
        for _ in range(150):
            n = rng.randint(2, 8)
            _, edges = random_graph(n, 0.4, rng)
            self.assertEqual(min_deletions_dp(n, edges),
                             brute_min_deletions(n, edges))

    def test_branch_matches_dp(self):
        rng = random.Random(2)
        for _ in range(60):
            n = rng.randint(2, 11)
            _, edges = random_graph(n, rng.choice([0.2, 0.4, 0.6]), rng)
            self.assertEqual(min_deletions_branch(n, edges)[0],
                             min_deletions_dp(n, edges))

    def test_path_cycle_formulas(self):
        for n in range(2, 31):
            k, _ = min_deletions_branch(*path_graph(n))
            self.assertEqual(k, (n - 1) // 3)
        for n, expected in [(5, 0), (6, 2), (9, 3), (12, 4), (30, 10)]:
            self.assertEqual(min_deletions_branch(*cycle_graph(n))[0], expected)

    def test_named_families(self):
        self.assertEqual(min_deletions_dp(*petersen_graph()), 0)
        self.assertEqual(min_deletions_dp(*heawood_graph()), 11)
        self.assertEqual(min_deletions_dp(*complete_bipartite(3, 5)), 0)
        self.assertEqual(min_deletions_dp(*grid_graph(3, 3)), 5)
        self.assertEqual(min_deletions_dp(*grid_graph(4, 4)), 8)
        self.assertEqual(min_deletions_branch(*grid_graph(4, 5))[0], 13)


class TestCensusN6(unittest.TestCase):
    """One shared census pass over all 32768 graphs on 6 vertices."""

    @classmethod
    def setUpClass(cls):
        n = 6
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        cls.rows = []
        for bits in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if bits >> i & 1]
            cls.rows.append((edges, girth(n, edges), min_deletions_dp(n, edges)))

    def test_k_distribution_by_girth(self):
        cnt = Counter((g, k) for _, g, k in self.rows)
        self.assertEqual(cnt[(6, 2)], 60)          # only C6 + isolates
        self.assertEqual(sum(c for (g, _), c in cnt.items() if g == 5), 432)
        self.assertEqual(cnt[(5, 0)], 72)
        self.assertEqual(max(k for _, _, k in self.rows), 2)

    def test_girth_at_least_six_cluster_is_star(self):
        # Theorem (proved in README): a diameter-<=2 connected graph of
        # girth >= 6 or acyclic is a star.  Census check on n=6.
        for edges, g, _ in self.rows:
            if is_two_club(adjacency(6, edges), (1 << 6) - 1):
                if g is None or g >= 6:
                    self.assertTrue(is_star(6, edges))
                self.assertNotIn(g, (5, 6))  # no girth-5/6 2-club on 6 verts

    def test_leaf_cap_rules(self):
        for rule, expect_mismatch in [
            (lambda e: cap_leaves(6, e, 1), True),
            (lambda e: cap_leaves(6, e, 2), False),
            (lambda e: cap_leaves_conditional(6, e), False),
        ]:
            mismatches = 0
            for edges, _, k in self.rows:
                n2, e2 = rule(edges)
                if n2 < 6 and min_deletions_dp(n2, e2) != k:
                    mismatches += 1
            if expect_mismatch:
                self.assertGreater(mismatches, 0)
            else:
                self.assertEqual(mismatches, 0)

    def test_leaf_cap1_counterexample(self):
        edges = [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3)]
        self.assertEqual(min_deletions_dp(6, edges), 2)
        n2, e2 = cap_leaves(6, edges, 1)
        self.assertEqual(min_deletions_dp(n2, e2), 1)


class TestBridgeMassAndCore(unittest.TestCase):
    def test_k_constant_n_arbitrary(self):
        for t in [1, 3, 6, 10, 20]:
            n, edges = bridge_star_path(t)
            self.assertIsNone(girth(n, edges))
            self.assertEqual(min_deletions_branch(n, edges)[0], 1)
        for t in [1, 3, 6, 9, 18]:
            n, edges = bridge_star_cycle6(t)
            self.assertEqual(girth(n, edges), 6)
            self.assertEqual(min_deletions_branch(n, edges)[0], 3)
        for t in [2, 4, 7, 14]:
            n, edges = bridge_k2t_c5(t)
            self.assertEqual(girth(n, edges), 4)
            self.assertEqual(min_deletions_branch(n, edges)[0], 2)

    def test_reduced_core_meets_kernel_bounds_on_bridge_families(self):
        # Abstract's girth>=6 kernel: <= 6k vertices, <= 5k edges.
        # Our reconstructed core (good components + conditional leaf cap)
        # meets both bounds on these families, raw graphs do not.
        for fam, k in [(bridge_star_path, 1), (bridge_star_cycle6, 3)]:
            for t in [6, 12, 20]:
                n, edges = fam(t)
                cn, cedges = reduced_core(n, edges)
                self.assertLessEqual(cn, 6 * k)
                self.assertLessEqual(len(cedges), 5 * k)
                self.assertEqual(min_deletions_branch(cn, cedges)[0], k)

    def test_remove_good_components_preserves_k(self):
        rng = random.Random(4)
        for _ in range(80):
            n = rng.randint(4, 11)
            _, edges = random_graph(n, 0.3, rng)
            n2, e2 = remove_good_components(n, edges)
            self.assertEqual(min_deletions_dp(n2, e2),
                             min_deletions_dp(n, edges))


class TestTwins(unittest.TestCase):
    def test_false_twin_cap2_counterexample(self):
        # Found by planted-twin search: capping false twins at 2 (or true
        # twins at 2) can strictly decrease k*, so those rules are unsound.
        edges = [(0, 7), (1, 3), (1, 5), (1, 6), (1, 7), (2, 3), (2, 4),
                 (2, 5), (2, 7), (3, 6), (4, 6), (4, 7), (5, 7), (7, 8),
                 (7, 9)]
        self.assertEqual(min_deletions_dp(10, edges), 3)
        n2, e2 = cap_twins(10, edges, 2, closed=False)
        self.assertEqual(min_deletions_dp(n2, e2), 2)


class TestBoundsAndGreedy(unittest.TestCase):
    def test_packing_lb_and_greedy_sandwich(self):
        rng = random.Random(7)
        for _ in range(60):
            n = rng.randint(6, 12)
            _, edges = random_graph(n, rng.choice([0.2, 0.35, 0.5]), rng)
            k = min_deletions_dp(n, edges)
            self.assertLessEqual(packing_lower_bound(n, edges), k)
            self.assertLessEqual(k, greedy_ball(n, edges)[0])
            self.assertLessEqual(k, greedy_grow(n, edges)[0])

    def test_bad_pairs_must_separate(self):
        # Path P7: pairs at distance >= 3 exist; k* = 2.
        n, edges = path_graph(7)
        self.assertTrue(bad_pairs(n, edges))
        self.assertEqual(min_deletions_dp(n, edges), 2)
        # A 2-club has no bad pairs.
        n, edges = petersen_graph()
        self.assertEqual(bad_pairs(n, edges), [])

    def test_greedy_ball_can_be_far_off_dense(self):
        # Complete bipartite K_{2,8} is already a 2-club (k*=0) but the
        # ball greedy around a degree-8 vertex leaves a singleton side
        # and cuts edges; grow greedy finds the optimum here.
        n, edges = complete_bipartite(2, 8)
        self.assertEqual(min_deletions_dp(n, edges), 0)
        self.assertGreater(greedy_ball(n, edges)[0], 0)
        self.assertEqual(greedy_grow(n, edges)[0], 0)


class TestRandomTrees(unittest.TestCase):
    def test_core_not_larger_and_k_preserved_sample(self):
        rng = random.Random(11)
        for _ in range(60):
            n, edges = random_tree(14, rng)
            cn, cedges = reduced_core(n, edges)
            self.assertLessEqual(cn, n)
            self.assertEqual(min_deletions_branch(cn, cedges)[0],
                             min_deletions_branch(n, edges)[0])


if __name__ == "__main__":
    unittest.main()
