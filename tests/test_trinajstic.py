import itertools
import math
import unittest
from fractions import Fraction

from trinajstic_lab.core import (
    alpha_root, broom, census, centroid_branches, critical_exponent,
    degree_sequence, diameter, diff_profile, diff_profile_bruteforce,
    leaf_local_minima, leaf_moves, maximizers, minimizers, path,
    prufer_edges, rooted_trees, star, star_value, subdivided_star,
    double_broom, trinajstic, twin_hub, unrooted_trees,
    wang_counterexample_1, wang_counterexample_2,
)


class TestProfiles(unittest.TestCase):
    def test_fast_profile_matches_definition_unlabeled(self):
        for n in range(2, 11):
            for edges in unrooted_trees(n):
                self.assertEqual(
                    diff_profile(n, edges),
                    diff_profile_bruteforce(n, edges),
                )

    def test_fast_profile_matches_definition_labeled(self):
        for n in range(2, 8):
            for seq in itertools.product(range(n), repeat=n - 2):
                edges = prufer_edges(seq)
                self.assertEqual(
                    diff_profile(n, edges),
                    diff_profile_bruteforce(n, edges),
                )

    def test_star_profile_and_value(self):
        for n in range(3, 20):
            profile = diff_profile(n, star(n))
            self.assertEqual(profile[n - 2], n - 1)
            self.assertEqual(profile[0], (n - 1) * (n - 2) // 2)
            self.assertEqual(trinajstic(profile), (n - 1) * (n - 2) ** 2)
            self.assertEqual(star_value(n, 3), (n - 1) * (n - 2) ** 3)

    def test_profile_pair_count_and_max_diff(self):
        for n in range(3, 12):
            for edges, profile_tuple in census(n):
                profile = dict(profile_tuple)
                self.assertEqual(sum(profile.values()), n * (n - 1) // 2)
                self.assertLessEqual(max(profile), n - 2)

    def test_x_identity(self):
        # sum (n_u + n_0/2)(n_v + n_0/2) = n^3 (n-1)/8 - NT/4
        for n in range(3, 10):
            for edges in unrooted_trees(n):
                profile = diff_profile(n, edges)
                lhs = sum(
                    count * (Fraction(n * n - d * d, 4))
                    for d, count in profile.items()
                )
                rhs = Fraction(n ** 3 * (n - 1), 8) - Fraction(
                    trinajstic(profile), 4
                )
                self.assertEqual(lhs, rhs)


class TestEnumeration(unittest.TestCase):
    def test_unlabeled_counts(self):
        expected = [1, 1, 1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301, 3159]
        self.assertEqual(
            [len(unrooted_trees(n)) for n in range(1, 15)], expected
        )

    def test_rooted_counts(self):
        expected = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719]
        self.assertEqual(
            [len(rooted_trees(n)) for n in range(1, 11)], expected
        )

    def test_generated_edges_are_trees(self):
        for n in range(2, 13):
            for edges in unrooted_trees(n):
                self.assertEqual(len(edges), n - 1)
                self.assertEqual(sum(degree_sequence(n, edges)), 2 * (n - 1))


class TestMinimizers(unittest.TestCase):
    def test_minimum_values_3_to_14(self):
        expected = {
            3: 2, 4: 10, 5: 30, 6: 70, 7: 140, 8: 238, 9: 382,
            10: 574, 11: 810, 12: 1100, 13: 1452, 14: 1872,
        }
        for n, value in expected.items():
            best, mins, _ = minimizers(n)
            self.assertEqual(best, value)
            self.assertEqual(len(mins), 1, f"minimizer not unique at n={n}")

    def test_star_threshold_sharp(self):
        # n = 10: twin-hub beats the star by exactly 2
        best, mins, _ = minimizers(10)
        self.assertEqual(star_value(10) - best, 2)
        n, edges = twin_hub(3, 2)
        self.assertEqual(n, 10)
        self.assertEqual(trinajstic(diff_profile(n, edges)), best)
        # n >= 11: star is the unique minimizer (checked to 14)
        for n in range(11, 15):
            best, mins, _ = minimizers(n)
            self.assertEqual(best, star_value(n))
            self.assertEqual(degree_sequence(n, mins[0][1])[0], n - 1)

    def test_small_minimizer_shapes(self):
        for n in range(4, 8):  # path
            _, mins, _ = minimizers(n)
            self.assertEqual(diameter(n, mins[0][1]), n - 1)
        for n, (a, b) in [(8, (2, 2)), (9, (2, 3)), (10, (3, 2))]:
            best, _, _ = minimizers(n)
            nn, edges = twin_hub(a, b)
            self.assertEqual(nn, n)
            self.assertEqual(trinajstic(diff_profile(n, edges)), best)

    def test_alpha1_star_wins(self):
        # n = 4 tie between path and star; star unique from n = 5
        best, mins, _ = minimizers(4, alpha=1)
        self.assertEqual((best, len(mins)), (6, 2))
        for n in range(5, 13):
            best, mins, _ = minimizers(n, alpha=1)
            self.assertEqual(best, star_value(n, 1))
            self.assertEqual(len(mins), 1)

    def test_alpha3_star_loses(self):
        for n in range(8, 13):
            best, _, rows = minimizers(n, alpha=3)
            self.assertLess(best, star_value(n, 3))
            rank = 1 + sum(1 for r in rows if r[0] < star_value(n, 3))
            self.assertGreater(rank, 10)


class TestCriticalExponent(unittest.TestCase):
    def test_alpha4_is_one(self):
        root, edges, profile, (lo, hi) = critical_exponent(4)
        self.assertAlmostEqual(root, 1.0, places=9)
        self.assertLess(lo, 1)
        self.assertGreater(hi, 1)

    def test_alpha_n_ranges(self):
        for n in range(5, 11):
            root, _, _, _ = critical_exponent(n)
            self.assertTrue(1 < root < 2, (n, root))
        for n in range(11, 15):
            root, _, _, _ = critical_exponent(n)
            self.assertGreater(root, 2, (n, root))

    def test_alpha_n_values(self):
        expected = {
            5: 1.394955, 8: 1.798555, 10: 1.984903,
            11: 2.025674, 14: 2.179651,
        }
        for n, value in expected.items():
            root, _, _, (lo, hi) = critical_exponent(n)
            self.assertAlmostEqual(root, value, places=5)
            self.assertLessEqual(float(lo), root)
            self.assertLessEqual(root, float(hi))
            self.assertLess(hi - lo, Fraction(1, 100000))

    def test_competitor_is_twin_hub(self):
        for n, (a, b) in [(11, (3, 3)), (13, (4, 3)), (14, (4, 4))]:
            root, edges, profile, _ = critical_exponent(n)
            nn, twin = twin_hub(a, b)
            self.assertEqual(nn, n)
            self.assertEqual(
                dict(profile), dict(diff_profile(n, twin))
            )
            self.assertAlmostEqual(
                alpha_root(profile, n), root, places=9
            )

    def test_star_has_no_root(self):
        self.assertIsNone(alpha_root(diff_profile(9, star(9)), 9))


class TestLeafMoves(unittest.TestCase):
    def test_local_minima_counts(self):
        expected = {7: 4, 8: 4, 9: 5, 10: 6, 11: 7, 12: 8}
        for n, count in expected.items():
            self.assertEqual(len(leaf_local_minima(n)), count)

    def test_nonstar_local_minima_above_threshold(self):
        # Leaf-reattachment descent cannot prove the n >= 11 result:
        # non-star local minima persist.
        for n in range(11, 13):
            loc = leaf_local_minima(n)
            nonstar = [
                v for v, e, _ in loc
                if degree_sequence(n, e)[0] < n - 1
            ]
            self.assertGreaterEqual(len(nonstar), 5)
            self.assertTrue(all(v > star_value(n) for v in nonstar))

    def test_leaf_move_keeps_tree(self):
        n, edges = twin_hub(3, 3)
        for _, _, new in leaf_moves(n, edges):
            self.assertEqual(len(new), n - 1)
            self.assertEqual(sum(degree_sequence(n, new)), 2 * (n - 1))


class TestFamilies(unittest.TestCase):
    def test_twin_hub_grid_signs(self):
        # NT(twin_hub(a,b)) - NT(star), exact
        expected = {
            1: [-2, -6, -10, -10, 0, 28, 84],
            2: [0, -8, -14, -10, 14, 70, 172],
            3: [18, 6, -2, 6, 44, 128, 276],
        }
        for a, row in expected.items():
            for b, diff in enumerate(row):
                n, edges = twin_hub(a, b)
                self.assertEqual(
                    trinajstic(diff_profile(n, edges)) - star_value(n),
                    diff,
                )

    def test_path_and_subdivided_star(self):
        self.assertEqual(trinajstic(diff_profile(7, path(7))), 140)
        # one lengthened arm already loses to the star for n >= 11
        for n in range(11, 16):
            value = trinajstic(diff_profile(n, subdivided_star(n, 2)))
            self.assertGreater(value, star_value(n))

    def test_maximizer_is_spider_like(self):
        best, maxs, _ = maximizers(13)
        self.assertEqual(best, 4242)
        self.assertEqual(len(maxs), 1)
        # six arms of length 2
        edges = []
        nxt = 1
        for _ in range(6):
            edges.append((0, nxt)); edges.append((nxt, nxt + 1)); nxt += 2
        self.assertEqual(trinajstic(diff_profile(13, tuple(edges))), best)

    def test_centroid_branches_of_competitor(self):
        root, edges, profile, _ = critical_exponent(12)
        _, branches = centroid_branches(12, edges)
        self.assertLessEqual(max(branches), 6)


if __name__ == "__main__":
    unittest.main()


class TestWangCounterexamples(unittest.TestCase):
    def test_counterexample_1_balanced_double_star(self):
        for n in range(10, 31):
            before, after = wang_counterexample_1(n)
            self.assertGreater(after, before)
        self.assertEqual(wang_counterexample_1(10), (640, 696))

    def test_counterexample_2_double_broom_formula(self):
        for n in range(10, 31):
            before, after = wang_counterexample_2(n)
            a = -(-(n - 5) // 2)
            expected = 6 * a * a if n % 2 == 0 else 2 * a * (2 * a - 1)
            self.assertEqual(after - before, expected)
        self.assertEqual(wang_counterexample_2(11), (816, 846))

    def test_double_broom_notation(self):
        # minimizers of the paper: D(2,4,2), D(2,5,2), D(3,4,3)
        for (a, k, b), value in [
            ((2, 4, 2), 238), ((2, 5, 2), 382), ((3, 4, 3), 574),
        ]:
            n, edges = double_broom(a, k, b)
            self.assertEqual(trinajstic(diff_profile(n, edges)), value)
