import math
import unittest

from convergence import nested_rules
from quadrature import simpson, trapezoidal


class NestedTests(unittest.TestCase):
    def test_matches_independent_rules_at_each_level(self):
        for row in nested_rules(math.exp, 1., -1., 6, 5):
            self.assertAlmostEqual(row.trapezoid, trapezoidal(math.exp, 1, -1, row.n))
            self.assertAlmostEqual(row.simpson, simpson(math.exp, 1, -1, row.n))

    def test_call_budget_counts(self):
        samples = []
        rows = list(nested_rules(lambda x: samples.append(x) or x, 0, 1, 8, 4))
        self.assertEqual([r.new_samples for r in rows], [9, 8, 16, 32])
        self.assertEqual(len(samples), sum(r.new_samples for r in rows))
        self.assertEqual(len(samples), len(set(samples)))
        self.assertEqual(rows[-1].unique_samples, len(samples))

    def test_alias_without_error_warning_from_refinement(self):
        rows = list(nested_rules(lambda x: math.cos(16*math.tau*x), 0, 1, 8, 4))
        for r in rows[:2]:
            self.assertAlmostEqual(r.trapezoid, 1)
            self.assertAlmostEqual(r.simpson, 1)
        self.assertAlmostEqual(rows[-1].simpson, 0, places=12)

    def test_ulp_collapse_on_refinement_does_not_repeat_evaluations(self):
        a = float(2**53)
        for left, right in [(a, a + 4), (a + 4, a)]:
            with self.subTest(left=left, right=right):
                calls = []
                rows = nested_rules(lambda x: calls.append(x) or 1., left, right, 2, 2)
                first = next(rows)
                self.assertEqual((first.new_samples, first.unique_samples), (3, 3))
                self.assertEqual(first.trapezoid, right - left)
                self.assertEqual(len(set(calls)), 3)
                with self.assertRaisesRegex(ValueError, 'distinct'):
                    next(rows)
                self.assertEqual(len(calls), 3)

    def test_initial_collapsed_grid_never_calls_integrand(self):
        a = float(2**53)
        calls = []
        with self.assertRaisesRegex(ValueError, 'distinct'):
            list(nested_rules(lambda x: calls.append(x) or 1., a, a + 4, 4, 1))
        self.assertEqual(calls, [])

    def test_later_bad_midpoint_refuses_entire_level_before_sampling(self):
        # The first new midpoint is representable. The second rounds onto an old node.
        a = float(2**53)
        calls = []
        rows = nested_rules(lambda x: calls.append(x) or 1., a - 2, a + 2, 2, 2)
        self.assertEqual(next(rows).unique_samples, 3)
        with self.assertRaisesRegex(ValueError, 'distinct'):
            next(rows)
        self.assertEqual(calls, [a - 2, a, a + 2])

    def test_large_but_distinct_grid_is_not_refused(self):
        a = float(2**53)
        for left, right in [(a, a + 8), (a + 8, a), (0., 4.)]:
            with self.subTest(left=left, right=right):
                calls = []
                rows = list(nested_rules(lambda x: calls.append(x) or 1., left, right, 2, 2))
                self.assertEqual([r.unique_samples for r in rows], [3, 5])
                self.assertEqual(len(calls), len(set(calls)))
                self.assertEqual(rows[-1].trapezoid, right - left)
                self.assertAlmostEqual(rows[-1].simpson, right - left)

    def test_zero_interval_has_zero_area_and_no_samples(self):
        def unexpected(_):
            self.fail("A zero-length interval does not need function values.")
        rows = list(nested_rules(unexpected, -3.0, -3.0, 2, 3))
        self.assertEqual([r.n for r in rows], [2, 4, 8])
        for r in rows:
            self.assertEqual((r.new_samples, r.unique_samples, r.trapezoid, r.simpson),
                             (0, 0, 0., 0.))

    def test_nonfinite_bounds_are_not_zero_length_intervals(self):
        for a, b in [(math.inf, math.inf), (0., math.nan)]:
            with self.subTest(a=a, b=b), self.assertRaisesRegex(ValueError, 'finite'):
                list(nested_rules(lambda _: self.fail("unexpected sample"), a, b))

    def test_bad_input(self):
        for n, levels in [(3, 1), (8, 0)]:
            with self.assertRaises(ValueError):
                list(nested_rules(math.sin, 0, 1, n, levels))
        with self.assertRaises(ValueError):
            list(nested_rules(lambda x: math.nan, 0, 1))
