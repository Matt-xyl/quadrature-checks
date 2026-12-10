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

    def test_bad_input(self):
        for n, levels in [(3, 1), (8, 0)]:
            with self.assertRaises(ValueError):
                list(nested_rules(math.sin, 0, 1, n, levels))
        with self.assertRaises(ValueError):
            list(nested_rules(lambda x: math.nan, 0, 1))
