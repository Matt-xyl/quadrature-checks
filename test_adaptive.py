import math
import unittest

from adaptive import GAUSS, KRONROD, NODES, SampleError, hidden, integrate


class AdaptiveTests(unittest.TestCase):
    def test_embedded_rule_moments_against_antiderivative(self):
        for weights, degree in [(GAUSS, 13), (KRONROD, 23)]:
            for n in range(degree+1):
                q = sum(w*(z**n + (-z)**n) if z else w*0.**n
                        for z, w in zip(NODES, weights))
                self.assertAlmostEqual(q, (1-(-1)**(n+1))/(n+1), places=13)

    def test_analytic_values_and_orientation(self):
        for f, expected in [(lambda x: 0, 0), (lambda x: 4., 4.),
                            (lambda x: x**3, .25), (math.exp, math.expm1(1))]:
            for a, b, sign in [(0, 1, 1), (1, 0, -1)]:
                r = integrate(f, a, b)
                self.assertEqual(r.status, 'tolerance')
                self.assertAlmostEqual(r.value, sign*expected, places=13)

    def test_no_interval_no_calls(self):
        self.assertEqual(integrate(lambda _: self.fail(), 1, 1).calls, 0)

    def test_split_and_charge_discarded_parent_panels(self):
        visited = []
        r = integrate(lambda x: visited.append(x) or abs(x-.3), 0, 1, atol=1e-10)
        self.assertEqual(r.status, 'tolerance')
        self.assertLess(abs(r.value-.29), 1e-10)
        self.assertGreater(r.panels, 1)
        self.assertEqual(len(visited), r.calls)
        self.assertEqual(r.calls, (2*r.panels-1)*15)

    def test_usable_budget_and_no_partial_split(self):
        for budget, calls in [(15, 15), (44, 15), (45, 45)]:
            r = integrate(lambda x: abs(x-.3), 0, 1, atol=1e-14, budget=budget)
            self.assertEqual((r.status, r.calls), ('budget', calls))

    def test_nonfinite_sample_reports_inclusive_call_count(self):
        seen = []
        def f(x):
            seen.append(x)
            return math.nan if len(seen) == 9 else 1
        with self.assertRaises(SampleError) as e:
            integrate(f, 0, 1)
        self.assertEqual(e.exception.calls, len(seen))
        self.assertEqual(e.exception.calls, 9)

    def test_nonfinite_intervals_and_tolerance(self):
        for a, b, tol in [(0, 1, 0), (0, 1, math.nan), (0, math.inf, 1.)]:
            with self.assertRaises(ValueError):
                integrate(math.sin, a, b, atol=tol)

    def test_hidden_feature_is_a_counterexample(self):
        r = integrate(hidden, 0, 1)
        self.assertEqual((r.value, r.indicator, r.calls), (0., 0., 15))
        self.assertEqual(hidden(.1234), 1.)
