import math
import unittest

from rqmc import CASES, estimate, generator, point_stream, radical_inverse


class RQMCTests(unittest.TestCase):
    def test_radical_inverse_known_digits(self):
        self.assertEqual([radical_inverse(i, 2) for i in range(5)], [0, .5, .25, .75, .125])
        self.assertAlmostEqual(radical_inverse(5, 3), 7/9)

    def test_shift_coordinates_and_seed_namespacing(self):
        shift = generator(17, 'shift-halton', 0)
        expected = [(shift.random()+x)%1 for x in (.5, 1/3, .2)]
        pts = point_stream('shift-halton', 3, generator(17, 'shift-halton', 0))
        self.assertEqual(next(pts), tuple(expected))
        other = point_stream('shift-halton', 3, generator(17, 'shift-halton', 1))
        self.assertNotEqual(next(other), tuple(expected))

    def test_equal_accounting_and_replicate_uncertainty(self):
        f = lambda x: x[0]
        for method in ('iid', 'shift-halton'):
            calls = []
            s = estimate(lambda x: calls.append(x) or f(x), d=2, n=2, r=3, seed=1, method=method)
            self.assertEqual((len(calls), s.calls), (6, 6))
            means = [sum(f(t) for t in calls[i:i+2])/2 for i in (0, 2, 4)]
            mu = sum(means)/3
            wanted = math.sqrt(sum((z-mu)**2 for z in means)/(2*3))
            self.assertAlmostEqual(s.replicate_se, wanted)
            self.assertAlmostEqual(s.estimate, mu)

    def test_two_analytic_integrals_several_dimensions(self):
        for d in (1, 3, 5):
            for name in ('product', 'squares'):
                f, ref = CASES[name]
                s = estimate(f, d=d, n=512, r=6, seed=17, method='shift-halton')
                self.assertLess(abs(s.estimate/ref(d)-1), .015)

    def test_counterexample_zero_spread_does_not_mean_exact(self):
        f, ref = CASES['rare-box']
        s = estimate(f, d=12, n=32, r=4, seed=17, method='shift-halton')
        self.assertEqual((s.estimate, s.replicate_se), (0, 0))
        self.assertGreater(ref(12), 0)

    def test_invalid_or_nonfinite(self):
        for opts in [dict(d=0), dict(d=17), dict(r=1), dict(n=0), dict(method='???')]:
            with self.assertRaises(ValueError):
                estimate(sum, **(dict(d=1,n=3,r=2,seed=0,method='iid') | opts))
        with self.assertRaises(ValueError):
            estimate(lambda _: math.nan, d=1, n=2, r=3, seed=0, method='iid')
