# Adaptive Gauss–Kronrod

How much can two embedded quadrature formulas agree on and still miss? [This finite-interval implementation](adaptive.py) evaluates a 7-point Gauss rule and a 15-point Kronrod rule on the same 15 samples. It bisects the leaf with the largest local discrepancy.

```sh
python adaptive.py --case kink
python adaptive.py --case kink --budget 15
python adaptive.py --case hidden
python -m unittest -v
```

The middle command deliberately exits with status 2: the requested tolerance was not reached. A full split costs 30 new calls. The report includes all 15 evaluations on the original panel even when it is discarded. Counts are function evaluations, not wall-clock costs.

**Why the indicator can be wrong.** The hidden case is a triangular bump centered at 0.1234 with half-width 0.0001 and height 1. Its integral is exactly 0.0001. All initial samples miss it, so both rules return zero, the indicator is zero, and the algorithm stops after 15 calls. If a known feature matters, split the interval around it instead of trusting this indicator.

**Method.** On each panel the indicator is the larger of the absolute rule difference and a floating-point floor (50 machine epsilons times the Kronrod estimate of the absolute integral). Indicators are added over the current partition. This is not a certified bound; this small implementation does not reproduce a full production integrator. `status=tolerance` refers to the indicator only. There is no relative tolerance, infinite-interval mapping, singularity treatment, or cache of values at unrelated nodes. Finite endpoints and function values are required. Reversing the limits negates the reported integral.

The [tests](test_adaptive.py) check both weight tables against analytic monomial moments, independent antiderivatives, failed and successful refinements, evaluation accounting, and the missed bump. The original fixed-grid tools remain available via `python convergence.py`. Standard Python 3.10+; [MIT license](LICENSE).
