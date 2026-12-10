"""Best-first finite-interval Gauss(7)-Kronrod(15) quadrature."""
import argparse
import heapq
import math
from dataclasses import dataclass

# Positive abscissas of the symmetric pair on [-1, 1], followed by zero.
NODES = (.9914553711208126, .9491079123427585, .8648644233597691,
         .7415311855993945, .5860872354676911, .4058451513773972,
         .2077849550078985, 0.)
KRONROD = (.02293532201052922, .06309209262997855, .1047900103222502,
           .1406532597155259, .1690047266392679, .1903505780647854,
           .2044329400752989, .2094821410847278)
GAUSS = (0., .1294849661688697, 0., .2797053914892767,
         0., .3818300505051189, 0., .4179591836734694)


@dataclass(frozen=True)
class Result:
    value: float
    indicator: float
    calls: int
    panels: int
    status: str


class SampleError(ValueError):
    def __init__(self, calls, x):
        self.calls = calls
        super().__init__(f'nonfinite or undefined function value at x={x!r} (call {calls})')


def integrate(f, a, b, *, atol=1e-9, budget=3015):
    """Absolute tolerance on a heuristic indicator, not a bound on integral error."""
    if not all(map(math.isfinite, (a, b, atol))) or atol <= 0:
        raise ValueError('endpoints must be finite; atol must be finite and positive')
    if type(budget) is not int or budget < 15:
        raise ValueError('budget must allow at least a single 15-point panel')
    if a == b:
        return Result(0., 0., 0, 0, 'tolerance')
    sign = 1 if b > a else -1
    a, b = sorted((a, b))
    width = b-a
    if not math.isfinite(width):
        raise ValueError("interval width overflows")
    calls = 0

    def sample(x):
        nonlocal calls
        calls += 1
        try:
            y = float(f(x))
        except (ValueError, OverflowError, ZeroDivisionError) as exc:
            raise SampleError(calls, x) from exc
        if not math.isfinite(y):
            raise SampleError(calls, x)
        return y

    def panel(l, r):
        half = (r-l)/2
        mid = l+half
        y = [(sample(mid-z*half), sample(mid+z*half)) for z in NODES[:-1]]
        y.append((sample(mid),))
        def weighted(w, absolute=False):
            # Apply weights before addition; avoid overflow in a raw pair sum.
            return half * math.fsum(wi*(abs(v) if absolute else v)
                                    for wi, vs in zip(w, y) for v in vs)
        k, g, absolute = weighted(KRONROD), weighted(GAUSS), weighted(KRONROD, True)
        if not all(map(math.isfinite, (k, g, absolute))):
            raise OverflowError("quadrature estimate out of range")
        indicator = max(abs(k-g), 50*math.ulp(1.)*absolute)
        return -indicator, l, r, k

    leaves = [panel(a, b)]
    while True:
        err = math.fsum(-p[0] for p in leaves)
        if err <= atol:
            status = 'tolerance'
            break
        if calls+30 > budget:
            status = 'budget'
            break
        _, l, r, _ = leaves[0]
        mid = l+(r-l)/2
        if not l < mid < r:
            status = 'resolution'
            break
        heapq.heappop(leaves)
        for child in (panel(l, mid), panel(mid, r)):
            heapq.heappush(leaves, child)
    return Result(sign*math.fsum(p[3] for p in leaves), err, calls, len(leaves), status)


# The triangle lies strictly between initial quadrature nodes.
def hidden(x):
    return max(0., 1.-abs(x-.1234)/.0001)


CASES = {'kink': (lambda x: abs(x-.3), .29), 'smooth': (math.exp, math.expm1(1)),
         'hidden': (hidden, .0001)}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case', choices=CASES, default='kink')
    p.add_argument('--atol', type=float, default=1e-9)
    p.add_argument('--budget', type=int, default=3015)
    args = p.parse_args(argv)
    f, known = CASES[args.case]
    try:
        r = integrate(f, 0, 1, atol=args.atol, budget=args.budget)
    except (ValueError, OverflowError) as exc:
        p.error(str(exc))
    print(f'{args.case}: estimate={r.value:.12g} reference={known:.12g} '
          f'absolute_error={abs(r.value-known):.5g}')
    print(f'status={r.status} indicator={r.indicator:.5g} calls={r.calls} leaves={r.panels}')
    print('An embedded difference estimates sampled discrepancy, not a certified error bound.')
    return 0 if r.status == 'tolerance' else 2


if __name__ == '__main__':
    raise SystemExit(main())
