"""Inspect true errors and sample costs on nested, equally spaced rules."""
import argparse
import math
from dataclasses import dataclass
from itertools import pairwise
from operator import gt, lt

from quadrature import EXAMPLES, _check_n


@dataclass(frozen=True)
class Row:
    n: int
    new_samples: int
    unique_samples: int
    trapezoid: float
    simpson: float


def nested_rules(f, a, b, n=8, levels=4):
    """Reuse old point values exactly, not by a floating-point coordinate lookup."""
    _check_n(n, even=True)
    _check_n(levels)
    if not math.isfinite(a) or not math.isfinite(b):
        raise ValueError("interval bounds must be finite")
    if a == b:
        for _ in range(levels):
            yield Row(n, 0, 0, 0.0, 0.0)
            n *= 2
        return

    before = lt if a < b else gt
    span = b - a
    xs = [a] + [a + span * (i/n) for i in range(1, n)] + [b]
    for level in range(levels):
        if level:
            old_xs, old_y = xs, y
            n *= 2
            xs = [old_xs[i//2] if i % 2 == 0 else a + span * (i/n)
                  for i in range(n+1)]
        # Every midpoint must lie strictly between its two represented neighbors.
        # Check the entire level before any new callback, even if a late node fails.
        if not all(before(left, right) for left, right in pairwise(xs)):
            raise ValueError(f"grid at n={n} does not have distinct, ordered sample points")
        if level:
            y = [old_y[i//2] if i % 2 == 0 else f(x) for i, x in enumerate(xs)]
        else:
            y = [f(x) for x in xs]
        if not all(map(math.isfinite, y)):
            raise ValueError("nonfinite sample")
        h = span/n
        ends = y[0] + y[-1]
        even = math.fsum(y[2:-1:2])
        odd = math.fsum(y[1:-1:2])
        yield Row(n, n//2 if level else n+1, n+1,
                  h*(ends/2 + even + odd), h/3*(ends + 2*even + 4*odd))


def main(argv=None):
    examples = dict(EXAMPLES, alias=(lambda x: math.cos(math.tau*16*x), 0., 1., 0.))
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--function', choices=examples, default='sine')
    p.add_argument('--n', type=int, default=8)
    p.add_argument('--levels', type=int, default=4)
    args = p.parse_args(argv)
    f, a, b, exact = examples[args.function]
    if args.levels < 1 or args.n < 1 or args.levels > 21 or args.n * 2**(args.levels-1) > 2**20:
        p.error('use positive n, levels and no more than 2^20 final intervals')
    print(f'{args.function} on [{a:g}, {b:g}]; reference {exact:.12g}')
    print('     n    new   total      trapezoid       abs err        Simpson       abs err')
    try:
        for r in nested_rules(f, a, b, args.n, args.levels):
            print(f'{r.n:6d} {r.new_samples:6d} {r.unique_samples:7d} '
                  f'{r.trapezoid:14.8g} {abs(r.trapezoid-exact):13.6g} '
                  f'{r.simpson:14.8g} {abs(r.simpson-exact):13.6g}')
    except ValueError as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
