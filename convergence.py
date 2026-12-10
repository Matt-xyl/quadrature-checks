"""Inspect true errors and sample costs on nested, equally spaced rules."""
import argparse
import math
from dataclasses import dataclass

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
    y = [f(a if i == 0 else b if i == n else a + (b-a)*(i/n)) for i in range(n+1)]
    for level in range(levels):
        if level:
            old = y
            n *= 2
            y = [old[i//2] if i % 2 == 0 else f(a + (b-a)*(i/n)) for i in range(n+1)]
        if not all(map(math.isfinite, y)):
            raise ValueError("nonfinite sample")
        h = (b-a)/n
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
