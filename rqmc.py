"""Compare shifted Halton and independent pseudorandom samples at equal cost."""
import argparse
import hashlib
import math
import random
import statistics
from dataclasses import dataclass

PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)


def radical_inverse(i, base):
    ans, factor = 0., 1./base
    while i:
        i, digit = divmod(i, base)
        ans += factor*digit
        factor /= base
    return ans


def generator(seed, method, replicate):
    key = f'quadrature-rqmc:v1:{seed}:{method}:{replicate}'.encode('ascii')
    return random.Random(int.from_bytes(hashlib.sha256(key).digest(), 'big'))


def point_stream(method, d, rng):
    if method == 'iid':
        while True:
            yield tuple(rng.random() for _ in range(d))
    elif method == 'shift-halton':
        shift = [rng.random() for _ in range(d)]
        i = 1
        while True:
            yield tuple((radical_inverse(i, p)+u) % 1. for p, u in zip(PRIMES, shift))
            i += 1
    else:
        raise ValueError('unknown method')


@dataclass(frozen=True)
class Summary:
    estimate: float
    replicate_se: float
    calls: int
    replicates: tuple


def estimate(f, *, d, n, r, seed, method):
    if type(d) is not int or not 1 <= d <= len(PRIMES):
        raise ValueError('dimension must be an integer between 1 and 16')
    if type(n) is not int or n < 1 or type(r) is not int or r < 2:
        raise ValueError('need >=1 point per replicate and >=2 replicates')
    if type(seed) is not int:
        raise ValueError('seed must be an integer')
    means = []
    for j in range(r):
        pts = point_stream(method, d, generator(seed, method, j))
        def samples():
            for _ in range(n):
                val = f(next(pts))
                if not math.isfinite(val):
                    raise ValueError('nonfinite sample')
                yield val
        means.append(math.fsum(samples()) / n)
    return Summary(statistics.fmean(means), statistics.stdev(means)/math.sqrt(r),
                   n*r, tuple(means))


CASES = {
    'product': (lambda x: math.prod(1.+t for t in x), lambda d: 1.5**d),
    'squares': (lambda x: math.fsum(t*t for t in x)/len(x), lambda d: 1/3),
    'rare-box': (lambda x: float(all(t < .25 for t in x)), lambda d: .25**d),
}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case', choices=CASES, default='product')
    p.add_argument('--dim', type=int, default=4)
    p.add_argument('--n', type=int, default=64, help='points per replicate at first level')
    p.add_argument('--levels', type=int, default=3)
    p.add_argument('--replicates', type=int, default=8)
    p.add_argument('--seed', type=int, default=17)
    args = p.parse_args(argv)
    if not 1 <= args.dim <= len(PRIMES) or not 1 <= args.levels <= 16:
        p.error('dimension or levels outside 1..16')
    if args.n <= 0 or args.replicates < 2 or args.n * 2**(args.levels-1)*args.replicates > 2**23:
        p.error('invalid sample plan: use >=1 point, >=2 replicates, <=2^23 calls per method/level')
    f, exact = CASES[args.case]
    truth = exact(args.dim)
    print(f'{args.case}: dimension={args.dim} reference={truth:.12g} seed={args.seed} '
          f'replicates={args.replicates}')
    print('method           n    calls        estimate       abs error    replicate SE')
    for k in range(args.levels):
        n = args.n*2**k
        for m in ('iid', 'shift-halton'):
            s = estimate(f, d=args.dim, n=n, r=args.replicates, seed=args.seed, method=m)
            print(f'{m:13} {n:4d} {s.calls:8d} {s.estimate:15.8g} '
                  f'{abs(s.estimate-truth):15.6g} {s.replicate_se:15.6g}')
    print('SE is computed across replicate means. Zero SE does not establish zero error.')


if __name__ == '__main__':
    main()
