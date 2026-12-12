# Numerical integration and sampling error

At 8 and 16 subintervals, the trapezoidal and Simpson rules both return 1 for a cosine whose integral is 0. Every sample lands on a crest. Refining the grid once gives the same wrong answer, so agreement alone cannot bound the error.

## Adaptive integration and randomized sampling

| Branch | Example result |
|---|---|
| [Adaptive Gauss-Kronrod](https://github.com/Matt-xyl/quadrature-checks/tree/variant/adaptive-kronrod) | A triangular bump with area 0.0001 falls between all 15 initial nodes; the embedded indicator and estimated integral are both zero. |
| [Randomized QMC](https://github.com/Matt-xyl/quadrature-checks/tree/variant/randomized-qmc) | On the 4-D product, 2,048 calls give errors of 0.0000555 (shifted Halton) and 0.0264 (independent pseudorandom), for seed 17 only. |

## Run the examples

Python 3.10 or later is sufficient. The examples use only the standard library.

```sh
python convergence.py --function alias --n 8 --levels 4
python convergence.py --function sine --n 8 --levels 4
python quadrature.py --function cubic --n 4
python -m unittest -v
```

## Sampling the wave

The alias case integrates `cos(2π · 16x)` on [0, 1]. The 16 full periods cancel exactly. In the last two rows, tiny residuals round to zero.

| Subintervals | New function calls | Total calls for both rules | Trapezoid | Simpson |
|---:|---:|---:|---:|---:|
| 8 | 9 | 9 | 1 | 1 |
| 16 | 8 | 17 | 1 | 1 |
| 32 | 16 | 33 | 0 | −1/3 |
| 64 | 32 | 65 | 0 | 0 |

[The nested sweep](convergence.py) saves each function value for reuse on finer grids. It measures error against the independently known integral. The difference between successive estimates answers a different question: how much did the answer move? Try `sine`, `square`, `cubic`, or `exponential` to see how sampling changes the estimates for other functions.

### When refinement runs out of floating-point coordinates

Between `float(2**53)` and `float(2**53) + 4.0`, binary64 represents only three numbers. Two intervals fit; four do not. Asking for four previously produced **five calls at three locations** and a table that counted five unique samples. The nested sweep now raises `ValueError` before evaluating a level with coincident or out-of-order nodes. Earlier valid rows remain available when iterating. The same check applies to reversed bounds. A finite interval of zero length returns zero area at each requested level with no function calls.

[The original fixed-grid CLI](quadrature.py) evaluates each rule separately at two resolutions. Both programs run on finite intervals without loading external code or data. Neither can certify arbitrary integrands, locate features its samples miss, or handle singularities.

[MIT license](LICENSE).
