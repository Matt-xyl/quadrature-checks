# Quadrature Checks

At 8 and 16 subintervals, both the trapezoidal and Simpson rules return **1** for a cosine whose integral is **0**. Both grids hit only the wave crests. Agreement after refinement is useful evidence, not an error bound.

## Branches & Major Variants

| Branch | Finding from its runnable example |
|---|---|
| [Adaptive Gauss-Kronrod](https://github.com/Matt-xyl/quadrature-checks/tree/variant/adaptive-kronrod) | A triangular bump with area 0.0001 falls between all 15 initial nodes; the embedded indicator and estimated integral are both zero. |
| [Randomized QMC](https://github.com/Matt-xyl/quadrature-checks/tree/variant/randomized-qmc) | On the 4-D product, 2,048 calls give errors of 0.0000555 (shifted Halton) and 0.0264 (independent pseudorandom), for seed 17 only. |

Python 3.10+, standard library only:

```sh
python convergence.py --function alias --n 8 --levels 4
python convergence.py --function sine --n 8 --levels 4
python quadrature.py --function cubic --n 4
python -m unittest -v
```

## What a sample buys

The alias case is `cos(2π · 16x)` on [0, 1]. Its integral vanishes over the 16 full periods. The latter two rows below round tiny residuals to zero.

| Subintervals | New function calls | Total calls for both rules | Trapezoid | Simpson |
|---:|---:|---:|---:|---:|
| 8 | 9 | 9 | 1 | 1 |
| 16 | 8 | 17 | 1 | 1 |
| 32 | 16 | 33 | 0 | −1/3 |
| 64 | 32 | 65 | 0 | 0 |

[The nested sweep](convergence.py) samples a point once and reuses that value at later resolutions. The displayed error is relative to an independently known integral, not the difference between two numerical answers. Try `sine`, `square`, `cubic`, or `exponential` to compare the benefit of additional samples on smoother-looking grids.

[The original fixed-grid CLI](quadrature.py) still evaluates each rule separately at two resolutions. These finite-interval demonstrations do not certify arbitrary integrands, locate missed features, or handle singularities. No external code or data is loaded.

[MIT license](LICENSE).
