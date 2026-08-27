# Numerical convergence record

## Complex root

Adaptive quadrature of the combined layer integrand and a two-dimensional
nonlinear solve give

```text
Z* = -25.384041310119294 + 3.7952248169488687 i
|g(Z*)| < 4e-14
```

The conjugate is the second nonzero zero.

## Argument-principle contour variations

| Outer radius | Inner radius | Lip points | Circle points | Winding |
|---:|---:|---:|---:|---:|
| 100 | 0.10 | 251 | 201 | 2.000000000000000 |
| 300 | 0.10 | 301 | 241 | 2.000000000000000 |
| 300 | 0.03 | 401 | 321 | 1.999999999999999 |
| 1000 | 0.03 | 501 | 401 | 1.999999999999999 |
| 300 | 0.01 | 501 | 401 | 2.000000000000000 |

In every case the spectrum remains nonzero on the contour. The smallest
contour clearance in this table is approximately `9.8e-3`, occurring on the
inner circle with radius `0.01`.

## Fifth-layer family

Setting `b4=q` gives

```text
db/dq = (0.046875, -0.734375, 2.3125, -2.625, 1)
da/dq = -0.015625
dZ*/dq|q=0 = -0.2428826126 + 0.0363139229 i
```

Continuation endpoints:

```text
q=-20: Z*=-20.4385393668 + 5.1322768858 i
q=+20: Z*=-28.7101498049 + 5.4472097455 i
```

The finite continuation is evidence of robustness, not an exhaustive
stability classification of all generalized operators.

## Isolated environment

A fresh Python 3.12 virtual environment was created and populated only from
`requirements.txt`. In that environment, all four unit tests passed and the
one-command reproduction matched `reference_output.json` to the displayed
precision.
