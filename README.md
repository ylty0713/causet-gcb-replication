# Four-dimensional GCB stability replication

This package independently replicates the unstable complex zeros of the
minimal four-dimensional generalized causal-set d'Alembertian described by
Aslanbeigi, Saravani, and Sorkin (JHEP 06 (2014) 024).

Repository: <https://github.com/ylty0713/causet-gcb-replication>

It also contains an exploratory extension that adds a fifth layer, solves all
four infrared constraints, and continues the known unstable root through the
resulting one-parameter coefficient family.

## Replicated results

- The infrared constraints reproduce
  `(a,b0,b1,b2,b3)=(-4,4,-36,64,-32)/sqrt(6)`.
- Adaptive quadrature and nonlinear root finding give
  `Z*=-25.3840413101 +/- 3.79522481695 i`.
- A keyhole-contour phase winding gives exactly two nonzero zeros.

## Extension under review

With `b4=q`, the infrared constraints imply

```text
db/dq = (3/64, -47/64, 37/16, -21/8, 1)
da/dq = -1/64.
```

At `q=0`, implicit differentiation gives

```text
dZ*/dq = -0.242882613 + 0.036313923 i.
```

Numerical continuation retains the conjugate unstable pair for
`-20 <= q <= 20`. This is not a proof for arbitrary layer number or arbitrary
coefficients.

## Reproduce

Tested with Python 3.12 on Windows.

```bash
python -m pip install -r requirements.txt
python reproduce.py
python reproduce_contours.py
python reproduce_continuation.py
python make_figures.py
python -m unittest -v test_gcb4.py
```

The standard reproduction takes roughly 10-30 seconds depending on hardware.
The two parameter scans take longer and print machine-readable JSON.

## Clean-environment verification

The package was additionally tested in a newly created Python 3.12 virtual
environment containing only the pinned dependencies above. All four
regression tests passed, and `reproduce.py` returned the reference root,
constraint residual, winding number, and fifth-layer derivative without access
to the development environment.

## Manuscript

The submission manuscript is `paper/paper.md`; `paper/article.pdf` is the
typeset article prepared for submission to ReScience C. Journal metadata are in
`paper/metadata.yaml`.

## Numerical method

The dimensionless spectrum is evaluated directly from Eq. (26) specialized to
four dimensions. Real and imaginary parts of the combined layer integrand are
integrated separately with adaptive quadrature. Combining the layer polynomial
before integration avoids a substantial cancellation error near the infrared.

The zero count uses a counter-clockwise keyhole contour around the negative
real-axis branch cut. The contour excludes the infrared zero at `Z=0` with a
clockwise inner circle. The unwrapped phase change of the spectrum is `4*pi`,
so the argument principle counts two nonzero zeros.

## Scope

This package is a partial computational replication, not a proof that every
four-dimensional generalized causal-set d'Alembertian is unstable. The
fifth-layer continuation is a finite-range robustness result.

## Reference

S. Aslanbeigi, M. Saravani, and R. D. Sorkin, *Generalized Causal Set
d'Alembertians*, JHEP 06 (2014) 024,
<https://arxiv.org/abs/1403.1622>.
