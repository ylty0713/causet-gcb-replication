"""Spectrum and stability utilities for four-dimensional GCB operators."""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
from scipy import integrate, optimize, special


C4 = np.pi / 24.0


def ir_constraint_system(lmax: int) -> tuple[np.ndarray, np.ndarray]:
    """Return the four D=4 infrared constraints on b_0,...,b_lmax."""
    n = np.arange(lmax + 1, dtype=float)
    factorial = special.gamma(n + 1.0)
    rows = [
        special.gamma(n + 0.5) / factorial,
        special.gamma(n + 1.0) / factorial,
        special.gamma(n + 1.5) / factorial,
        special.gamma(n + 1.5) * special.digamma(n + 1.5) / factorial,
    ]
    rhs = np.array([0.0, 0.0, 0.0, -64.0 * C4**1.5 / np.pi])
    return np.vstack(rows), rhs


def family_coefficients(q: float = 0.0) -> np.ndarray:
    """Return the unique L=4 infrared-compatible family with b_4=q."""
    matrix, rhs = ir_constraint_system(4)
    first_four = np.linalg.solve(matrix[:, :4], rhs - matrix[:, 4] * q)
    return np.concatenate([first_four, [q]])


def minimal_coefficients() -> np.ndarray:
    """Return b_0,...,b_3 for the minimal four-dimensional operator."""
    return family_coefficients(0.0)[:4]


def coefficient_a(b: np.ndarray) -> float:
    n = np.arange(len(b), dtype=float)
    return float(-3.0 * np.sum(b * special.digamma(n + 1.0)))


def spectrum(z: complex, b: np.ndarray, accuracy: float = 3e-10) -> complex:
    """Evaluate the dimensionless spectrum using adaptive quadrature.

    The layer polynomial is combined before integration to reduce cancellation.
    The principal branches of sqrt and K_1 are used.
    """
    z = complex(z)
    if z == 0:
        return 0.0j
    sqrt_z = np.sqrt(z)

    def integrand(s: float) -> complex:
        cs4 = C4 * s**4
        polynomial = sum(
            b[n] * cs4**n / special.gamma(n + 1.0) for n in range(len(b))
        )
        return s**2 * np.exp(-cs4) * polynomial * special.kv(1, sqrt_z * s)

    real = integrate.quad(
        lambda s: integrand(s).real,
        0.0,
        np.inf,
        epsabs=accuracy,
        epsrel=accuracy,
        limit=500,
    )[0]
    imag = integrate.quad(
        lambda s: integrand(s).imag,
        0.0,
        np.inf,
        epsabs=accuracy,
        epsrel=accuracy,
        limit=500,
    )[0]
    return complex(coefficient_a(b) + 4.0 * np.pi * (real + 1j * imag) / sqrt_z)


def locate_root(
    b: np.ndarray | None = None,
    seed: complex = complex(-25.4, 3.8),
    accuracy: float = 3e-10,
) -> tuple[complex, float]:
    """Locate the upper-half-plane unstable root from a nearby seed."""
    if b is None:
        b = minimal_coefficients()

    def residual(xy: np.ndarray) -> np.ndarray:
        value = spectrum(complex(xy[0], xy[1]), b, accuracy)
        return np.array([value.real, value.imag])

    result = optimize.root(residual, [seed.real, seed.imag], tol=2e-10)
    root = complex(*result.x)
    error = abs(spectrum(root, b, accuracy))
    if not result.success or error > 1e-7:
        raise RuntimeError(f"root solve failed: {result.message}; residual={error}")
    return root, error


@dataclass(frozen=True)
class WindingResult:
    outer_radius: float
    inner_radius: float
    lip_points: int
    circle_points: int
    phase_changes: dict[str, float]
    total_phase: float
    winding_number: float
    nearest_integer: int
    minimum_abs_spectrum: dict[str, float]

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


def _phase_change(values: np.ndarray) -> float:
    phase = np.unwrap(np.angle(values))
    return float(phase[-1] - phase[0])


def count_nonzero_zeros(
    outer_radius: float = 300.0,
    inner_radius: float = 0.03,
    lip_points: int = 401,
    circle_points: int = 321,
    cut_angle: float = 2e-5,
    accuracy: float = 2e-8,
) -> WindingResult:
    """Count nonzero zeros using a keyhole-contour phase winding."""
    b = minimal_coefficients()
    alpha = np.pi - cut_angle
    points = {
        "upper_lip": np.geomspace(outer_radius, inner_radius, lip_points)
        * np.exp(1j * alpha),
        "inner_circle": inner_radius
        * np.exp(1j * np.linspace(alpha, -alpha, circle_points)),
        "lower_lip": np.geomspace(inner_radius, outer_radius, lip_points)
        * np.exp(-1j * alpha),
        "outer_circle": outer_radius
        * np.exp(1j * np.linspace(-alpha, alpha, circle_points)),
    }
    values = {
        name: np.array([spectrum(z, b, accuracy) for z in segment])
        for name, segment in points.items()
    }
    phase_changes = {name: _phase_change(value) for name, value in values.items()}
    total = float(sum(phase_changes.values()))
    winding = total / (2.0 * np.pi)
    return WindingResult(
        outer_radius=outer_radius,
        inner_radius=inner_radius,
        lip_points=lip_points,
        circle_points=circle_points,
        phase_changes=phase_changes,
        total_phase=total,
        winding_number=float(winding),
        nearest_integer=int(np.rint(winding)),
        minimum_abs_spectrum={
            name: float(np.min(np.abs(value))) for name, value in values.items()
        },
    )


def fifth_layer_response(root: complex | None = None) -> dict[str, object]:
    """Return the local derivative dZ*/dq at q=0 by implicit differentiation."""
    b0 = family_coefficients(0.0)
    db = family_coefficients(1.0) - b0
    if root is None:
        root, _ = locate_root(b0)
    step = 2e-4
    g_z = (spectrum(root + step, b0) - spectrum(root - step, b0)) / (2 * step)
    g_q = spectrum(root, db)
    derivative = -g_q / g_z
    return {
        "db_dq": db,
        "da_dq": coefficient_a(db),
        "g_z": g_z,
        "g_q": g_q,
        "droot_dq": derivative,
    }


def continue_fifth_layer(
    q_values: np.ndarray,
    seed: complex | None = None,
    accuracy: float = 3e-9,
) -> list[tuple[float, complex, float]]:
    """Continue one unstable root along an ordered sequence of q values."""
    if seed is None:
        seed, _ = locate_root(accuracy=accuracy)
    rows: list[tuple[float, complex, float]] = []
    current = seed
    for q in q_values:
        current, residual = locate_root(
            b=family_coefficients(float(q)), seed=current, accuracy=accuracy
        )
        rows.append((float(q), current, residual))
    return rows
