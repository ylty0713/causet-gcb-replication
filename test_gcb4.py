"""Regression tests for the replication calculations."""

from __future__ import annotations

import unittest

import numpy as np

from gcb4 import (
    coefficient_a,
    continue_fifth_layer,
    count_nonzero_zeros,
    fifth_layer_response,
    ir_constraint_system,
    locate_root,
    minimal_coefficients,
    spectrum,
)


class GCB4ReplicationTests(unittest.TestCase):
    def test_minimal_coefficients_and_constraints(self) -> None:
        b = minimal_coefficients()
        expected = np.array([4.0, -36.0, 64.0, -32.0]) / np.sqrt(6.0)
        np.testing.assert_allclose(b, expected, rtol=0.0, atol=5e-13)
        self.assertAlmostEqual(coefficient_a(b), -4.0 / np.sqrt(6.0), places=12)
        matrix, rhs = ir_constraint_system(3)
        self.assertLess(np.linalg.norm(matrix @ b - rhs, ord=np.inf), 2e-12)

    def test_unstable_root(self) -> None:
        root, residual = locate_root()
        expected = complex(-25.3840413101, 3.79522481695)
        self.assertLess(abs(root - expected), 3e-9)
        self.assertLess(residual, 1e-10)
        self.assertLess(abs(spectrum(root.conjugate(), minimal_coefficients())), 1e-9)

    def test_argument_principle_counts_two_nonzero_zeros(self) -> None:
        result = count_nonzero_zeros(
            outer_radius=100.0,
            inner_radius=0.1,
            lip_points=201,
            circle_points=161,
        )
        self.assertEqual(result.nearest_integer, 2)
        self.assertLess(abs(result.winding_number - 2.0), 2e-10)
        self.assertGreater(min(result.minimum_abs_spectrum.values()), 0.05)

    def test_fifth_layer_root_is_simple_and_persistent(self) -> None:
        response = fifth_layer_response()
        derivative = response["droot_dq"]
        expected = complex(-0.242882613, 0.036313923)
        self.assertGreater(abs(response["g_z"]), 0.1)
        self.assertLess(abs(derivative - expected), 3e-7)

        rows = continue_fifth_layer(np.array([0.0, 5.0, 10.0]), accuracy=3e-8)
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(root.imag > 0.0 for _, root, _ in rows))
        self.assertTrue(all(residual < 1e-7 for _, _, residual in rows))


if __name__ == "__main__":
    unittest.main()
