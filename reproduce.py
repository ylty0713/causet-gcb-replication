"""One-command reproduction of the main numerical results."""

from __future__ import annotations

import json

import numpy as np

from gcb4 import (
    coefficient_a,
    count_nonzero_zeros,
    fifth_layer_response,
    ir_constraint_system,
    locate_root,
    minimal_coefficients,
)


def encode(value):
    if isinstance(value, complex):
        return [value.real, value.imag]
    if isinstance(value, np.ndarray):
        return value.tolist()
    raise TypeError(type(value).__name__)


def main() -> None:
    b = minimal_coefficients()
    matrix, rhs = ir_constraint_system(3)
    root, root_residual = locate_root(b)
    winding = count_nonzero_zeros()
    response = fifth_layer_response(root)
    result = {
        "minimal_operator": {
            "a": coefficient_a(b),
            "b": b,
            "constraint_residual": matrix @ b - rhs,
        },
        "unstable_root_upper": root,
        "root_residual": root_residual,
        "argument_principle": winding.to_dict(),
        "fifth_layer_local_response": response,
    }
    print(json.dumps(result, indent=2, default=encode))


if __name__ == "__main__":
    main()

