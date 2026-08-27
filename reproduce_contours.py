"""Reproduce the keyhole-contour convergence table."""

from __future__ import annotations

import json

from gcb4 import count_nonzero_zeros


CASES = [
    (100.0, 0.10, 251, 201),
    (300.0, 0.10, 301, 241),
    (300.0, 0.03, 401, 321),
    (1000.0, 0.03, 501, 401),
    (300.0, 0.01, 501, 401),
]


def main() -> None:
    results = [
        count_nonzero_zeros(
            outer_radius=outer,
            inner_radius=inner,
            lip_points=lip_points,
            circle_points=circle_points,
        ).to_dict()
        for outer, inner, lip_points, circle_points in CASES
    ]
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

