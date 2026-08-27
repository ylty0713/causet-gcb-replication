"""Reproduce the finite fifth-layer root continuation."""

from __future__ import annotations

import json

import numpy as np

from gcb4 import continue_fifth_layer, locate_root


def encode(rows):
    return [
        {"q": q, "root": [root.real, root.imag], "residual": residual}
        for q, root, residual in rows
    ]


def main() -> None:
    root, _ = locate_root()
    negative = continue_fifth_layer(np.linspace(0.0, -20.0, 41), root)
    positive = continue_fifth_layer(np.linspace(0.0, 20.0, 41), root)
    print(
        json.dumps(
            {
                "negative_direction": encode(negative),
                "positive_direction": encode(positive),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()

