"""Generate the two-panel figure used in the manuscript."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from gcb4 import continue_fifth_layer, locate_root, minimal_coefficients, spectrum


def main() -> None:
    figure_directory = Path(__file__).resolve().parent / "paper" / "figures"
    figure_directory.mkdir(parents=True, exist_ok=True)

    root, _ = locate_root()
    b = minimal_coefficients()

    re_values = np.linspace(-25.95, -24.82, 57)
    im_values = np.linspace(3.30, 4.28, 51)
    modulus = np.empty((len(im_values), len(re_values)))
    for j, imaginary in enumerate(im_values):
        for i, real in enumerate(re_values):
            modulus[j, i] = abs(
                spectrum(complex(real, imaginary), b, accuracy=3e-7)
            )

    q_negative = np.linspace(0.0, -20.0, 81)
    q_positive = np.linspace(0.0, 20.0, 81)
    negative = continue_fifth_layer(q_negative, root, accuracy=3e-8)
    positive = continue_fifth_layer(q_positive, root, accuracy=3e-8)
    trajectory = list(reversed(negative)) + positive[1:]
    q_values = np.array([row[0] for row in trajectory])
    roots = np.array([row[1] for row in trajectory])

    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.size": 9,
            "axes.linewidth": 0.8,
            "xtick.direction": "in",
            "ytick.direction": "in",
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(7.15, 3.05), constrained_layout=True)

    levels = [0.01, 0.03, 0.06, 0.12, 0.20]
    contours = axes[0].contour(
        re_values,
        im_values,
        modulus,
        levels=levels,
        colors="black",
        linewidths=0.8,
    )
    axes[0].clabel(contours, inline=True, fontsize=7, fmt="%.2f")
    axes[0].plot(root.real, root.imag, marker="x", color="tab:red", ms=6, mew=1.2)
    axes[0].set_xlabel(r"$\mathrm{Re}\,Z$")
    axes[0].set_ylabel(r"$\mathrm{Im}\,Z$")
    axes[0].set_title(r"(a) $|\widetilde g(Z)|$ near $Z_\star$")

    scatter = axes[1].scatter(
        roots.real,
        roots.imag,
        c=q_values,
        cmap="coolwarm",
        s=8,
        linewidths=0,
    )
    axes[1].plot(roots.real, roots.imag, color="0.35", lw=0.7, zorder=0)
    axes[1].plot(root.real, root.imag, marker="x", color="black", ms=6, mew=1.2)
    axes[1].set_xlabel(r"$\mathrm{Re}\,Z_\star(q)$")
    axes[1].set_ylabel(r"$\mathrm{Im}\,Z_\star(q)$")
    axes[1].set_title(r"(b) Fifth-layer continuation")
    colorbar = fig.colorbar(scatter, ax=axes[1], pad=0.02)
    colorbar.set_label(r"$q=b_4$")

    for axis in axes:
        axis.tick_params(top=True, right=True)

    fig.savefig(figure_directory / "gcb-stability.png", dpi=300)
    fig.savefig(figure_directory / "gcb-stability.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
