"""Rebuild the companion recovery chart from two small derived tables."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap


def render():
    base = Path(__file__).resolve().parents[1] / "measurements"
    data = pd.read_csv(base / "nirc2_recovery.csv")
    table = data.pivot(index="source_ppm", columns="separation_as", values="two_nights")
    track = pd.read_csv(base / "nirc2_gaia.csv")
    fig, axes = plt.subplots(
        1, 2, figsize=(11.2, 4.18), gridspec_kw={"width_ratios": [2.8, 1.0]}
    )
    ink = "#162e46"
    teal = "#006b69"
    colors = LinearSegmentedColormap.from_list("sea", ["#f0f4f8", "#8acfc6", teal])
    fig.subplots_adjust(left=0.085, right=0.983, top=0.745, bottom=0.275, wspace=0.38)
    fig.text(
        0.02,
        0.922,
        "TOI-669   /   Could an eclipsing neighbor escape detection?",
        fontsize=16,
        color=ink,
        weight="bold",
    )
    fig.text(
        0.02,
        0.845,
        "Counts show simulated sources recovered at the tested positions.",
        fontsize=11,
        color=ink,
    )
    for ax, label in zip(
        axes, ["Keck  ·  24 angles per separation", "Gaia  ·  9 positions per path"]
    ):
        ax.tick_params(length=0, pad=6, colors=ink, labelsize=9)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(label, loc="left", pad=10, color=ink, weight="bold", fontsize=10)

    def matrix(ax, d, n):
        ax.imshow(d / n, cmap=colors, vmin=0, vmax=1, aspect="auto")
        for (i, j), v in np.ndenumerate(d):
            ax.text(
                j,
                i,
                str(int(v)),
                ha="center",
                va="center",
                weight="bold",
                fontsize=10,
                color="white" if v / n > 0.7 else ink,
            )
        ax.set_xticks(np.arange(d.shape[1] + 1) - 0.5, minor=True)
        ax.set_yticks(np.arange(d.shape[0] + 1) - 0.5, minor=True)
        ax.tick_params(which="minor", length=0)
        ax.grid(which="minor", color="white", linewidth=2)

    matrix(axes[0], table.values, 24)
    axes[0].set_xticks(range(len(table.columns)), [f"{x:.2f}" for x in table.columns])
    axes[0].set_yticks(range(len(table)), [f"{y:,}" for y in table.index])
    axes[0].set_xlabel("Separation (arcseconds)", labelpad=7, color=ink)
    axes[0].set_ylabel("Total light (ppm)", labelpad=8, color=ink)
    vals = [484, 968, 3000, 6000, 10000]
    matrix(axes[1], track[[f"recovered_{v}" for v in vals]].values.T, 9)
    axes[1].set_xticks([0, 1], ["Comoving", "Background"])
    axes[1].set_yticks(range(5), [f"{y:,}" for y in vals])
    axes[1].set_ylabel("Relative to star (ppm)", labelpad=5, color=ink)
    fig.text(
        0.02,
        0.074,
        "Keck requires a match on both nights. Gaia tests the feature at 0.338″ under two motion models.",
        fontsize=10,
        color=ink,
    )
    fig.text(
        0.02,
        0.016,
        "The bands differ. Each test assumes a source with the stated brightness in its own band.",
        fontsize=9,
        color="#475d71",
    )
    fig.savefig("nirc2_recovery.png", dpi=120, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    render()
