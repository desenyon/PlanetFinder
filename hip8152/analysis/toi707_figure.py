"""Plot the event fits and sky-position ambiguity from the compact tables."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from legacy_survey import BASE
from matplotlib.patches import Circle


def draw():
    events = pd.read_csv(BASE / "toi707_events.csv").query(
        "body=='candidate' and flux=='PDCSAP' and degree==1"
    )
    fit = (
        pd.read_csv(BASE / "toi707_joint.csv")
        .query("body=='candidate' and flux=='PDCSAP' and degree==1 and sample=='full'")
        .iloc[0]
    )
    pos = pd.read_csv(BASE / "toi707_position.csv").query(
        "body=='candidate' and sample=='all' and mode=='pointing'"
    )
    peak = pos.iloc[0]
    ink = "#16364a"
    blue = "#006c81"
    orange = "#a33e11"
    fig = plt.figure(figsize=(11.6, 4.9))
    ax = fig.add_axes([0.08, 0.19, 0.52, 0.58])
    sky = fig.add_axes([0.69, 0.19, 0.26, 0.58])
    fig.text(
        0.035,
        0.91,
        "TOI-707    /    28.988-day transit prediction",
        color=ink,
        fontsize=16,
        weight="bold",
    )
    fig.text(
        0.035,
        0.845,
        "The dip repeats across 27 events. The images leave several possible sources.",
        color=ink,
        fontsize=11,
    )
    for a in (ax, sky):
        a.tick_params(colors=ink, labelsize=9, length=3)
        for spine in a.spines.values():
            spine.set_color("#b6c7cb")
        a.grid(alpha=0.2, color="#a4bfc6", linewidth=0.65)
        a.set_axisbelow(True)
    ax.axhline(0, color="#7d8e9c", linewidth=1)
    ax.axhspan(
        fit.depth - fit.uncertainty,
        fit.depth + fit.uncertainty,
        color="#c4e9e8",
        alpha=0.8,
    )
    ax.axhline(fit.depth, color=blue, linewidth=1.2)
    ax.errorbar(
        range(1, len(events) + 1),
        events.depth,
        yerr=events.error,
        linestyle="none",
        marker="o",
        ms=4.5,
        mfc=blue,
        mec="white",
        mew=0.55,
        color=blue,
        elinewidth=1,
    )
    ax.set(
        xlim=(0, 28),
        ylim=(-400, 875),
        xticks=[1, 5, 10, 15, 20, 25, 27],
        xlabel="Usable event in time order",
        ylabel="Transit depth (ppm)",
    )
    ax.text(
        0.97,
        0.92,
        f"Weighted depth   {fit.depth:.0f} ± {fit.uncertainty:.0f} ppm",
        ha="right",
        va="top",
        color=ink,
        fontsize=10,
        transform=ax.transAxes,
    )
    sky.set(
        aspect="equal",
        xlim=(13, -13),
        ylim=(-13, 13),
        xlabel="East (arcsec)",
        ylabel="North (arcsec)",
    )
    sky.add_patch(
        Circle(
            (peak.best_east, peak.best_north),
            peak.boot_radius95,
            fc="#f9e8d9",
            ec=orange,
            linestyle="--",
            alpha=0.85,
        )
    )
    sky.scatter(
        peak.best_east,
        peak.best_north,
        s=65,
        marker="+",
        linewidth=2,
        color=orange,
        zorder=4,
    )
    sky.annotate(
        "Fit",
        (peak.best_east, peak.best_north),
        xytext=(8, -5),
        textcoords="offset points",
        color=orange,
        fontsize=9,
    )
    sky.scatter(0, 0, marker="*", s=132, color=blue, zorder=4)
    sky.annotate(
        "Target",
        (0, 0),
        xytext=(8, 4),
        textcoords="offset points",
        color=blue,
        fontsize=9,
    )
    others = pos[(pos.ratio < 1e5) & (pos.east.abs() < 12) & (pos.north.abs() < 12)]
    sky.scatter(others.east, others.north, s=34, marker="o", color=ink, zorder=3)
    fig.text(
        0.035,
        0.038,
        "Left  •  Corrected TESS flux with event errors and the weighted mean band.",
        fontsize=8.8,
        color=ink,
    )
    fig.text(
        0.635,
        0.038,
        "Right  •  Gaia neighbors and 95% sector resampling radius.",
        fontsize=8.8,
        color=ink,
    )
    fig.savefig(BASE / "toi707_evidence.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    draw()
