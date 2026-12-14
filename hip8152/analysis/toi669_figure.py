"""Rebuild the TOI-669 comparison from published summary tables."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

base = Path(__file__).resolve().parents[1] / "measurements"
transits = pd.read_csv(base / "toi669_transits.csv")
isolated = transits.query("label == 'c' and series == 'corrected'").set_index("sample")
left = isolated.loc[
    ["isolated_S9", "isolated_S35", "isolated_S62", "isolated_S89", "isolated"]
]
right = pd.read_csv(base / "toi669_seasons.csv")
fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.1))
ink = "#182942"
for ax in axes:
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=7, colors=ink)
    ax.set_ylim(4.6, -0.6)
    ax.grid(axis="x", color="#dee6ed", zorder=-2)
    ax.axvline(0, ls="--", lw=1.25, color="#717c8d", zorder=1)
    ax.set_axisbelow(True)
    ax.xaxis.label.set_color(ink)
axes[0].set_title(
    "TESS  ·  Seven isolated events",
    loc="left",
    fontsize=13,
    weight="bold",
    pad=14,
    color=ink,
)
axes[1].set_title(
    "Keck  ·  Five observing seasons",
    loc="left",
    fontsize=13,
    weight="bold",
    pad=14,
    color=ink,
)
for i, row in enumerate(left.itertuples()):
    axes[0].errorbar(
        row.depth,
        i,
        xerr=row.scaled_error,
        fmt="D" if i == 4 else "o",
        color=ink if i == 4 else "#06796c",
        lw=2,
        capsize=4,
        ms=6,
    )
axes[0].set_yticks(
    range(5), ["Sector 9", "Sector 35", "Sector 62", "Sector 89", "Combined"]
)
axes[0].set_xlim(-40, 815)
axes[0].set_xlabel("Transit depth (ppm)", labelpad=12)
for i, row in enumerate(right.itertuples()):
    axes[1].errorbar(
        row.K_ms,
        i,
        xerr=row.error_ms,
        fmt="o",
        color="#b74b1a" if row.delta_predictive_loglike < 0 else "#285ead",
        lw=2,
        capsize=4,
        ms=6,
    )
axes[1].set_yticks(
    range(5),
    [
        "Nov ’19 – Mar ’20",
        "Jun – Jul ’20",
        "Oct ’20 – Feb ’21",
        "May – Jun ’21",
        "Oct – Nov ’21",
    ],
)
axes[1].set_xlim(-1.25, 7.0)
axes[1].set_xlabel("Velocity semi-amplitude (m/s)", labelpad=12)
fig.subplots_adjust(left=0.105, right=0.975, top=0.85, bottom=0.25, wspace=0.55)
fig.text(
    0.029,
    0.038,
    "TOI-669  ·  9.529 days      Bars show one standard error. Orange marks the season where adding c hurt predictions.",
    fontsize=10,
    color=ink,
)
fig.savefig("toi669_evidence.png", dpi=150)
