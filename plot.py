"""Render the measurements in the local search report."""

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from vet import model

ink = "#16283f"
blue = "#166b99"
rust = "#ae5221"
grey = "#556879"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": grey,
        "xtick.color": grey,
        "ytick.color": grey,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "font.size": 11,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 14,
    }
)


def style(ax):
    ax.tick_params(length=0, pad=7)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dce4e9", lw=0.8)
    ax.axhline(0, color="#92a6b1", lw=1, zorder=1)


f = np.load("results/437259912_fit.npz")
data = pd.read_csv("results/437259912_photometry.csv")
df = pd.read_csv("results/437259912_transits.csv").sort_values("btjd")
fig = plt.figure(figsize=(12, 6.4))
fig.text(0.075, 0.92, "LP 792-16   /   TIC 437259912", size=21, weight="bold")
fig.text(
    0.075,
    0.86,
    "TESS photometry     •     11.53777-day trial period     •     Unconfirmed transit signal",
    color=grey,
    size=13,
)
a, b = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.55, 1]})
fig.subplots_adjust(left=0.09, right=0.965, bottom=0.23, top=0.735, wspace=0.29)
style(a)
style(b)
a.set_title("Nine windows aligned at the predicted dip")
bins = np.arange(-5, 5.01, 1 / 3)
x = np.linspace(-5, 5, 500)
a.plot(
    x,
    -float(f["d"]) * model(x, float(f["h"])),
    color=ink,
    linewidth=2.2,
    label="Joint fit",
)
for ix, (group, color, label) in enumerate(
    [
        (data[data.sector != 100], blue, "Sectors 9, 63, 90"),
        (data[data.sector == 100], rust, "Sector 100"),
    ]
):
    means = group.groupby(pd.cut(group.hours, bins), observed=False).flux_ppm
    a.errorbar(
        (bins[:-1] + bins[1:]) / 2 + (ix - 0.5) * 0.07,
        means.mean(),
        yerr=means.sem(),
        fmt="o",
        color=color,
        ecolor=color,
        ms=4.2,
        elinewidth=0.9,
        capsize=0,
        label=label,
    )
a.set(
    xlim=(-5, 5),
    ylim=(-1930, 1230),
    xlabel="Hours from predicted midpoint",
    ylabel="Relative flux (ppm)",
)
a.legend(
    ncol=3,
    loc="lower center",
    frameon=False,
    fontsize=9,
    columnspacing=1.25,
    handlelength=1.5,
)
b.set_title("Depth by event")
b.axhline(float(f["d"]), color=ink, lw=1.6)
for i, row in enumerate(df.itertuples()):
    b.errorbar(
        i,
        row.depth_ppm,
        yerr=row.formal_error,
        color=rust if row.sector == 100 else blue,
        fmt="o",
        ms=6,
        capsize=3,
    )
b.set(
    xticks=[0.5, 2.5, 4.5, 7],
    xticklabels=["9", "63", "90", "100"],
    xlabel="TESS sector",
    ylabel="Dip depth (ppm)",
    ylim=(-100, 1550),
    xlim=(-0.6, 8.6),
)
fig.text(
    0.075,
    0.06,
    "Left shows 20-minute means with standard errors.    Right shows local depth estimates with formal errors.    Sector 100 uses a 2.3-pixel aperture.",
    size=10,
    color=grey,
)
fig.savefig("results/transit.png", dpi=180)
plt.close(fig)

fig, axes = plt.subplots(1, 3, figsize=(10.5, 4.2))
fig.subplots_adjust(left=0.04, right=0.96, top=0.73, bottom=0.13, wspace=0.12)
fig.text(0.05, 0.88, "Sedna recovery in TESS Sector 5", size=19, weight="bold")
z = np.load("results/sedna_stack.npz")
for a, k, l in zip(
    axes, ["z1", "z2", "z"], ["First half", "Second half", "All 1,117 exposures"]
):
    a.imshow(
        z[k], origin="lower", cmap="magma", vmin=-2, vmax=18, interpolation="nearest"
    )
    a.set(xlim=(33, 63), ylim=(33, 63), xticks=[], yticks=[])
    a.set_title(l, fontsize=12, loc="center", pad=8)
    a.add_patch(plt.Circle(z["ref"], 3.5, color="#91eaff", fill=False, lw=1.3))
fig.text(
    0.05,
    0.04,
    "The circle marks the JPL prediction after aligning exposures along Sedna’s apparent path.",
    color=grey,
)
fig.savefig("results/sedna.png", dpi=150)
