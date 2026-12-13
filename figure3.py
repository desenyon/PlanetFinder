"""Visual audit of overlapping dips and independent timings for TOI-2457."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from gather3 import R
from inspect2457 import unmask
from sector110 import E, H, P
from separate3 import clean, exclude
from vet import model, regress


def bins(ax, x, y, w):
    k = np.linspace(-4, 4, 25)
    weight = np.histogram(x, k, weights=w)[0]
    avg = np.histogram(x, k, weights=y * w)[0] / weight
    ax.errorbar(
        (k[1:] + k[:-1]) / 2,
        avg,
        yerr=weight**-0.5,
        fmt="o",
        markersize=4.2,
        color="#185c86",
        ecolor="#79a9c4",
        lw=1.3,
        zorder=3,
    )
    ax.set_xlim(-4, 4)
    ax.set_xticks([-4, -2, 0, 2, 4])
    ax.axhline(0, color="#a0b7c4", lw=0.8)
    ax.set_ylabel("Flux change (ppm)")
    ax.set_xlabel("Hours from predicted midpoint")


def draw():
    data = np.load(R / "2457_outer.npz")
    p, e, h, d = [float(data[k]) for k in "pehd"]
    obs = clean(unmask())
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5.35))
    fig.subplots_adjust(top=0.70, left=0.095, right=0.965, bottom=0.225, wspace=0.31)
    fig.text(
        0.045,
        0.914,
        "TOI-2457   /   Two predicted dips nearly coincide",
        weight="bold",
        fontsize=20,
        color="#143752",
    )
    fig.text(
        0.045,
        0.834,
        "The longer period predicts a dip just 14 minutes before the shorter one. Excluding the overlap changes the depth estimate.",
        fontsize=11,
    )
    for a in [ax, bx]:
        a.spines[["top", "right", "left"]].set_visible(False)
        a.spines["bottom"].set_color("#a0b7c4")
        a.tick_params(length=0, pad=5)
    _, t, y, sig = obs[3]
    x = (t - E - 92 * P) * 24
    k = abs(x) < 5
    v = regress(x[k], y[k], sig, h)[2]
    bins(ax, x[k], v, np.full(k.sum(), sig**-2))
    dx = np.linspace(-4, 4, 801)
    dt = (e + 151 * p - E - 92 * P) * 24
    ax.plot(
        dx, -d * model(dx - dt, h), color="#b84528", lw=2, label="14.195-day fit alone"
    )
    ax.plot(
        dx,
        -464 * model(dx, H),
        color="#398569",
        lw=1.7,
        linestyle="--",
        label="3.291-day fit alone",
    )
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    ax.set_title(
        "Sector 109   ·   Overlap on October 5",
        loc="left",
        weight="bold",
        fontsize=12,
        pad=12,
    )
    rows = pd.read_csv(R / "2457_clean.csv")
    blocks = []
    for s, t, y, sig in exclude(obs, p, e, 3.5):
        if s < 109:
            continue
        for mid in rows[rows.sector == s].btjd:
            x = (t - mid) * 24
            k = abs(x) < 5
            z = regress(x[k], y[k], sig, H)[2]
            blocks.append(np.array([x[k], z, np.full(k.sum(), sig**-2)]))
    bins(bx, *np.hstack(blocks))
    bx.plot(dx, -347.4 * model(dx, H), c="#398569", lw=2)
    bx.set_title(
        "Sectors 109 and 110   ·   10 usable windows",
        loc="left",
        weight="bold",
        fontsize=12,
        pad=12,
    )
    fig.text(
        0.045,
        0.043,
        "NASA TESS  /  20-minute averages with formal errors. Vertical scales differ. Sector 110 uses full-frame aperture photometry.",
        fontsize=10,
        color="#385364",
    )
    fig.savefig(R / "overlap.png", dpi=185)


if __name__ == "__main__":
    draw()
