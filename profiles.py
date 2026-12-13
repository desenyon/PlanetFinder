"""Compare measured dips with shifted phases, without double-counting TESS products."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from expand import R
from validation import catalog, depths, obs_for, quick, summary
from vet import events, model, regress


def profile(ax, tic, name, r, cats, suffix=""):
    obs = obs_for(tic, cats)
    obs += [o for o in quick(tic, cats) if o[0] not in {s for s, *_ in obs}]
    p, e, h = r.P, r.E, r.hours
    controls = []
    for shift in np.r_[0, np.linspace(0.45, p - 0.45, 180)]:
        rows = depths(obs, p, e, h, shift)
        d, u = summary(rows)
        controls.append([shift, len(rows), d, u, d / u])
    table = pd.DataFrame(
        controls, columns=["shift_days", "windows", "depth", "error", "ratio"]
    )
    table.to_csv(R / f"{tic}{suffix}_controls.csv", index=False)
    print(
        tic,
        table.ratio.iloc[0],
        table.ratio.iloc[1:].max(),
        table.ratio.iloc[1:].min(),
        flush=True,
    )
    allowed = set(map(tuple, depths(obs, p, e, h)[:, :2]))
    chunks = []
    for s, n, x, y, sig in events(obs, p, e, h):
        if (s, n) not in allowed:
            continue
        z = regress(x, y, sig, h)[2]
        chunks.append(np.vstack([x, z, np.full(len(z), 1 / sig**2)]))
    x, y, w = np.hstack(chunks)
    bins = np.linspace(-5, 5, 31)
    weight = np.histogram(x, bins, weights=w)[0]
    avg = np.histogram(x, bins, weights=y * w)[0] / weight
    centers = (bins[1:] + bins[:-1]) / 2
    ax.axhline(0, lw=0.7, c="#aec0cf")
    ax.errorbar(
        centers,
        avg,
        yerr=weight**-0.5,
        fmt="o",
        markersize=4,
        color="#155f89",
        ecolor="#8eafc8",
        lw=1.2,
    )
    xx = np.linspace(-5, 5, 401)
    ax.plot(xx, -r.ppm * model(xx, h), c="#bf5824", lw=1.8)
    ax.set(xlim=(-5, 5), xticks=np.arange(-4, 5, 2))
    ax.set_title(name, loc="left", weight="bold", fontsize=13)
    ax.set_title(f"{p:.5f} days", loc="right", fontsize=11)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#9eb5c6")
    ax.tick_params(length=0, pad=6)
    ax.set_ylabel("Flux change (ppm)", fontsize=9)
    ax.set_xlabel("Hours from predicted midpoint", fontsize=9)


if __name__ == "__main__":
    cats = catalog()
    df = pd.read_csv(R / "fits.csv").set_index("tic")
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.6))
    fig.subplots_adjust(
        left=0.1, right=0.97, top=0.84, bottom=0.13, wspace=0.29, hspace=0.47
    )
    fig.text(
        0.035,
        0.937,
        "Four repeating signals in TESS photometry",
        fontsize=20,
        weight="bold",
        color="#123652",
    )
    fig.text(
        0.036,
        0.89,
        "Blue points show 20-minute averages. Orange lines show the fitted dip. Each panel has its own vertical scale.",
        fontsize=11,
    )
    for ax, (tic, name) in zip(
        axes.ravel(),
        [
            (437259912, "LP 792-16"),
            (306990399, "TOI-5034"),
            (317597583, "TOI-1630"),
            (298070500, "TOI-5395"),
        ],
    ):
        profile(ax, tic, name, df.loc[tic], cats)
    fig.text(
        0.035,
        0.025,
        "Source   NASA TESS  /  SPOC and MIT QLP     •     Bars show formal uncertainties. A repeating dip can also come from an eclipsing star.",
        fontsize=9,
        color="#384d5e",
    )
    fig.savefig(R / "profiles.png", dpi=180)
