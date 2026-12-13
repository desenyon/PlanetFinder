from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.stats import binned_statistic


def load(tic, sector, flux="PDCSAP_FLUX", window=0.8):
    with fits.open(f"data/lc/{tic}-{sector}.fits") as f:
        a = f[1].data
        t = a["TIME"].astype(float)
        y = a[flux].astype(float)
        keep = (a["QUALITY"] == 0) & np.isfinite(y + t)
        t, y = t[keep], y[keep]
        trend = (
            pd.Series(y, index=t)
            .rolling(int(720 * window) // 2 * 2 + 1, center=True, min_periods=40)
            .median()
            .values
        )
        r = 1e6 * (y / trend - 1)
        return t, r, f[0].header


def phase(t, p, t0):
    return (t - t0 + p / 2) % p - p / 2


def mad(y):
    return 1.4826 * np.nanmedian(abs(y - np.nanmedian(y)))


def display(row):
    for file in sorted(
        Path("data/lc").glob(f"{row.ticid}-*.fits"),
        key=lambda f: int(f.stem.split("-")[1]),
    ):
        sec = int(file.stem.split("-")[1])
        t, y, h = load(row.ticid, sec)
        n = np.rint((t - row.time0bt) / row.period)
        x = phase(t, row.period, row.time0bt) * 24 / row.duration
        bins = binned_statistic(
            (t - row.time0bt) / row.period % 1, y, bins=100, range=(0, 1)
        )[0]
        print(
            sec,
            h.get("TESSMAG"),
            h["RA_OBJ"],
            h["DEC_OBJ"],
            int(mad(y)),
            np.nanargmin(bins),
            int(np.nanmin(bins)),
            [
                (int(i), int(-np.mean(y[(abs(x) < 0.38) & (n == i)])))
                for i in np.unique(n[abs(x) < 0.38])
            ][:14],
        )


if __name__ == "__main__":
    import sys

    for tic in sys.argv[1:]:
        tic = int(tic)
        print(tic)
        display(
            next(pd.read_csv("results/recent.csv").query("ticid==@tic").itertuples())
        )
