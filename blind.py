"""Search TESS light curves with a box model over 0.8 to 16 days."""

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from inspect_lc import load, mad, phase


def scan(tic=437259912, sectors=(9, 63, 90), mask_ephemeris=None):
    data = []
    for sector in sectors:
        t, y, _ = load(tic, sector, window=1.3)
        ok = np.isfinite(y) & (abs(y) < 5 * mad(y))
        b = pd.DataFrame({"t": t[ok], "y": y[ok]})
        g = b.groupby(np.floor(b.t * 144))
        data.append(np.array([g.t.mean(), g.y.mean(), mad(y) / np.sqrt(g.y.count())]))
    t, y, e = np.hstack(data)
    for mask in [False, True] if mask_ephemeris else [False]:
        keep = abs(phase(t, *mask_ephemeris)) > 0.09 if mask else np.ones_like(t, bool)
        bls = BoxLeastSquares(t[keep], y[keep], e[keep])
        idx = []
        for lo, hi in [(0.8, 2), (2, 5), (5, 12), (12, 16)]:
            for d in [0.05, 0.08, 0.12, 0.16]:
                if d > lo * 0.15:
                    continue
                grid = 1 / np.arange(1 / hi, 1 / lo, d / (4 * hi * np.ptp(t)))
                res = bls.power(grid, d, objective="snr", oversample=8)
                v = res.power.copy()
                for _ in range(10):
                    i = np.argmax(v)
                    p = grid[i]
                    idx.append([p, res.transit_time[i], d * 24, res.depth[i], v[i]])
                    v[abs(grid - p) < p * d * 2 / np.ptp(t)] = -np.inf
        df = pd.DataFrame(
            idx, columns="period epoch hours depth_ppm white_snr".split()
        ).sort_values("white_snr", ascending=False)
        print(mask, df.head(10).round(6).to_string(index=False), flush=True)
        df.to_csv(
            f"results/{tic}_bls" + ("_masked" if mask else "") + ".csv", index=False
        )


if __name__ == "__main__":
    scan()
