"""One-minute counterpart to the candidate. These exposures also contribute to the long cadence data."""

import numpy as np
import pandas as pd
from astropy.io import fits

from khunt import D, R, mad, phase
from kpixel import signals


def extract():
    s = signals()
    p, e, h = s.pop("test")
    allobs = []
    for path in sorted((D / "lc").glob("kplr010130039-*slc.fits")):
        with fits.open(path) as f:
            q = f[0].header["QUARTER"]
            a = f[1].data
            t = a["TIME"].astype(float)
            y = a["SAP_FLUX"].astype(float)
            ok = (a["SAP_QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
        for po, eo, ho in s.values():
            ok &= abs(phase(t, po, eo)) * 24 > 0.7 * ho + 0.5
        t, y = t[ok], y[ok]
        z = (y / np.median(y) - 1) * 1e6
        sig = mad(np.diff(z)) / np.sqrt(2)
        n = np.rint((t - e) / p).astype(int)
        x = phase(t, p, e) * 24
        u = np.flatnonzero(abs(x) < 3)
        if not u.size:
            continue
        for i in np.split(u, np.where(np.diff(n[u]))[0] + 1):
            a, b = x[i], z[i]
            use = np.ones(len(a), bool)
            for _ in range(3):
                good = use & (abs(a) > 0.95)
                if (a[good] < 0).sum() < 26 or (a[good] > 0).sum() < 26:
                    break
                fit = np.polyfit(a[good], b[good], 1)
                res = b - np.polyval(fit, a)
                use = abs(res) < 5 * sig
            else:
                allobs.extend(
                    zip(
                        t[i][use],
                        a[use],
                        res[use],
                        np.full(use.sum(), q),
                        np.full(use.sum(), sig),
                        n[i][use],
                    )
                )
    d = pd.DataFrame(allobs, columns="t x y q sig n".split())
    d.to_csv(R / "short.csv", index=False)
    print(len(d), d.n.nunique(), d.q.unique())
    for delta in [0, 0.25, 0.5]:
        g = d[abs(d.x - delta) < 0.30]
        print(delta, g.y.mean(), g.y.sem())
    print(
        d.groupby(np.floor(d.x * 6))
        .y.agg(["mean", "sem"])
        .loc[-9:8]
        .round(1)
        .T.to_string()
    )


if __name__ == "__main__":
    extract()
