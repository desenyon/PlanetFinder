"""Compare frozen periods against other Kepler apertures in the sample."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.io import fits

from khunt import D, R, curves
from kvets import events, stack, stats


@lru_cache
def tests():
    result = []
    for path, k in [
        (R / "frozen/A.csv", 10130039),
        (R / "frozen/G.csv", 5289854),
        (R.parent / "k5/frozen/single1.csv", 8242434),
    ]:
        a = pd.read_csv(path)
        r = a[a.kic == k].iloc[0]
        with fits.open(D / f"lc/{k}-3.fits") as f:
            hd = f[0].header
            result.append((r, hd["RA_OBJ"], hd["DEC_OBJ"], hd["CHANNEL"]))
    return result


def check(k):
    o = curves(k)
    if len(o) < 4:
        return []
    z = stack(o)
    out = []
    with fits.open(D / f"lc/{k}-{o[0][0]}.fits") as f:
        hd = f[0].header
        ra, dec = hd["RA_OBJ"], hd["DEC_OBJ"]
    path = D / f"lc/{k}-3.fits"
    chan = fits.getval(path, "CHANNEL") if path.exists() else -1
    for r, a, b, c in tests():
        sep = np.hypot((ra - a) * np.cos(np.deg2rad(b)), dec - b)
        v = events(z, r.p, r.e, r.h)
        out.append([r.kic, k, sep, chan == c, len(v[0]), *stats(v)])
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        g = pd.DataFrame(
            [
                row
                for rows in pool.map(check, pd.read_csv(R / "targets.csv").kepid)
                for row in rows
            ],
            columns="source kic sep same_channel ne dep err z".split(),
        )
    g.to_csv(R / "field.csv", index=False)
    for k, f in g.groupby("source"):
        other = f[f.kic != k]
        print(
            k,
            len(other),
            other.z.mean(),
            other.z.std(),
            other.z.min(),
            other.z.max(),
            other.same_channel.sum(),
        )
        print(other.nlargest(2, "z").round(3).to_string(index=False))
