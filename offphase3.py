"""Fixed-time tests versus other phases of the same reserved sector and revised known masks."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import numpy as np
import pandas as pd

from assess3 import measure, stat
from gather3 import D, R
from hunt3 import observations


@lru_cache
def published():
    d = pd.read_csv(D / "transits.csv")
    # The original paper (Tuson et al., Table 7) gives 1430.8296 BTJD for c.
    d.loc[d.pl_name == "HD 15906 c", "pl_tranmid"] = 2458430.8296
    return d


def run(tic):
    t = published()
    more = t[t.tic_id == f"TIC {tic}"][
        ["pl_orbper", "pl_tranmid", "pl_trandur"]
    ].to_numpy()
    test = observations(tic, True)
    latest = observations(tic, True, more=more)
    raw = observations(tic, True, more=more, flux="SAP_FLUX")
    train = observations(tic, more=more)
    out = []
    for f in R.glob("held_*.csv"):
        for r in pd.read_csv(f).query("tic==@tic").itertuples():
            p, e, h = r.p, r.epoch, r.h
            d0, u0 = stat(measure(test, p, e, h))
            da, ua = stat(measure(latest, p, e, h))
            db, ub = stat(measure(raw, p, e, h))
            dc, uc = stat(measure(train + latest, p, e, h))
            time = np.linspace(1.15 * h / 24, p - 1.15 * h / 24, 301)
            zz = []
            for tau in time:
                d, u = stat(measure(test, p, e + tau, h))
                if u < np.inf:
                    zz.append(d / u)
            zz = np.array(zz)
            width = np.std(zz) if len(zz) > 0 else np.nan
            rank = (
                (1 + (zz >= d0 / u0).sum()) / (1 + len(zz))
                if np.isfinite(u0)
                else np.nan
            )
            out.append(
                [
                    tic,
                    p,
                    r.prior,
                    r.Ntest,
                    d0 / u0,
                    width,
                    rank,
                    len(zz),
                    da,
                    ua,
                    da / ua,
                    db,
                    ub,
                    db / ub,
                    dc,
                    uc,
                    dc / uc,
                ]
            )
    return out


if __name__ == "__main__":
    ids = pd.concat([pd.read_csv(f) for f in sorted(R.glob("held_*.csv"))]).tic.unique()
    with ProcessPoolExecutor(4) as pool:
        rows = [r for group in pool.map(run, ids) for r in group]
    df = pd.DataFrame(
        rows,
        columns="tic p prior n original rms rank controls test err snr sap sap_err sap_snr full full_err full_snr".split(),
    )
    df["scaled"] = df.original / df.rms
    df = df.sort_values("scaled", ascending=False)
    df.to_csv(R / "offphase.csv", index=False)
    print(df.head(12).round(3).to_string(index=False))
