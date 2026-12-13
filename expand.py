"""Broaden the TESS search to smaller low-SNR events and additional periods on known hosts."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from lightcurves import get, search

R = Path("results/round2")


def periods():
    a = pd.read_csv("data/toi.csv")[["tid", "pl_orbper"]]
    b = pd.read_csv("data/ps.csv").dropna(subset=["tic_id"])
    b["tid"] = b.tic_id.str.split().str[-1].astype(int)
    rows = [a, b[["tid", "pl_orbper"]]]
    for fn in ["ctoi", "exofop"]:
        c = pd.read_csv("data/" + fn + ".csv", low_memory=False)
        rows.append(
            c[["TIC ID", "Period (days)"]].rename(
                columns={"TIC ID": "tid", "Period (days)": "pl_orbper"}
            )
        )
    return (
        pd.concat(rows)
        .dropna()
        .query("pl_orbper>0")
        .groupby("tid")
        .pl_orbper.apply(list)
        .to_dict()
    )


def select():
    t = pd.read_csv("results/events.csv")
    earlier = set(pd.read_csv(R / "original.csv").tic)
    periods_by_tic = periods()
    depths = t.groupby("ticid").depth.max()
    a = t.query(
        "0.77<period<30 and 0<prad<5.5 and 0<depth<6500 and 0<sradius<1.45 and 0.45<relative<1.29 and model_snr>=6 and num_transits>=3 and 0<=ditco_msky<13 and impact<0.96 and 2500<steff<6600 and ws_maxmes<5.3 and robstat>5 and abs(bin_oedp_stat)<3.8"
    ).copy()
    a = a[~a.ticid.isin(earlier) & (a.ticid.map(depths) < 14000)]

    def distinct(r):
        if not r.known:
            return True
        old = np.array(periods_by_tic.get(r.ticid, []))
        if not len(old):
            return False
        ratio = np.maximum(old / r.period, r.period / old)
        return np.all(abs(ratio - np.rint(ratio)) > 0.015)

    a = a[a.apply(distinct, axis=1)]
    a["score"] = (
        a.model_snr.clip(upper=15)
        + 2 * (a["first"] != a["last"])
        + 2 * (a.sradius < 0.82)
        + 1 * (a.period > 2)
        - 1.4 * (a.impact > 0.88)
        - 1.7 * (a.ditco_msky > 7)
        - 1.5 * (a.relative > 1.1)
    )
    a = a.sort_values("score", ascending=False).drop_duplicates("ticid")
    s = pd.concat([a[~a.known].head(92), a[a.known].head(42)])
    print(len(a), len(s), s.known.sum(), flush=True)
    s.to_csv(R / "targets.csv", index=False)
    return s


def collect(s):
    allobs = []
    for start in range(0, len(s), 25):
        batch = s.iloc[start : start + 25]
        names = search(batch.ticid)
        selected = []
        for r in batch.itertuples():
            obs = [o for o in names if f"-{r.ticid:016d}-" in o]
            if len(obs) > 14:
                inside = [
                    o for o in obs if r.first <= int(o.split("-")[1][1:]) <= r.last
                ]
                outside = [o for o in obs if o not in inside]
                keep = inside[:5] + inside[-5:] + outside[-4:]
                obs = sorted(set(keep + obs[: 14 - len(set(keep))]))
            selected.extend(obs)
        print(start, len(selected), flush=True)
        allobs.extend(selected)
        (R / "products.txt").write_text("\n".join(allobs) + "\n")
        with ThreadPoolExecutor(6) as ex:
            list(ex.map(get, selected))


if __name__ == "__main__":
    collect(select())
