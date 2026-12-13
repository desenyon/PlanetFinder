"""Favor repeats at the same period, veto likely secondaries and binary hosts."""

import numpy as np
import pandas as pd

t = pd.read_csv("results/events.csv")
s = pd.read_csv("results/shortlist.csv")
s = s[
    (s.offset >= 0)
    & (s.ws_maxmes >= 0)
    & (s.robstat > 5)
    & (s.steff != 5780)
    & (s.relative < 1.22)
]
group = t.groupby("ticid")
selection = []
for r in s.itertuples():
    a = group.get_group(r.ticid)
    if a.depth.max() > max(2 * r.depth, 5500) or a.prad.max() > 13:
        continue
    if np.any(a.model_snr > 2 * r.model_snr):
        continue
    match = a[abs(a.period / r.period - 1) < 0.002]
    single = match[match["first"] == match["last"]]
    selection.append(
        {
            "ticid": r.ticid,
            "p": r.period,
            "epoch": r.time0bt,
            "h": r.duration,
            "ppm": r.depth,
            "R": r.prad,
            "star": r.sradius,
            "snr": r.model_snr,
            "n": r.num_transits,
            "b": r.impact,
            "dt": r.relative,
            "offset": r.ditco_msky,
            "sec": r.ws_maxmes,
            "odd": r.bin_oedp_stat,
            "first": r.first,
            "last": r.last,
            "repeats": len(single),
            "tables": len(match),
            "maxdepth": a.depth.max(),
            "rob": r.robstat,
        }
    )
df = pd.DataFrame(selection).drop_duplicates("ticid")
df.to_csv("results/ranked.csv", index=False)
print(len(df))
print(
    df.query("R<5.5 and p>0.75")
    .sort_values(["repeats", "snr"], ascending=False)
    .head(36)
    .round(3)
    .to_string(index=False)
)
