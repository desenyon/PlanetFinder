"""Compress Gaia AF2–9 windows to normalized spatial Fourier powers."""

from pathlib import Path

import numpy as np
import pandas as pd

SID = 2080067440445173760


def read():
    path = Path("raw/field.parquet")
    if not path.exists():
        raise FileNotFoundError(
            "Supply the ESA DR4 EpochImage Golden Sample region 32123, sector_001, file 022, row group 1."
        )
    return pd.read_parquet(path)


def extract(a):
    a = a.query("g_class==2").reset_index(drop=True)

    def v(name):
        return np.stack([row[2:10] for row in a[name]])

    ok = (
        (v("ccd_proc_flags") == 0)
        & (v("n_samp_al") == 18)
        & (v("n_samp_ac") == 1)
        & (v("gates") == 0)
    )
    ok &= np.isfinite(v("sample_pos_al") + v("scan_pos_angle") + v("background"))
    i, j = np.where(ok)
    y = a.af19_samples.values
    m = np.stack([y[row][1 + col] for row, col in zip(i, j)]).astype(float)
    # Ungated 4.42 s exposure, 12 AC pixels. The power ratio cancels a constant background.
    m -= 4.42 * 12 * v("background")[ok, None]
    pos = v("sample_pos_al")[ok] / v("sample_size_al")[ok]
    d = a.iloc[i][["source_id", "transit_id", "ccd_row"]].reset_index(drop=True)
    d["ccd"] = j + 2
    d["theta"] = v("scan_pos_angle")[ok]
    d["pixel"] = v("sample_size_al")[ok]
    d["al"] = pos
    d["total"] = m.sum(1)
    d["peak"] = m.max(1)
    d["center"] = np.argmax(m, axis=1)
    d["phase"] = np.angle(np.fft.rfft(m, axis=1)[:, 1]) / (2 * np.pi) * 18
    # Parse the visit groups by a gap larger than the field crossing time.
    tid = d.transit_id.unique()
    tid.sort()
    groups = np.cumsum(np.r_[True, np.diff(tid) > 150_000_000_000])
    d["group"] = groups[np.searchsorted(tid, d.transit_id.values)]
    for h in [1, 2, 3, 4]:
        d["p" + str(h)] = np.abs(np.fft.rfft(m, axis=1)[:, h] / m.sum(axis=1)) ** 2
    c = pd.read_csv("raw/controls.csv")
    d = d.merge(c, on="source_id")
    print(len(d), d.source_id.nunique(), d.group.nunique())
    print(
        d.query("source_id==@SID")[
            ["pixel", "al", "phase", "center", "total", "p2", "p3", "p4"]
        ]
        .describe()
        .round(5)
    )
    print(d.groupby(["group", "ccd_row", "ccd"]).size().describe())
    return d


if __name__ == "__main__":
    d = extract(read())
    d.to_parquet("features.parquet")
