"""Freeze the target list before opening any new light curves, reserve latest-sector tests."""

import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

from lightcurves import search

D = Path("data/r3")
R = Path("results/r3")


def select():
    f = pd.read_csv("data/exofop.csv", low_memory=False)
    mask = (
        (f["Planet Radius (R_Earth)"] < 4.5)
        & (f["Stellar Radius (R_Sun)"] < 1.25)
        & (f["TESS Mag"] < 12.25)
        & (f["TFOPWG Disposition"].isin(["PC", "CP", "KP"]))
        & (f["Period (days)"] > 0.2)
    )
    d = f[mask].copy()
    d["n"] = d.groupby("TIC ID").TOI.transform("size")
    d = d.sort_values("Planet Radius (R_Earth)").drop_duplicates("TIC ID")
    d = d[
        ~d["TIC ID"].isin(
            {int(p.stem.split("-")[0]) for p in Path("data/lc").glob("*.fits")}
        )
    ].copy()
    d["score"] = (
        np.minimum(2, d.n - 1) * 2.5
        + (0.95 - d["Stellar Radius (R_Sun)"]) * 4
        + (0.5 * (10 - d["TESS Mag"]))
        + (0.45 * (2.5 - d["Planet Radius (R_Earth)"]))
        + 0.6 * (d["TFOPWG Disposition"] == "CP")
    )
    d = d.sort_values("score", ascending=False)
    return d


def plan():
    d = select()
    obs = []
    for k in range(0, 500, 50):
        ids = d.iloc[k : k + 50]["TIC ID"].tolist()
        for trial in range(3):
            try:
                obs.extend(search(ids))
                break
            except Exception as exc:
                print(exc, flush=True)
                time.sleep(3)
    rows = []
    for name in sorted(set(obs)):
        _, s, tic, _, _ = name.split("-")
        rows.append([int(tic), int(s[1:]), name])
    a = pd.DataFrame(rows, columns=["tic", "s", "name"])
    a.to_csv(R / "available.csv", index=False)
    elig = a.groupby("tic").s.agg(["min", "max", "count"])
    elig = elig[elig["count"] >= 3]
    d = d.merge(elig, left_on="TIC ID", right_index=True)
    d["score"] += 1.45 * (d["max"] >= 106) + 0.5 * (d["count"] >= 5)
    d = d.sort_values("score", ascending=False)
    d.to_csv(R / "priority.csv", index=False)
    jobs = []
    for i, tic in enumerate(d["TIC ID"]):
        group = a[a.tic == tic].sort_values("s")
        early = group.iloc[:-1]
        if len(early) > 8:
            early = early.iloc[np.linspace(0, len(early) - 1, 8).round().astype(int)]
        for r in pd.concat([early, group.tail(1)]).itertuples():
            jobs.append([i, tic, r.s, r.name, r.s == group.s.max()])
    pd.DataFrame(jobs, columns=["rank", "tic", "s", "name", "reserve"]).to_csv(
        R / "plan.csv", index=False
    )
    print(len(d), len(jobs), flush=True)


def fetch(row):
    path = D / f"{row.tic}-{row.s}.fits"
    if path.exists():
        return True
    _, s, tid, _, _ = row.name.split("-")
    key = "/".join(tid[i : i + 4] for i in range(0, 16, 4))
    url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{s}/{key}/{row.name}_lc.fits"
    for trial in range(3):
        try:
            r = requests.get(url, timeout=45)
            r.raise_for_status()
            with fits.HDUList.fromstring(r.content) as hd:
                assert (
                    hd[0].header["TICID"] == row.tic and hd[0].header["SECTOR"] == row.s
                )
            tmp = path.with_suffix(".part")
            tmp.write_bytes(r.content)
            tmp.replace(path)
            return True
        except Exception as exc:
            if trial == 2:
                print(row.name, exc, flush=True)
            time.sleep(1)
    return False


def download(first, last, reserve=False):
    a = pd.read_csv(R / "plan.csv")
    jobs = a[(a["rank"] >= first) & (a["rank"] < last) & (a.reserve == reserve)]
    print(len(jobs), "files", flush=True)
    with ThreadPoolExecutor(8) as pool:
        for i, v in enumerate(pool.map(fetch, jobs.itertuples())):
            if i % 50 == 0:
                print(i, flush=True)


if __name__ == "__main__":
    if not (R / "plan.csv").exists():
        plan()
    download(0, 240)
