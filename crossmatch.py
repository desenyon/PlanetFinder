"""Compare new timings against candidate lists and nearby hosts by sky position."""

from pathlib import Path

import pandas as pd
from astropy.coordinates import SkyCoord

from expand import R


def match():
    toi = pd.read_csv("data/toi.csv")
    c = pd.read_csv("data/ctoi.csv", low_memory=False).rename(
        columns={
            "RA": "ra",
            "Dec": "dec",
            "CTOI": "toi",
            "Period (days)": "pl_orbper",
            "TIC ID": "tid",
        }
    )
    p = pd.read_csv("data/ps.csv").rename(columns={"pl_name": "toi", "tic_id": "tid"})
    cat = pd.concat([toi, c, p], ignore_index=True).dropna(subset=["ra", "dec"])
    sky = SkyCoord(cat.ra, cat.dec, unit="deg")
    lit = [
        (
            "eumemic",
            pd.read_csv("data/alternate/candidates_allsky.csv").rename(
                columns={"TIC": "ticid", "P_d": "period"}
            ),
        )
    ]
    lit.append(
        (
            "ephem",
            pd.read_csv("data/alternate/ephemerides.csv").rename(
                columns={"TIC": "ticid", "period_d": "period"}
            ),
        )
    )
    for file in Path("data").glob("raven*csv"):
        lit.append(
            (
                file.stem.split("-")[1].split("_")[0],
                pd.read_csv(file).rename(columns={"bls_per": "period"}),
            )
        )
    for pattern in ("followup_*.csv", "*signals_*.csv.gz"):
        for file in sorted(Path("data/alternate").glob(pattern)):
            lit.append((file.name, pd.read_csv(file).rename(columns={"tic": "ticid"})))
    df = pd.read_csv(R / "checks.csv")
    rows = []
    for r in df.itertuples():
        dist = SkyCoord(r.ra, r.dec, unit="deg").separation(sky).arcsec
        near = cat[dist < 90]
        names = [
            k
            for k, f in lit
            if ((f.ticid == r.tic) & (abs(f.period / r.p - 1) < 0.003)).any()
        ]
        periods = ",".join(
            f"{name}/{per:.4f}" for name, per in zip(near.toi, near.pl_orbper)
        )
        rows.append([r.tic, dist.min(), periods, ",".join(names)])
    out = df.merge(
        pd.DataFrame(rows, columns=["tic", "nearest", "hosts", "literature"])
    )
    out.to_csv(R / "matches.csv", index=False)
    print(
        out.query("positive>=2 and chi<5 and abs(secondary)<4 and snr>5")[
            ["tic", "p", "depth", "snr", "known", "nearest", "hosts", "literature"]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    match()
