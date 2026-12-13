"""Check targeted fold depths per sector and predicted vs later observations."""

import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from vet import load, mad, measure


def compare():
    a = pd.read_csv("results/ranked.csv")
    rows = []
    for r in a.itertuples():
        paths = sorted(Path("data/lc").glob(f"{r.ticid}-*.fits"))
        if not paths:
            continue
        obs = []
        for file in paths:
            sec = int(file.stem.split("-")[1])
            t, y, _ = load(r.ticid, sec, window=1.2)
            ok = np.isfinite(y) & (abs(y) < 5 * mad(y))
            obs.append((sec, t[ok], y[ok], mad(y)))
        record = [r.ticid, r.p, r.h, r.ppm, r.R, r.first, r.last, len(obs)]
        for mode in ["discovery", "later", "secondary", "all"]:
            sub = [
                o
                for o in obs
                if mode in ["secondary", "all"]
                or (mode == "discovery") == (r.first <= o[0] <= r.last)
            ]
            if not sub:
                record.extend([0.0, 0.0])
                continue
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    d, err = measure(
                        sub, r.p, r.epoch, r.h, r.p / 2 if mode == "secondary" else 0
                    )
                    record.extend([round(d), round(d / err, 1)])
                except (ZeroDivisionError, np.linalg.LinAlgError):
                    record.extend([0.0, 0.0])
        rows.append(record)
    df = pd.DataFrame(
        rows,
        columns="tic period hours expected R first last sectors discovery snr extra xs secondary ss all combined".split(),
    )
    df = df.sort_values("combined", ascending=False)
    df.to_csv("results/comparison.csv", index=False)
    print(df.round(3).to_string(index=False))


if __name__ == "__main__":
    compare()
