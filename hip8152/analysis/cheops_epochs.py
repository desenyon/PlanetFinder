"""Check actual CHEOPS barycentric sample times, including flagged data."""

import csv, hashlib
from astropy.io import fits
import pandas as pd
import numpy as np
from retrieve import retrieve, raw
from ground import hip, phase


def coverage(row):
    retrieve(row)
    path = raw / row["file"]
    if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
        raise ValueError(path)
    d = fits.getdata(path, 1)
    times = d["BJD_TIME"] - 2457000
    assert np.isfinite(times).all() and np.all(np.diff(times) > 0)
    result = dict(obs_id=path.stem[2:], samples=len(d))
    for key, (p, e, h) in hip.items():
        dt = np.abs(phase(times, p, e))
        result[key + "_hits"] = int((dt <= h / 2).sum())
        if key == "short":
            result["nearest_center_hr"] = dt.min()
            result["gap_to_window_hr"] = dt.min() - h / 2
    return result


if __name__ == "__main__":
    raw.mkdir(exist_ok=True)
    with open("cheops.tsv") as stream:
        d = pd.DataFrame([coverage(r) for r in csv.DictReader(stream, delimiter="\t")])
    print(d)
    d.to_csv("cheops_epochs.csv", index=False, float_format="%.6f")
