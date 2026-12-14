"""Separate the Sector 3 DAVE report from the 5.839-day TESS signal."""

import csv
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from checks import data, measure, stats
from ground import hip
from retrieve import retrieve

# Page 4 of https://exofop.ipac.caltech.edu/tess/get_file.php?id=268620
DAVE = 6.191320


def blocks():
    with open("sources.tsv") as f:
        selected = [
            r
            for r in csv.DictReader(f, delimiter="\t")
            if r["file"].startswith("hip_s") and r["file"].endswith("_lc.fits")
        ]
    for row in selected:
        retrieve(row)
        assert (
            sha256(Path("raw", row["file"]).read_bytes()).hexdigest() == row["sha256"]
        )
    a = sorted(data("hip"), key=lambda x: x[0])
    assert [s for s, t, y in a] == [3, 30, 97, 107, 108]
    return a


def max_overlap(times, period, window):
    # Upper bound over ANY common epoch. Each center must lie within
    # half the sum of the full durations for even partial overlap.
    t = np.sort(times % period)
    doubled = np.r_[t, t + period]
    return int(
        (
            np.searchsorted(doubled, t + window / 24, side="right") - np.arange(len(t))
        ).max()
    )


def compare(group):
    p, e, h = hip["short"]
    obs = measure(group, hip, "short")
    center = e + p * obs[:, 1]
    depth, formal, event = stats(obs)
    scatter = []
    for off in np.linspace(1.5 * h, 24 * p - 1.5 * h, 501):
        val, sig, _ = stats(measure(group, hip, "short", off))
        scatter.append(val / sig)
    err = max(event, formal * max(1, np.nanstd(scatter, ddof=1)))
    return {
        "n": len(obs),
        "depth": depth,
        "error": err,
        "dave_max": max_overlap(center, DAVE, h + 0.12 * 24),
        "year_minus_max": max_overlap(center, 1 / (1 / p - 1 / 365.25), 2 * h),
        "year_plus_max": max_overlap(center, 1 / (1 / p + 1 / 365.25), 2 * h),
    }


if __name__ == "__main__":
    groups = blocks()
    results = []
    for first in [3, 30, 97]:
        results.append(
            dict(first_sector=first, **compare([v for v in groups if v[0] >= first]))
        )
    df = pd.DataFrame(results)
    print(df)
    df.to_csv("epoch_overlap.csv", index=False, float_format="%.7g")
