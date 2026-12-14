"""Acquire pinned two-minute TESS visits and verify TOI-707 timing and photometry."""

import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from legacy_survey import BASE
from survey_inputs import ROOT
from toi669_inputs import check, raw

TIC = 167342439
SIGNAL = (28.98796579972, 1336.045920192, 2.441464617451)
CLOCK = {"candidate": SIGNAL, "b": (52.79918, 2295.9113, 6.215)}
TOI = (
    pd.read_csv(ROOT / "data" / "exofop.csv", low_memory=False)
    .query("TOI==707.02")
    .iloc[0]
)
CLOCK["707.02"] = (
    TOI["Period (days)"],
    TOI["Epoch (BJD)"] - 2457000,
    TOI["Duration (hours)"],
)
LEVEL = {"candidate": 185.0, "b": 541.0, "707.02": 163.0}
SECTORS = [
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    8,
    9,
    11,
    12,
    13,
    28,
    29,
    30,
    31,
    32,
    33,
    34,
    35,
    36,
    38,
    39,
    61,
    62,
    64,
    65,
    66,
    67,
    69,
    87,
    88,
    89,
    93,
    94,
    96,
    98,
]


def acquire(pixels=False):
    raw.mkdir(exist_ok=True)
    with Path(__file__).resolve().with_name("toi707.tsv").open() as f:
        pins = list(csv.DictReader(f, delimiter="\t"))
    files = {
        int(r["file"].split("-")[1][1:]): raw / r["file"]
        for r in pins
        if r["file"].endswith("_lc.fits")
    }
    assert sorted(files) == SECTORS and len(pins) == 74
    needed = [r for r in pins if pixels or r["file"].endswith("_lc.fits")]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(check, needed))
    return files


def load():
    pred = (
        pd.read_csv(BASE / "spec38_predictions.csv")
        .query("tic==@TIC and period>28")
        .iloc[0]
    )
    np.testing.assert_allclose(
        SIGNAL, [pred.period, pred.t0, pred.duration_h], rtol=0, atol=1e-8
    )
    tables = []
    for n, path in acquire().items():
        with fits.open(path, memmap=False) as hd:
            header = hd[0].header
            h = hd[1].header
            assert header["TICID"] == TIC and header["SECTOR"] == n
            assert (
                h["BJDREFI"] == 2457000
                and h["TIMESYS"] == "TDB"
                and h["TIMEREF"] == "SOLARSYSTEM"
            )
            assert abs(h["TIMEDEL"] * 86400 - 120) < 1e-6
            d = hd[1].data
            names = [
                "TIME",
                "CADENCENO",
                "QUALITY",
                "SAP_FLUX",
                "SAP_FLUX_ERR",
                "PDCSAP_FLUX",
                "PDCSAP_FLUX_ERR",
                "SAP_BKG",
            ]
            x = pd.DataFrame({k: d[k].astype(float) for k in names}).dropna(
                subset=["TIME"]
            )
            assert x.TIME.is_monotonic_increasing and x.TIME.is_unique
            x["sector"] = n
            x["crowd"] = h["CROWDSAP"]
            tables.append(x)
    data = pd.concat(tables, ignore_index=True)
    data["good"] = (
        (data.QUALITY == 0)
        & np.isfinite(data.iloc[:, 3:7]).all(axis=1)
        & (data.iloc[:, 3:7] > 0).all(axis=1)
    )
    assert data.TIME.is_unique and data.TIME.is_monotonic_increasing
    assert abs(np.ptp(data.TIME[data.good].to_numpy()) - 2720.57) < 0.1
    return data
