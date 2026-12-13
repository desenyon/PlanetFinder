"""Evaluate fixed SPOC timing using alternate facilities' reductions of the same telescope data."""

import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from expand import R
from inspect_lc import mad
from vet import combine


def ephemeris():
    root = ET.parse(next(Path("data").glob("*437259912*dvr.xml")))
    pars = {}
    for tag in root.iter():
        if tag.tag.endswith("modelParameter"):
            pars.setdefault(tag.get("name"), float(tag.get("value")))
    return tuple(
        pars[k]
        for k in ("orbitalPeriodDays", "transitEpochBtjd", "transitDurationHours")
    )


def curves():
    for file in sorted(Path("data/alternate").glob("*.fits")):
        if "tp.fits" in file.name:
            continue
        with fits.open(file) as hd:
            s = hd[0].header.get("SECTOR")
            a = hd[1].data
            pipeline = (
                file.name.split("_")[1] if file.name.startswith("hlsp") else "fast"
            )
            col = {
                "tars": "FLUX",
                "tglc": "cal_psf_flux",
                "gsfc-eleanor-lite": "CORR_FLUX",
                "t16": "TFA2",
                "tess-spoc": "PDCSAP_FLUX",
                "fast": "PDCSAP_FLUX",
                "qlp": "DET_FLUX" if s != 9 else "KSPSAP_FLUX",
            }[pipeline]
            y = a[col].astype(float)
            t = a["TMID_BJD" if pipeline == "t16" else "TIME"].astype(float)
            if pipeline == "t16":
                y = 10 ** (-0.4 * y)
            ok = np.isfinite(t + y)
            if "QUALITY" in a.names:
                ok &= a["QUALITY"] == 0
            if pipeline == "tglc":
                ok &= (a["TESS_flags"] == 0) & (a["TGLC_flags"] == 0)
            t, y = t[ok], y[ok]
            y = 1e6 * (y / np.median(y) - 1)
            yield pipeline, s, t, y


def local(t, y, p, e, h, shift=0):
    """Fit one dip per event with local slopes and no trimming of negative points."""
    cadence = np.median(np.diff(t)) * 24
    sigma = mad(np.diff(y)) / np.sqrt(2)
    rows = []
    for n in np.unique(np.rint((t - e - shift) / p)).astype(int):
        dt = 24 * (t - e - shift - n * p)
        k = abs(dt) < 5
        x = dt[k]
        template = np.mean(
            [
                np.clip((h / 2 - abs(x + f * cadence)) / (0.15 * h), 0, 1)
                for f in np.linspace(-0.45, 0.45, 10)
            ],
            axis=0,
        )
        if (
            template.sum() * cadence < h * 0.45
            or min(np.sum(x < -h / 2), np.sum(x > h / 2)) * cadence < 0.8
        ):
            continue
        m = np.linalg.pinv(np.column_stack([np.ones(len(x)), x, -template]))[-1]
        rows.append([n, m @ y[k], sigma * np.linalg.norm(m)])
    return rows


def join(rows):
    if not rows:
        return np.nan, np.nan
    a = np.array(rows)
    return combine(a[:, 1], a[:, 2])


if __name__ == "__main__":
    p, e, h = ephemeris()
    print(p, e, h)
    rows = []
    details = []
    for name, s, t, y in curves():
        a = local(t, y, p, e, h)
        d, err = join(a)
        half, he = join(local(t, y, p, e, h, p / 2))
        details.extend([[name, s, *q] for q in a])
        rows.append([name, s, len(a), d, err, half, he])
    table = pd.DataFrame(
        rows,
        columns=[
            "pipeline",
            "sector",
            "events",
            "depth",
            "white_error",
            "half_depth",
            "half_error",
        ],
    )
    table.to_csv(R / "reductions.csv", index=False)
    pd.DataFrame(
        details, columns=["pipeline", "sector", "cycle", "ppm", "formal_error"]
    ).to_csv(R / "alternate_events.csv", index=False)
    print(table.round(1).to_string(index=False))
