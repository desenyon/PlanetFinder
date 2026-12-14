"""Local test of the 2.907-day prediction against TESS, with the hot Jupiter as control."""

import csv
import io
import zipfile

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from toi669_inputs import check, raw, shape

TIC = 256364928
B = (2.21857567, 2454279.436714 - 2457000, 1.827)
TRIAL = (2.9070463727, 2420.0621437, 3.010907)
LEVEL = 103.0


def phase(t, clock):
    p, e, _ = clock
    return 24 * ((t - e + p / 2) % p - p / 2)


def cutout():
    path = raw / "cut14"
    if not path.exists():
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
            params={
                "ra": 300.1821,
                "dec": 22.7108,
                "x": 23,
                "y": 23,
                "units": "px",
                "sector": 14,
            },
            auth=lambda x: x,
            timeout=130,
        )
        r.raise_for_status()
        path.write_bytes(r.content)
    with (
        zipfile.ZipFile(path) as z,
        fits.open(io.BytesIO(z.read(z.namelist()[0]))) as f,
    ):
        h = f[0].header
        assert (h["SECTOR"], h["CAMERA"], h["CCD"]) == (14, 1, 4)
        assert (
            abs(h["RA_OBJ"] - 300.1821) < 0.0001
            and abs(h["DEC_OBJ"] - 22.7108) < 0.0001
        )
        d = f[1].data
        origin = f[1].header["1CRV5P"]
        last = origin + d["FLUX"].shape[-1] - 1
        assert origin == 21 and last < 45
        print("Sector 14 cutout outside science columns", origin, last)


def inputs():
    cutout()
    series = {}
    with open("hd189733.tsv") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            check(row)
            path = raw / row["file"]
            h = fits.getheader(path)
            assert (
                h["TICID"] == TIC
                and abs(h["RA_OBJ"] - 300.1821) < 0.001
                and abs(h["DEC_OBJ"] - 22.7108) < 0.001
            )
            head = fits.getheader(path, 1)
            assert head["TIMESYS"] == "TDB" and head["BJDREFI"] == 2457000
            d = fits.getdata(path, 1)
            t, y, a = [
                d[col].astype(float) for col in ["TIME", "PDCSAP_FLUX", "SAP_FLUX"]
            ]
            keep = (d["QUALITY"] == 0) & np.isfinite(t + y + a) & (y > 0) & (a > 0)
            assert (
                np.all(np.diff(t[keep]) > 0)
                and abs(np.median(np.diff(t[keep])) * 86400 - 120) < 0.5
            )
            series[h["SECTOR"]] = t[keep], y[keep], a[keep]
    assert set(series) == {41, 54, 81}
    return series


def measure(series, clock, degree=2, mode="both", aperture=False, control=False):
    rows = []
    p, e, h = clock
    for sector, (t, corrected, sap) in series.items():
        y = sap if aperture else corrected
        keep = np.ones(len(y), bool)
        if not control:
            keep &= abs(phase(t, B)) > 1.6
        if mode == "both":
            keep &= abs(phase(t, (B[0], B[1] + B[0] / 2, B[2]))) > 1.6
        for cycle in range(
            int(np.ceil((t.min() - e) / p)), int(np.floor((t.max() - e) / p)) + 1
        ):
            mid = e + cycle * p
            window = slice(*np.searchsorted(t, [mid - 8 / 24, mid + 8 / 24]))
            use = keep[window]
            dt = (t[window][use] - mid) * 24
            if (abs(dt) < h / 2).sum() < 0.7 * h * 30 or min(
                sum(dt < -h / 2), sum(dt > h / 2)
            ) < 60:
                continue
            z = shape(t[window][use], clock)
            signal = y[window][use]
            baseline = np.median(signal[z == 0])
            x = np.vander(dt / 8, degree + 1)
            w = z - x @ np.linalg.lstsq(x, z, rcond=None)[0]
            op = -1e6 * w / (w @ z)
            depth = op @ (signal / baseline - 1)
            addition = op @ ((signal * (1 - z * LEVEL / 1e6)) / baseline - 1) - depth
            rows.append(
                {
                    "sector": sector,
                    "cycle": cycle,
                    "mid": mid,
                    "samples": sum(z > 0),
                    "depth_ppm": depth,
                    "gain": addition / LEVEL,
                }
            )
    return pd.DataFrame(rows)


def summary(d):
    y = d.depth_ppm.to_numpy()
    return {
        "events": len(y),
        "mean_ppm": y.mean(),
        "sem_ppm": np.std(y, ddof=1) / np.sqrt(len(y)),
        "median_ppm": np.median(y),
        "positive": sum(y > 0),
        "leave_min": (sum(y) - max(y)) / (len(y) - 1),
        "leave_max": (sum(y) - min(y)) / (len(y) - 1),
        "gain": d.gain.mean(),
    }


def run():
    s = inputs()
    trials = []
    for name, kwargs in [
        ("fixed", {}),
        ("primary_only", {"mode": "primary"}),
        ("linear", {"degree": 1}),
        ("SAP", {"aperture": True}),
        ("known", {"control": True}),
    ]:
        clock = B if name == "known" else TRIAL
        d = measure(s, clock, **kwargs)
        if name == "fixed":
            d.to_csv("legacy34_events.csv", index=False, float_format="%.12g")
        for sector, sub in [(0, d), *list(d.groupby("sector"))]:
            trials.append(dict(case=name, sector=sector, **summary(sub)))
    table = pd.DataFrame(trials)
    table.to_csv("legacy34_transit.csv", index=False, float_format="%.12g")
    print(table.round(2).to_string(index=False), flush=True)
    p, e, h = TRIAL
    others = []
    for advance in np.linspace(0.45, p - 0.45, 199):
        d = measure(s, (p, e + advance, h))
        others.append(summary(d)["mean_ppm"])
    target = table.iloc[0].mean_ppm
    out = {
        "phases": len(others),
        "phase_scatter": np.std(others, ddof=1),
        "phase_median": np.median(others),
        "signed_fraction": (1 + sum(others >= target)) / 200,
    }
    print(out)
    pd.DataFrame([out]).to_csv("legacy34_phase.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
