"""Circular TESS likelihood for TOI-669, compressed onto a symmetric time grid."""

import csv
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.constants import GM_sun, R_sun
from astropy.io import fits
from batman import _quadratic_ld
from ground import phase
from scipy.linalg import cholesky, solve_triangular
from scipy.sparse import csr_matrix
from toi669_inputs import CLOCK, SECTORS, TIC, check, raw

BASE = Path(__file__).resolve().parents[1] / "measurements"
GRID = np.arange(
    0, 360.01, 0.5
)  # absolute minutes, flux held at zero loss beyond six hours
CLOCK2 = {"b": (3.945143, 2990.0660), "c": (9.52926, 2989.9040)}
CASES = ["corrected", "aperture", "white", "alternate"]


def load():
    raw.mkdir(exist_ok=True)
    with open("toi669.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["file"].startswith("toi669_"):
                check(row)


def axis(period):
    """a/R for a circular orbit around a solar-density star."""
    return ((86400 * period / (2 * np.pi)) ** 2 * GM_sun.value / R_sun.value**3) ** (
        1 / 3
    )


def flux(grid, p, rho, k, b, q1, q2):
    a = axis(p) * rho ** (1 / 3)
    z = np.sqrt(b * b + (a * a - b * b) * np.sin(grid * (2 * np.pi / (1440 * p))) ** 2)
    u1 = 2 * np.sqrt(q1) * q2
    u2 = np.sqrt(q1) - u1
    return (1 - _quadratic_ld._quadratic_ld(z, k, u1, u2, 1)) * 1e6


def duration(p, rho, k, b):
    a = axis(p) * rho ** (1 / 3)
    return 24 * p / np.pi * np.arcsin(np.sqrt(((1 + k) ** 2 - b * b) / (a * a - b * b)))


def exposure(t):
    # Each 120 s cadence is eight midpoint samples at 15 s spacing.
    u = np.abs(t[:, None] + (np.arange(8) - 3.5) * 0.25) / 0.5
    l = np.floor(u).astype(int)
    col = np.stack([l, l + 1], axis=-1).ravel()
    w = np.stack([1 - (u - l), u - l], axis=-1).ravel() / 8
    i = np.repeat(np.arange(len(t)), 16)
    good = col < len(GRID)
    return csr_matrix((w[good], (i[good], col[good])), shape=(len(t), len(GRID)))


def noise(t, y):
    # Estimate the high-frequency component from adjacent off-transit
    # differences and the excess scatter in independent 20 min blocks.
    use = abs(t) > 150
    x = np.column_stack([np.ones(len(t)), t / 500])
    r = y - x @ np.linalg.lstsq(x[use], y[use], rcond=None)[0]
    ok = use[:-1] & use[1:] & (np.diff(t) < 2.1)
    diff = np.diff(r)[ok]
    white = np.std(diff, ddof=1) / np.sqrt(2)
    groups = np.floor(t / 20)
    values = []
    expected = []
    for j in np.unique(groups[use]):
        m = use & (groups == j)
        if sum(m) >= 8:
            values.append(r[m].mean())
            expected.append(white**2 / sum(m))
    # A 20 min exponential correlation has mean covariance about 0.74
    # over a full block. The floor is zero if no excess is resolved.
    red = np.sqrt(max(0.0, (np.var(values, ddof=1) - np.mean(expected)) / 0.74))
    assert len(values) > 15 and np.isfinite(white + red) and white > 0
    return white, red


def project(t, y, h, white, red):
    x = np.column_stack([np.ones(len(t)), t / 500])
    if red > 0:
        cov = red**2 * np.exp(-abs(t[:, None] - t) / 20) + np.eye(len(t)) * white**2
        z = solve_triangular(
            cholesky(cov, lower=True), np.column_stack([x, y, h.toarray()]), lower=True
        )
        x = z[:, :2]
        y = z[:, 2]
        h = z[:, 3:]
    else:
        y = y / white
        h = h.toarray() / white
    q = np.linalg.qr(x)[0]
    return h - q @ (q.T @ h), y - q @ (q.T @ y)


def events():
    table = pd.read_csv(BASE / "toi669_events.csv")
    table = table[table.label.isin(["b", "c"]) & ~table.adjacent]
    assert table.groupby("label").size().to_dict() == {"b": 18, "c": 7}
    for sec in SECTORS:
        with fits.open(raw / f"toi669_{sec}_lc.fits") as f:
            h = f[1].header
            assert f[0].header["TICID"] == TIC and f[0].header["SECTOR"] == sec
            assert h["TIMESYS"] == "TDB" and h["BJDREFI"] == 2457000
            assert abs(h["TIMEDEL"] * 86400 - 120) < 1e-6
            crowd = h["CROWDSAP"]
            d = f[1].data
            t = d["TIME"].astype(float)
            obs = np.column_stack([d["PDCSAP_FLUX"], d["SAP_FLUX"]]).astype(float)
            ok = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(obs).all(axis=1)
            ok &= np.isfinite(d["POS_CORR1"] + d["POS_CORR2"])
        with fits.open(raw / f"toi669_{sec}_tp.fits") as f:
            pix = f[1].data
            assert f[0].header["TICID"] == TIC and f[0].header["SECTOR"] == sec
            np.testing.assert_array_equal(d["CADENCENO"], pix["CADENCENO"])
            ok &= (pix["QUALITY"] == 0) & np.isfinite(pix["FLUX"]).all(axis=(1, 2))
        for row in table[table.sector == sec].itertuples():
            label = row.label
            p, e, _ = CLOCK[label]
            center = e + row.epoch * p
            other = CLOCK["b" if label == "c" else "c"]
            delta = t - center
            m = ok & (abs(delta) < 0.35) & (abs(phase(t, *other[:2])) > 1.8)
            assert sum(m) == row.points
            times = delta[m] * 1440
            base = np.median(obs[m][abs(times) > 150], axis=0)
            y = (1 - obs[m] / base) * 1e6
            shift = phase(center, *CLOCK2[label]) * 60
            yield row, times, y, crowd, shift


def compress():
    results = {}
    notes = []
    for row, t, y, crowd, shift in events():
        h = exposure(t)
        detail = {
            "label": row.label,
            "sector": row.sector,
            "epoch": row.epoch,
            "points": len(t),
        }
        for name in CASES:
            col = int(name == "aperture")
            white, red = noise(t, y[:, col])
            if name == "white":
                red = 0.0
            a = exposure(t + shift) if name == "alternate" else h
            if col:
                a = a * crowd
            u, v = project(t, y[:, col], a, white, red)
            key = (row.label, name)
            if key not in results:
                results[key] = [np.zeros((len(GRID), len(GRID))), np.zeros(len(GRID))]
            results[key][0] += u.T @ u
            results[key][1] += u.T @ v
            if name in ["corrected", "aperture"]:
                detail[name + "_white"] = white
                detail[name + "_red"] = red
        notes.append(detail)
    for (label, key), (w, r) in results.items():
        np.savez(raw / f"density_{label}_{key}.npz", w=w, r=r)
    pd.DataFrame(notes).to_csv("density_windows.csv", index=False, float_format="%.8g")


def normal(label, name="corrected"):
    with np.load(raw / f"density_{label}_{name}.npz") as d:
        return d["w"], d["r"]


if __name__ == "__main__":
    load()
    compress()
