"""Recover the 6729 Å HIRES order from the original red CCD images."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256

import numpy as np
import pandas as pd
from astropy.io import fits
from moving669_orders import (
    FULL,
    C,
    air,
    fit_one,
    inventory,
    orders,
    peak,
    profile,
    raw,
    reference,
    shape,
)
from nirc2_inputs import request

MID = 6729


def load():
    d = inventory().query("deckname=='C2'").reset_index(drop=True)
    digests = pd.read_csv("moving669_raw.tsv", sep="\t").set_index("koaid").sha256
    assert len(digests) == 60 and set(d.koaid) == set(digests.index)

    def get(row):
        path = raw / row.koaid
        if path.exists():
            buf = path.read_bytes()
        else:
            buf = request(
                "cgi-bin/getKOA/nph-getKOA",
                {"return_mode": "json", "filehand": row.filehand},
            )
        if sha256(buf).hexdigest() != digests[row.koaid]:
            raise ValueError(row.koaid)
        if not path.exists():
            path.write_bytes(buf)

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(get, d.itertuples()))
    return d


def extract(row, width=3, center=594):
    with fits.open(raw / row.koaid) as f:
        h = f[0].header
        assert h["KOAID"] == row.koaid and h["IODIN"] and h["BINNING"] == "3,1"
        assert h["TARGNAME"] == "T000669" and h["DECKNAME"] == "C2"
        assert abs(float(h["MJD"]) - row.mjd) < 1 / 86400
        assert f[3].header["CCDLOC"] == "3" and f[3].shape == (4096, 713)
        a = f[3].data.astype(float)
    # Approximate ridge from the first exposure at dispersion row 2000.
    # Locate it in each subsequent image without using the candidate clock.
    off = np.arange(-11, 12)
    centers = np.arange(220, 4000, 75)
    z = (centers - 2000) / 1000
    root = np.rint(center - 12 * z - 1.25 * z * z).astype(int)
    cross = np.nanmedian(
        a[
            centers[:, None, None] + np.arange(-19, 20)[None, :, None],
            root[:, None, None] + off,
        ],
        axis=1,
    )
    pos = off[np.nanargmax(cross, axis=1)]
    ridge = root + pos
    keep = abs(pos) < 11
    for _ in range(3):
        coeff = np.polyfit(z[keep], ridge[keep], 3)
        dev = np.polyval(coeff, z) - ridge
        keep = abs(dev) < 1.6
    assert keep.sum() >= 42
    # The MAKEE wavelength vector refers to indices 0 through 4055.
    y = np.arange(4056)
    cen = np.polyval(coeff, (y - 2000) / 1000)
    grid = np.rint(cen).astype(int)
    col = np.arange(-13, 14)
    data = a[y[:, None], grid[:, None] + col]
    sky = np.nanmedian(data[:, abs(col) >= 9], axis=1)
    signal = data[:, abs(col) <= width] - sky[:, None]
    flux = np.sum(signal, axis=1)
    return flux, np.sqrt(np.mean(dev[keep] ** 2))


def waves(row, mid=6730):
    return next((air(w) for w, _ in orders(row, 3) if abs(w[2028] - mid) < 6), None)


def assemble(width=3):
    d = load()
    guide = profile(*reference(), MID, blur=0.9)
    fluxes = []
    wave = []
    info = []
    for row in d.itertuples():
        y, trace = extract(row, width)
        w = waves(row)
        fallback = w is None
        zero = 0.0
        if fallback:
            w = wave[0]
            u = C * np.log(w / MID)
            zero, cc = peak(shape(np.interp(FULL, u, y)), guide, 150)
            assert abs(zero) < 100 and cc > 0.7
            w = w * np.exp(-zero / C)
        item = fit_one(w, y, MID, guide)
        note = {
            "koaid": row.koaid,
            "trace_rms_px": trace,
            "median_dn": np.nanmedian(y[1200:2800]),
            "fallback": fallback,
            "coarse_kms": zero,
            "ok": item is not None,
        }
        if item:
            _, (cc, _v, shift, stretch, sd) = item
            note.update(correlation=cc, lag_kms=shift, stretch_kms=stretch, scatter=sd)
        info.append(note)
        fluxes.append(y)
        wave.append(w)
    table = pd.DataFrame(info)
    print(table.groupby(["fallback", "ok"]).size(), flush=True)
    print(
        table[["trace_rms_px", "correlation", "lag_kms", "stretch_kms", "scatter"]]
        .describe()
        .round(4),
        flush=True,
    )
    table.to_csv("moving669_raw.csv", index=False, float_format="%.8g")
    np.savez(raw / "moving669_raw.npz", wave=wave, flux=fluxes, t=d.t, block=d.block)


if __name__ == "__main__":
    assemble()
