"""Fixed telluric exclusions for the HIP 8152 ESPRESSO template experiment."""

import csv
from hashlib import sha256
from pathlib import Path
from astropy.io import fits
import numpy as np
import pandas as pd
from retrieve import retrieve, raw
from template_velocity import read_spectra, extract, BANDS
from spectral_tests import paired
from join import esps, table, fit


def lines():
    out = {}
    with open("hitran.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            retrieve(row)
            path = raw / row["file"]
            if sha256(path.read_bytes()).hexdigest() != row["sha256"]:
                raise ValueError(path)
            # Fixed-width HITRAN .par vacuum wavenumber and intensity at 296 K.
            out[row["file"]] = np.array(
                [
                    (1e8 / float(r[3:15]), float(r[15:25]))
                    for r in path.read_text().splitlines()
                ]
            ).T
    return out


def mask(w, berv, water, oxygen, limit):
    centers = np.concatenate(
        [water[0, water[1] >= limit], oxygen[0, oxygen[1] >= 1e-28]]
    )
    c = 299792.458
    beta = berv / c
    observed = (centers[:, None] * np.sqrt((1 + beta) / (1 - beta))).ravel()
    edges = np.zeros(len(w) + 1, dtype=int)
    np.add.at(edges, np.searchsorted(w, observed * (1 - 8 / c)), 1)
    np.add.at(edges, np.searchsorted(w, observed * (1 + 8 / c), side="right"), -1)
    return np.cumsum(edges[:-1]) > 0


def joint(v, hi, berv):
    d = pd.concat([hi, v], ignore_index=True)
    z = np.r_[np.zeros(len(hi)), (berv - berv.mean()) / berv.std()]
    b, se, *_ = fit(d, output=False)
    m, err, *_ = fit(d, output=False, covariate=z)
    return dict(
        joint_K=b[-1],
        error=se[-1],
        with_berv_K=m[-1],
        with_berv_error=err[-1],
        berv_slope=m[-4] / berv.std(),
        slope_err=err[-4] / berv.std(),
    )


def run():
    hi, eso = table(), esps().reset_index(drop=True)
    headers = sorted(
        [fits.getheader(p) for p in Path("raw").glob("*.head")],
        key=lambda h: h["ESO QC BJD"],
    )
    berv = np.array([h["ESO QC BERV"] for h in headers])
    w, t, y, e = read_spectra()
    np.testing.assert_allclose(t, eso.BJD, rtol=0, atol=1e-7)
    assert 1 < np.ptp(berv) < 65
    data = lines()
    fits_out, checks = [], []
    for label, limit in [("original", None), ("standard", 1e-25), ("strict", 1e-26)]:
        if limit is None:
            remove = np.zeros_like(w, dtype=bool)
            base = extract((w, t, y, e))
            vels = base
        else:
            remove = mask(w, berv, **data, limit=limit)
            vels = extract((w, t, y, np.where(remove, np.nan, e)))
        for band, (left, right) in BANDS.items():
            v = vels[vels.band == band].reset_index(drop=True)
            ref = base[base.band == band].reset_index(drop=True)
            b, se, *_ = fit(v, output=False)
            key = dict(mask=label, band=band)
            fits_out.append(
                dict(
                    **key,
                    masked_fraction=remove[(w >= left) & (w < right)].mean(),
                    median_blocks=v.blocks.median(),
                    gain=np.polyfit(v.injected, v.recovered, 1)[0],
                    scatter=np.std(v.recovered - v.injected),
                    formal=v.e_RVel.median(),
                    esp_K=b[-1],
                    esp_err=se[-1],
                    **joint(v, hi, berv),
                )
            )
            checks.append(dict(**key, relative_to="ESO", **paired(v, eso, berv)))
            if limit is not None:
                checks.append(
                    dict(**key, relative_to="original", **paired(v, ref, berv))
                )
            if band == "red_check":
                primary = vels[vels.band == "primary"].reset_index(drop=True)
                checks.append(
                    dict(**key, relative_to="primary", **paired(v, primary, berv))
                )
    for suffix, rows in [("fits", fits_out), ("checks", checks)]:
        d = pd.DataFrame(rows)
        print(d.round(4).to_string(index=False))
        d.to_csv("atmosphere_" + suffix + ".csv", index=False, float_format="%.7g")


if __name__ == "__main__":
    run()
