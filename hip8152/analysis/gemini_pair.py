"""Compare October 2019 Gemini speckle reconstructions in both cameras."""

import warnings

import numpy as np
import pandas as pd
from astropy.io import fits
from retrieve import raw
from scipy.ndimage import maximum_filter
from scipy.signal import correlate

# Lester et al., arXiv 2106.13354, Table 1. (separation in arcsec, PA in deg)
BINARY = {
    245: ((1.206, 109.6), (0.990, 109.1)),
    364: ((0.405, 96.6), (0.384, 95.2)),
    1133: ((0.571, 102.4), (0.550, 102.1)),
    1189: ((1.005, 319.1), (0.984, 318.5)),
}
RED = (-13 - 83j) * 0.010953
CONTROLS = [262, 431, 444, 461, 626, 631, 880, 894, 938]
LEVELS = [187, 877, 1500, 3000, 10000, 20000, 40000]


def frame(toi, band):
    table = pd.read_csv("speckle.tsv", sep="\t")
    name = (
        "79274.fits"
        if (toi, band) == (266, 832)
        else table.loc[
            (table.toi == toi) & (table.band == band) & table.file.str.endswith("fits"),
            "file",
        ].item()
    )
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="The following header keyword is invalid.*"
        )
        a, h = fits.getdata(raw / name, header=True)
        assert int(h["FILTER"]) == band and h["OBJECT"].replace("_", "") == "TOI" + str(
            toi
        )
        assert h["DATE-OBS"].startswith("2019-10-")
        if toi in CONTROLS or toi == 266:
            assert h["DATE-OBS"] == "2019-10-15"
        scale = h["PIXSCL"]
    a = a.astype(float) / a.max()
    y0, x0 = np.unravel_index(a.argmax(), a.shape)
    y, x = np.indices(a.shape)
    xy = ((x - x0) + 1j * (y - y0)) * scale
    return a, xy, scale


def binary_vector(toi, band):
    im, xy, _ = frame(toi, band)
    # Brightest peak beyond the central halo. Binary speckles can be symmetric.
    z = xy.flat[np.where(abs(xy) > 0.25, im, -np.inf).argmax()]
    sep, pa = BINARY[toi][band == 562]
    angle = np.angle(z / 1j, deg=True) % 360
    delta = (angle - pa + 90) % 180 - 90
    return z, sep, pa, delta


def align():
    rows = []
    for k in BINARY:
        r, sr, _, dr = binary_vector(k, 832)
        b, sb, _, db = binary_vector(k, 562)
        # No use of TOI 266. Only identify control peaks consistent with Table 1.
        ok = (
            max(abs(abs(r) - sr), abs(abs(b) - sb)) < 0.05 and max(abs(dr), abs(db)) < 5
        )
        rows.append(
            {
                "toi": k,
                "r": r,
                "b": b,
                "r_sep": abs(r),
                "b_sep": abs(b),
                "r_pa_error": dr,
                "b_pa_error": db,
                "use": ok,
            }
        )
    table = pd.DataFrame(rows)
    used = table[table.use]

    # Estimate the relative camera angle modulo 180 degrees, checking parity.
    def solve(data):
        candidates = []
        for parity in [1, -1]:
            rr = data.r.to_numpy()
            z = data.b.to_numpy() / (rr if parity == 1 else rr.conj())
            step = np.mean((z / abs(z)) ** 2)
            rotation = np.exp(0.5j * np.angle(step))
            candidates.append((abs(step), parity, rotation))
        return max(candidates)[1:]

    def apply(p, rot, z):
        return rot * (z if p == 1 else z.conjugate())

    table["loo_arcsec"] = np.nan
    for i, row in used.iterrows():
        p, rot = solve(used.drop(i))
        z = apply(p, rot, row.r)
        table.loc[i, "loo_arcsec"] = min(abs(z - row.b), abs(z + row.b))
    assert len(used) >= 3 and table.loc[table.use, "loo_arcsec"].max() <= 0.05
    sign, rotation = solve(used)
    table["parity"] = sign
    table["rotation_deg"] = np.angle(rotation, deg=True)
    # Same-night check on an extra binary not used to determine rotation.
    check = []
    for band in [832, 562]:
        im, xy, _ = frame(894, band)
        check.append(xy.flat[np.where(abs(xy) > 0.25, im, -np.inf).argmax()])
    test = apply(sign, rotation, check[0])
    table["check_894_arcsec"] = min(abs(test - check[1]), abs(test + check[1]))
    return table.drop(columns=["r", "b"]), apply(sign, rotation, RED)


def scatter(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def rotated(score, xy, z):
    # Use positions equally spaced around the same ring, including the tested one.
    angles = np.arange(180)
    values = []
    near = abs(abs(xy) - abs(z)) <= 0.05
    coords = xy[near]
    vals = score[near]
    for w in z * np.exp(1j * np.deg2rad(angles)):
        inside = abs(coords - w) <= 0.05
        inside |= abs(coords + w) <= 0.05
        values.append(vals[inside].max())
    return np.mean(np.asarray(values) >= values[0] - 1e-10)


def fit(toi, band, z):
    im, xy, scale = frame(toi, band)
    y, x = np.unravel_index(im.argmax(), im.shape)

    def patch(y, x):
        return im[y - 6 : y + 7, x - 6 : x + 7]

    center = patch(y, x)
    kernel = center - center.mean()
    kernel /= np.sum(kernel**2)
    amp = correlate(im, kernel, mode="same")
    ann = (abs(xy) >= 0.85) & (abs(xy) < 0.95)
    noise = scatter(amp[ann])
    sn = (amp - np.median(amp[ann])) / noise
    row = {
        "toi": toi,
        "band_nm": band,
        "noise_ppm": noise * 1e6,
        "annulus_max": sn[ann].max(),
    }
    if toi != 266:
        return row, None
    if band == 832:
        where = abs(xy - z) < 1e-6
    else:
        where = np.minimum(abs(xy - z), abs(xy + z)) <= 0.05
    loc = np.unravel_index(np.where(where, sn, -np.inf).argmax(), sn.shape)
    dx, dy = loc[1] - x, loc[0] - y
    shape = np.corrcoef(patch(*loc).ravel(), center.ravel())[0, 1]
    limits = np.loadtxt(
        [
            s
            for s in (raw / ("79275.dat" if band == 832 else "79273.dat"))
            .read_text()
            .splitlines()
            if len(s.split()) == 4 and not s.startswith("#")
        ]
    )
    mag = limits[(limits[:, 0] <= abs(z)) & (limits[:, 1] > abs(z)), 3].item()
    target = {
        "band_nm": band,
        "radius": abs(z),
        "x_pred": z.real / scale,
        "y_pred": z.imag / scale,
        "dx": dx,
        "dy": dy,
        "contrast_limit_ppm": 1e6 * 10 ** (-0.4 * mag),
        "fit_ppm": 1e6 * amp[loc],
        "fit_score": sn[loc],
        "mirror_ppm": 1e6 * amp[y - dy, x - dx],
        "shape_corr": shape,
        "rotation_tail": rotated(sn, xy, z) if band == 562 else np.nan,
        "local_max": sn[loc] == maximum_filter(sn, 3)[loc],
    }
    return row, (target, amp, xy, ann, center, kernel)


def recovery(band, data, threshold):
    target, amp, xy, ann, center, kernel = data
    # Response of the fitted amplitude to a translated 13x13 copy of the core.
    response = correlate(center, kernel, mode="full")
    noise = scatter(amp[ann])
    med = np.median(amp[ann])
    r = target["radius"]
    records = []
    for ppm in LEVELS:
        good = 0
        for z in r * np.exp(1j * np.deg2rad(np.arange(0, 360, 5))):
            y, x = np.unravel_index(abs(xy - z).argmin(), xy.shape)
            trial = amp.copy()
            trial[y - 12 : y + 13, x - 12 : x + 13] += ppm * 1e-6 * response
            i = np.where(ann, trial, -np.inf).argmax()
            good += int(
                (trial.flat[i] - med) / noise > threshold
                and abs(xy.flat[i] - z) <= 0.05
            )
        records.append(
            {
                "band_nm": band,
                "flux_ppm": ppm,
                "recovered": good,
                "trials": 72,
                "cutoff": threshold,
            }
        )
    return records


def pairs():
    alignment, blue = align()
    controls = []
    results = []
    recover = []
    for band, z in [(832, RED), (562, blue)]:
        rows = [fit(k, band, z)[0] for k in CONTROLS]
        row, data = fit(266, band, z)
        controls.extend(rows + [row])
        threshold = max(t["annulus_max"] for t in rows)
        results.append(data[0])
        for omit in (False, True):
            cutoff = (
                threshold
                if not omit
                else max(t["annulus_max"] for t in rows if t["toi"] != 894)
            )
            for item in recovery(band, data, cutoff):
                recover.append(dict(omit_894=omit, **item))
    return {
        "alignment": alignment,
        "controls": pd.DataFrame(controls),
        "fit": pd.DataFrame(results),
        "recovery": pd.DataFrame(recover),
    }


if __name__ == "__main__":
    for name, df in pairs().items():
        print(name, df.round(4).to_string(index=False))
        df.to_csv("gem_" + name + ".csv", index=False, float_format="%.9g")
