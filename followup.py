"""Estimate periods from separate sectors and evaluate the two additional leads."""

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from ffi import extract
from pixels import difference
from vet import fit, measure, predictions, windows


def evaluate(tic, sectors, extra, p, e, h):
    prefix = f"{tic}_"
    base = windows(tic=tic, sectors=sectors)
    data = base + extra
    print("TIC", tic, "SPOC fit")
    original, _ = fit(base, p, e, h)
    later = extra
    if tic == 293563017:
        # Search a period interval around the short-baseline SPOC detection.
        t, y, dy = np.hstack(
            [np.array([t, y, np.full_like(y, sig)]) for s, t, y, sig in extra]
        )
        r = BoxLeastSquares(t, y, dy).power(
            np.linspace(12.66, 12.72, 2001), [0.10, 0.14, 0.18], objective="snr"
        )
        i = r.power.argmax()
        p = r.period[i]
        e = r.transit_time[i] + round((e - r.transit_time[i]) / p) * p
        print("FFI only BLS", p, e, r.power[i], r.depth[i])
        # Retrospective check using just S4 and S42-43 for the training fit.
        grid = np.linspace(12.67, 12.71, 801)

        def score(period):
            d, err = measure(extra[:1], period, original[1], h)
            return d / err

        vals = []
        for period in grid:
            try:
                vals.append(score(period))
            except ZeroDivisionError:
                vals.append(-np.inf)
        seed = grid[np.argmax(vals)]
        original, _ = fit(base + extra[:1], seed, original[1], h)
        later = extra[1:]
    else:
        p, e, h = original[:3]
    print("later fixed-ephemeris check", measure(later, *original[:3]))
    print("combined fit")
    (p, e, h, d), cov = fit(data, p, e, h)
    np.savez(f"results/{prefix}fit.npz", p=p, e=e, h=h, d=d, cov=cov)
    print("all", measure(data, p, e, h, save=True, prefix=prefix))
    print("SPOC only", measure(base, p, e, h))
    print("SAP only", measure(windows("SAP_FLUX", tic, sectors), p, e, h))
    print("FFI only", measure(extra, p, e, h))
    print("opposite", measure(data, p, e, h, p / 2))
    stats = []
    for shift in np.linspace(0.45, p - 0.45, 240):
        try:
            a, b = measure(data, p, e, h, shift)
        except ZeroDivisionError:
            continue
        stats.append([shift, a, b, a / b])
    ctrl = pd.DataFrame(stats, columns=["shift_days", "ppm", "formal_error", "ratio"])
    print("controls", ctrl.ratio.describe())
    ctrl.to_csv(f"results/{prefix}controls.csv", index=False)
    gaia = pd.read_csv(f"data/{tic}-gaia.csv")
    ra, dec = gaia.iloc[0][["ra", "dec"]]
    predictions(p, e, h, cov, ra, dec, prefix)
    for s in sectors:
        diff, err, ref, w = difference(s, p, e, h, tic)
        stars = w.all_world2pix(gaia[["ra", "dec"]].values, 0)
        peak = np.unravel_index(np.nanargmax(diff / err), diff.shape)[::-1]
        print("pixels", s, stars[0].round(2), peak)
        np.savez(
            f"results/{prefix}diff{s}.npz", diff=diff, err=err, ref=ref, stars=stars
        )


if __name__ == "__main__":
    evaluate(
        293563017,
        [42, 43],
        [extract(293563017, s) for s in [4, 70, 97]],
        12.6883,
        2455.51,
        4,
    )
    evaluate(
        437259912, [9, 63, 90], [extract(437259912, 100, 2.3)], 11.5377, 1549.24, 1.84
    )
