"""Register the untested HIRES orders to FEROS away from telluric lines."""

import numpy as np
import pandas as pd
from astropy.io import fits
from moving669_orders import CORE, FULL, C, shape
from moving669_raw import extract, load, waves
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from shape_fetch import check, path
from sky42 import ORDERS, acquire, anchor, calibrate, clean, sky


def normalize(w, y, mid):
    x = C * np.log(w / mid)
    keep = np.isfinite(y) & (y > 0)
    x = x[keep]
    if len(x) < 2000 or x[0] > FULL.min() or x[-1] < FULL.max():
        return None
    return shape(np.interp(FULL, x, y[keep]))


def register(y, guide, mask):
    # The high-order dispersion is fixed by the public MAKEE solution.
    # Correct an offset and a linear stretch against the primary star.
    a = CubicSpline(FULL, y)
    g = CubicSpline(FULL, guide)
    x = CORE[mask]
    u = x / 1200
    trial = np.arange(-15.0, 16.0)
    target = g(x)
    matrix = a(x[None, :] + trial[:, None])
    corr = (
        (matrix - matrix.mean(axis=1)[:, None])
        @ (target - target.mean())
        / len(x)
        / matrix.std(axis=1)
        / target.std()
    )
    j = np.argmax(corr)
    lag = np.full(len(x), trial[j])
    use = np.ones(len(x), bool)
    for _ in range(5):
        signal = a(x + lag)
        grad = a(x + lag, 1)
        design = np.column_stack(
            [target, target * u, np.ones_like(u), u, grad, u * grad]
        )
        beta = np.linalg.lstsq(design[use], signal[use], rcond=None)[0]
        delta = beta[-2] + u * beta[-1]
        lag -= np.clip(delta, -1.5, 1.5)
        resid = signal - design @ beta
        scale = 1.4826 * np.median(abs(resid[use] - np.median(resid[use])))
        use = abs(resid) < 5 * scale
    fine = np.polyval(np.polyfit(u, lag, 1), CORE / 1200)
    out = a(CORE + fine)
    cc = np.corrcoef(out[mask], target)[0, 1]
    return out, {
        "shift": np.mean(fine),
        "maximum": max(abs(fine)),
        "cc": cc,
        "stretch": np.ptp(fine),
        "scatter": scale,
    }


def collect():
    acquire()
    visits = load()
    check(visits)
    atm = sky()
    anchor(atm).to_csv("sky42_atmosphere.csv", index=False, float_format="%.10g")
    lag, pairs = calibrate()
    kept = {}
    coverage = []
    log = []
    for mid, column in ORDERS.items():
        mask = clean(mid, atm)
        guide, model = pairs[mid]
        group = {}
        n_wave = 0
        if mask.sum() >= 180:
            for j, row in enumerate(visits.itertuples()):
                w = waves(row, mid)
                if w is None:
                    continue
                n_wave += 1
                correction = fits.getheader(path(row, 3))["HELIOVEL"]
                assert abs(correction) < 35
                y, trace = extract(row, center=column)
                f = normalize(w, y, mid)
                if f is None:
                    continue
                out, s = register(f, guide, mask)
                ok = s["cc"] >= 0.45 and s["maximum"] < 10
                log.append(
                    dict(
                        mid=mid,
                        index=j,
                        koaid=row.koaid,
                        helio=correction,
                        trace=trace,
                        accepted=ok,
                        **s,
                    )
                )
                if ok:
                    group[j] = (out, w, y, s["shift"])
        coverage.append(
            {
                "mid": mid,
                "column": column,
                "clean": mask.sum(),
                "total": len(CORE),
                "screened": mask.sum() >= 180,
                "wavelengths": n_wave,
                "accepted": len(group),
                "used": len(group) >= 40,
                "template_lag": lag,
            }
        )
        if len(group) >= 40:
            kept[mid] = group, guide, model, mask
        print(mid, mask.sum(), n_wave, len(group), flush=True)
    eligible = pd.DataFrame(coverage)
    eligible.to_csv("sky42_coverage.csv", index=False, float_format="%.10g")
    pd.DataFrame(log).to_csv("sky42_orders.csv", index=False, float_format="%.10g")
    return visits, kept


def inject(group, mid, velocity, template, color, level, guide, mask):
    out = []
    for (aligned, w, y, shift), v in zip(group.values(), velocity):
        xx = np.clip(C * np.log(w / mid) - shift - v, FULL.min(), FULL.max())
        cont = gaussian_filter1d(np.nan_to_num(y), 56)
        add = y * (1 - color * level) + color * level * cont * (1 + template(xx))
        injected, _ = register(normalize(w, add, mid), guide, mask)
        out.append(injected)
    return np.array(out)


if __name__ == "__main__":
    collect()
