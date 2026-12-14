"""FEROS pair precision and sensitivity to extraction and lamp transfer."""

import numpy as np
import pandas as pd

from feros import BANDS, C, chunk, mad, predict, reference, scan, spectrum
from feros_fetch import REFERENCES
from shared_orders import extract, lamp_frame


def measure(orders, ref, mode):
    rows = []
    for j, x, err, flux, shifts in orders:
        w = np.exp(x / C)
        for lower in range(4200, 5700, 25):
            m = np.flatnonzero((w >= lower) & (w < lower + 25))
            m = m[(m >= 410) & (m < 3686)]
            if len(m) < 200:
                continue
            if (flux[mode][:, m] <= 0).mean(axis=1).max() > 0.1:
                continue
            fit = []
            scores = []
            for y, s in zip(flux[mode], shifts):
                y = y[m] / np.median(y[m])
                u = x[m] + s
                v, se, scale = chunk(u, y, ref)
                fit.append([v, se])
                scores.append(np.corrcoef(np.clip(y, 0, 2), ref(u))[0, 1])
            # Shift only the fitted stellar component of the second exposure.
            # Preserve continuum, residuals, lamp and the exact detector sampling.
            inject = []
            for step in (-100, 100):
                fake = y + scale * (ref(u - v - step) - ref(u - v))
                inject.append(chunk(u, fake, ref)[0] - v)
            (a, e), (b, f) = fit
            rows.append(
                {
                    "order": j,
                    "score1": scores[0],
                    "score2": scores[1],
                    "grid_err_px": err,
                    "lower": lower,
                    "v1": a,
                    "v2": b,
                    "diff": b - a,
                    "error": np.hypot(e, f),
                    "minus": inject[0],
                    "plus": inject[1],
                }
            )
    return pd.DataFrame(rows)


def stats(chunks, lines, band, d, ref, mode):
    lo, hi = BANDS[band]
    a = chunks[(chunks.lower >= lo) & (chunks.lower < hi)]
    lamp = lines[(lines[:, 1] >= lo) & (lines[:, 1] < hi)]
    # Resample whole orders, including their lamp measurements. The lamp
    # shares a detector but has a separate fiber and independent optics.
    orders = np.unique(a.order)
    pieces = []
    for j in orders:
        v = a[a.order == j]
        w = v.error**-2
        l = lamp[lamp[:, 0] == j, 2]
        assert len(l) >= 3
        pieces.append([w.sum(), w @ v["diff"], np.median(l)])
    parts = np.array(pieces)

    def combine(samples):
        wt, diff, drift = np.moveaxis(samples, -1, 0)
        mean = diff.sum(axis=-1) / wt.sum(axis=-1)
        offset = np.median(drift, axis=-1)
        return mean, offset, mean - offset

    uncorrected, lamp_shift, final = combine(parts)
    rng = np.random.default_rng(8152)
    boot = combine(parts[rng.integers(len(parts), size=(10000, len(parts)))])
    w = a.error**-2
    err = 1 / np.sqrt(w.sum())
    scatter = boot[2].std(ddof=1)
    known = d.b.diff().iloc[-1] + d.c.diff().iloc[-1]
    pred = d.d.diff().iloc[-1]
    return {
        "template": ref,
        "extraction": mode,
        "band": band,
        "orders": len(parts),
        "chunks": len(a),
        "max_grid_mad_px": a.grid_err_px.max(),
        "native_corr1": a.score1.median(),
        "native_corr2": a.score2.median(),
        "lamp_lines": len(lamp),
        "lamp_mps": lamp_shift,
        "lamp_mad": mad(lamp[:, 2]),
        "uncorrected_mps": uncorrected,
        "corrected_mps": final,
        "formal_mps": err,
        "order_bootstrap_mps": scatter,
        "bc_mps": known,
        "residual_mps": final - known,
        "predicted_d_mps": pred,
        "optimistic_snr": abs(pred) / max(err, scatter),
        "minus100": w @ a.minus / w.sum(),
        "plus100": w @ a.plus / w.sum(),
    }


def main():
    d = predict()
    first = reference(REFERENCES[0])
    checks = np.array([scan(spectrum(r), first) for r in d.itertuples()])
    d[["peak_mps", "peak_corr", "off_corr"]] = checks
    print(d.to_string(index=False), flush=True)
    d.to_csv("feros_visits.csv", index=False, float_format="%.12g")
    orders, lines, sky = extract(d)
    rows = []
    for name, mode in [
        (REFERENCES[0], "1051"),
        (REFERENCES[1], "1051"),
        (REFERENCES[0], "1041"),
    ]:
        ref = first if name == REFERENCES[0] else reference(name)
        a = measure(orders, ref, mode)
        for band in BANDS:
            rows.append(stats(a, lines, band, d, name, mode))
    out = pd.DataFrame(rows)
    out["rebinned_lamp_mps"] = out.band.map(
        {k: lamp_frame(sky, v) for k, v in BANDS.items()}
    )
    print(out.round(3).to_string(index=False))
    out.to_csv("feros_pair.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main()
