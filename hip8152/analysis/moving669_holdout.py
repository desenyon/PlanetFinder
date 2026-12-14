"""Check frozen rotating-star blends in three previously unused wavelength ranges."""

import numpy as np
import pandas as pd
from moving669_orders import CORE, fit_one, profile, raw, reference
from moving669_raw import extract, load, waves
from moving669_recovery import ratio
from moving669_red import analysis, apply, estimate, inject, template
from moving669_scan import tracks

ORDERS = {6605: 648, 7430: 285, 7753: 141}


def collect():
    obs = load()
    reference_star = reference()
    info = []
    usable = {}
    for mid, column in ORDERS.items():
        guide = profile(*reference_star, mid, blur=0.9)
        template("GJ887", 2, mid)
        orders = {}
        for i, row in enumerate(obs.itertuples()):
            w = waves(row, mid)
            if w is None:
                continue
            y, trace = extract(row, center=column)
            fit = fit_one(w, y, mid, guide)
            if fit is None:
                continue
            d, (cc, _, lag, stretch, sd) = fit
            info.append(
                {
                    "mid": mid,
                    "index": i,
                    "koaid": row.koaid,
                    "cc": cc,
                    "lag": lag,
                    "stretch": stretch,
                    "trace": trace,
                    "sd": sd,
                }
            )
            orders[i] = w, y, d, lag
        usable[mid] = orders
        print(mid, len(orders), flush=True)
    common = sorted(set.intersection(*(set(q) for q in usable.values())))
    print("Common", len(common), flush=True)
    table = pd.DataFrame(info)
    table["common"] = table["index"].isin(common)
    print(table.groupby("mid")[["cc", "lag", "stretch", "trace", "sd"]].median())
    table.to_csv("moving669_held_orders.csv", index=False, float_format="%.8g")
    out = {"time": obs.t.values[common], "block": obs.block.values[common]}
    for mid in ORDERS:
        for name, values in zip(
            ["wave", "flux", "aligned", "lag"], zip(*(usable[mid][j] for j in common))
        ):
            out[f"{mid}_{name}"] = np.array(values)
    np.savez(raw / "moving669_held.npz", **out)


def contributions(y, added, pattern, clip):
    q, mask, w = analysis(y)
    if clip:
        # Remove wavelengths with excess scatter across visits. This can
        # suppress variable telluric residuals and other detector defects.
        value = apply(y, q, mask, w) * np.sqrt(w[:, None])
        scatter = 1.4826 * np.median(abs(value - np.median(value, axis=0)), axis=0)
        mask = mask & (scatter < 1.5 * np.median(scatter))[None, :]
    # Keep the weight on the observed night when permuting the model.
    z, a, m = [apply(x, q, mask, w) for x in (y, added, pattern)]
    cross = (z * w[:, None]) @ m.T
    return tuple(x * np.sqrt(w[:, None]) for x in (z, a, m)), mask.mean(), cross


def measure():
    from moving669_red import summarize

    with np.load(raw / "moving669_held.npz") as d:
        data = dict(d)
    t, block = data["time"], data["block"]
    candidates = pd.read_csv("moving669_rotating_eclipse.csv").query(
        "line_ok and regime=='expanded' and total_loss<=9"
    )
    assert len(candidates) == 4
    guides = {mid: profile(*reference(), mid, blur=0.9) for mid in ORDERS}
    rows = []
    for r in candidates.itertuples():
        v = tracks(t, np.array([[1, r.K_kms, r.offset_kms]]))[0]
        for label, ppm in [("minimum", r.low_ppm), ("fit", r.ppm)]:
            fraction = ppm / 1e6

            def record(selection, clip, keep, result, r=r, label=label, ppm=ppm):
                rows.append(
                    dict(
                        order=selection,
                        trim=clip,
                        kept=keep,
                        level=label,
                        model_ppm=ppm,
                        rotation_kms=r.rotation_kms,
                        offset_kms=r.offset_kms,
                        **result,
                    )
                )

            combined = {False: [], True: []}
            for mid in ORDERS:
                w, y, base, lag = [
                    data[f"{mid}_{k}"] for k in ["wave", "flux", "aligned", "lag"]
                ]
                line = template("GJ887", r.rotation_kms, mid)
                color = ratio(mid, 3700)
                pattern = line(CORE - v[:, None]) * color
                raised = inject(w, y, guides[mid], lag, v, line, color, fraction, mid)
                for clip, pieces in combined.items():
                    term, keep, cross = contributions(base, raised, pattern, clip)
                    pieces.append((term, keep, cross))
                    result = summarize(
                        *term, np.ones(len(t)), block, fraction, cross=cross
                    )
                    record(str(mid), clip, keep, result)
                    if not clip:
                        direct = estimate(base, raised, pattern, block, fraction)
                        for k in direct:
                            np.testing.assert_allclose(
                                result[k], direct[k], rtol=1e-6, atol=1e-7
                            )
            # Concatenate whitened orders by night. A single set of
            # shuffles and influence sums then accounts for shared visits.
            for clip, values in combined.items():
                for omit in [None, *ORDERS]:
                    terms, keeps, matrices = zip(
                        *(value for key, value in zip(ORDERS, values) if key != omit)
                    )
                    total = [np.hstack(parts) for parts in zip(*terms)]
                    result = summarize(
                        *total, np.ones(len(t)), block, fraction, cross=sum(matrices)
                    )
                    record(
                        "all" if omit is None else f"omit{omit}",
                        clip,
                        np.mean(keeps),
                        result,
                    )
            print(r.rotation_kms, r.offset_kms, label, flush=True)
    table = pd.DataFrame(rows)
    table.to_csv("moving669_holdout.csv", index=False, float_format="%.9g")
    print(
        table.query("order=='all'")[
            [
                "level",
                "rotation_kms",
                "offset_kms",
                "trim",
                "kept",
                "model_ppm",
                "gain",
                "light_ppm",
                "error_ppm",
                "model_difference",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    collect()
    measure()
