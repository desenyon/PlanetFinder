"""Predict line strengths for the velocity-compatible contaminants."""

import numpy as np
import pandas as pd
from density_likelihood import BASE
from moving669_bias import evaluate
from moving669_orders import INJECT, SEARCH, raw
from moving669_recovery import sensitivity
from moving669_scan import correlations, data, grid, operator, permute, tracks


def validate():
    d, g, spec = data()
    models = grid()
    block = d.block.to_numpy()
    vv = tracks(d.t.to_numpy(), models)
    dist, sd = permute(correlations(d, g, spec), vv, block)
    table = evaluate().query("delta_chi2<=9").copy()
    np.testing.assert_allclose(
        table.delta_chi2,
        table.floor + table.curvature * (table.fraction - table.unconstrained) ** 2,
        atol=1e-8,
    )
    assert (table.low <= table.high).all() and len(table) == 374
    kc = pd.read_csv(BASE / "extra669_contrast.csv").query("band=='Kcont'")
    results = []
    summary = []
    for k, name in enumerate(INJECT):
        a = table[table.template == name].copy()
        ids = a["index"].to_numpy()
        # Only score the registered track. The test template for each case
        # maximizes response to the synthetic signal, irrespective of the data peak.
        op = operator(vv[ids])
        resp = sensitivity(d, g, spec, k, models[ids], sd[:, ids], op)[1]
        response = resp[np.arange(len(ids)), :, np.arange(len(ids))]
        h = response.argmax(axis=1)
        slope = response[np.arange(len(ids)), h]
        assert np.min(slope) > 0
        scores = dist[:, h, ids]
        lower = np.quantile(scores[1:], 0.01, axis=0, method="lower")
        a["slope"] = slope
        a["test_template"] = np.array(SEARCH)[h]
        a["score"] = scores[0]
        a["lower"] = lower
        a["line_max"] = (scores[0] - lower) / slope
        a["line_compatible"] = a.low <= a.line_max
        a["line_at_best"] = a.fraction <= a.line_max
        # Approximate K magnitude contrast at the faintest allowed fraction.
        a["K_mag"] = -2.5 * np.log10(a.infrared_ratio * a.low / (1 - a.low))
        for sign in [-1, 1]:
            sub = a[np.sign(a.K_kms) == sign]
            allowed = sub[sub.line_compatible]
            row = {
                "template": name,
                "sign": sign,
                "models": len(sub),
                "best_light": sum(sub.line_at_best),
                "some_light": len(allowed),
            }
            for sep, label in [
                (0.1, "at_100mas"),
                (0.2, "at_200mas"),
                (0.5, "at_500mas"),
            ]:
                row[label] = sum(
                    allowed.K_mag > np.interp(sep, kc.separation_as, kc.dmag)
                )
            summary.append(row)
        results.append(a)
    out = pd.concat(results)
    out[out.line_compatible].to_csv(raw / "moving669_allowed.csv", index=False)
    sub = out[out.K_kms > 0].copy()
    assert len(sub) == 39 and all(sub.multiplier == 1)
    sub.to_csv(raw / "moving669_positive.csv", index=False)
    table = pd.DataFrame(summary)
    print(table.to_string(index=False))
    table.to_csv("moving669_limits.csv", index=False)
    sub[
        [
            "template",
            "K_kms",
            "offset_kms",
            "low",
            "fraction",
            "high",
            "delta_chi2",
            "test_template",
            "score",
            "slope",
            "lower",
            "line_max",
            "K_mag",
        ]
    ].to_csv("moving669_positive.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    validate()
