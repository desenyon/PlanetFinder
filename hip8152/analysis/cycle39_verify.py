"""Check TOI-707 clock arithmetic, event selection, fits, and position controls."""

import numpy as np
import pandas as pd
from legacy_survey import BASE
from toi707_events import measure
from toi707_inputs import SIGNAL
from toi707_pixels import HOST


def run():
    tables = {}
    for key in [
        "coverage",
        "edges",
        "events",
        "joint",
        "null",
        "position",
        "pixel_events",
    ]:
        file = f"toi707_{key}.csv"
        d = tables[key] = pd.read_csv(file)
        pd.testing.assert_frame_equal(d, pd.read_csv(BASE / file), rtol=1e-6, atol=1e-5)
    cov = tables["coverage"].query("body=='candidate'")
    p, e, h = SIGNAL
    assert cov.k.tolist() == list(range(94))
    np.testing.assert_allclose(cov.mid, e + p * cov.k, rtol=0, atol=1.0e-7)
    assert cov.accept.sum() == 27 and (cov.retained > 0).sum() == 28
    assert cov.accept.eq(
        (cov.retained >= h * 15) & (cov.before >= 30) & (cov.after >= 30)
    ).all()
    assert not tables["edges"].query("product=='TESSCut'").active.any()
    assert not tables["edges"].query("product=='QLP'").inside.any()
    events = tables["events"]
    primary = events[
        (events.degree == 1) & (events.flux == "PDCSAP") & (events.body == "candidate")
    ]
    assert primary.k.tolist() == cov[cov.accept].k.tolist()
    assert abs(primary.gain - 1).max() < 0.01 and sum(primary.depth > 0) == 25
    fit = (
        tables["joint"]
        .query("sample=='full' and degree==1 and flux=='PDCSAP'")
        .set_index("body")
    )
    w = primary.error.to_numpy() ** -2
    y = primary.depth.to_numpy()
    row = fit.loc["candidate"]
    np.testing.assert_allclose(
        [
            np.average(y, weights=w),
            max(w.sum() ** -0.5, y.std(ddof=1) / np.sqrt(len(y))),
        ],
        [row.depth, row.uncertainty],
    )
    left = [np.average(np.delete(y, j), weights=np.delete(w, j)) for j in range(len(y))]
    np.testing.assert_allclose([min(left), max(left)], [row.leave_min, row.leave_max])
    assert fit.loc["b", "snr"] > 10 and row.snr > 8
    assert tables["null"].higher.item() == 0 and tables["null"].matched.item() == 406
    summary = (
        tables["position"]
        .query(f"sample=='all' and mode=='pointing' and source=={HOST}")
        .set_index("body")
    )
    assert np.hypot(summary.loc["b", "best_east"], summary.loc["b", "best_north"]) < 5
    assert (
        summary.loc["candidate", "events"] == 27
        and abs(summary.loc["candidate", "model_depth"] - row.depth) < row.uncertainty
    )
    # Independent depth check in a sloping window, with nonuniform uncertainties.
    x = np.arange(-210, 211) / 30
    z = np.maximum(0, np.minimum(1, (h / 2 - np.abs(x)) / (h * 0.16)))
    for amplitude in [-185.0, 185.0]:
        obs = 1 + (25 * x - amplitude * z) / 1e6
        result, _ = measure(x, obs, 1.0e-3 * (1 + 0.02 * x), z, h, 185.0)
        assert abs(result["depth"] - amplitude) < 1.0e-5
    print(
        "Verified ephemeris, dual-signed injections, leave-one-out results, edges and b localization."
    )


if __name__ == "__main__":
    run()
