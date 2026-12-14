"""Replay counts, orbit geometry, sign, sensitivity and independent event combinations."""

import numpy as np
import pandas as pd
from coverage35 import fit
from legacy_survey import BASE
from toi669_inputs import shape


def validate():
    tables = {}
    for suffix in [
        "inventory",
        "visits",
        "fits",
        "joint",
        "physics",
        "controls",
        "stress",
        "centers",
    ]:
        path = f"coverage35_{suffix}.csv"
        frame = pd.read_csv(path)
        pd.testing.assert_frame_equal(
            frame, pd.read_csv(BASE / path), rtol=1e-6, atol=1e-5
        )
        tables[suffix] = frame
    pred = tables["inventory"]
    v = pred[pred.group == "velocity"]
    assert len(v) == 66 and sum(v.potential > 0) == 11
    visits = tables["visits"]
    assert (
        visits.p.nunique() == 61 and visits.primary.sum() == 89 and len(visits) == 234
    )
    assert not visits.duplicated(["obs", "p"]).any()
    assert (visits.retained <= visits.inside).all()
    fits = tables["fits"].query("mode=='linear'")
    assert len(fits) == 89 and abs(fits.gain - 1).max() < 0.014
    joint = tables["joint"].query("mode=='linear'")
    assert len(joint) == 36 and sum(joint.n >= 2) == 24 and joint.z.max() < 2.23
    for r in joint.itertuples():
        rows = fits[fits.p == r.p]
        weights = rows.error**-2
        depth = np.average(rows.depth, weights=weights)
        err = max(weights.sum() ** -0.5, rows.depth.sem())
        np.testing.assert_allclose(
            [depth, err, depth / err], [r.depth, r.error, r.z], rtol=1e-7
        )
    assert joint.loc[joint.z.idxmax(), "tic"] == 27848472
    assert joint.loc[joint.expected_z.idxmax(), "tic"] == 16740101
    control = tables["controls"]
    assert len(control) == 9 and np.all(
        control.depth > 5 * control[["formal", "cluster"]].max(axis=1)
    )
    for row in tables["physics"].itertuples():
        assert row.h > row.circular_h and row.circular_limit < row.density
        e = row.required_e
        # Solve Kepler's equation by fixed point iteration from apoastron.
        mean = np.pi * row.h / (24 * row.p)
        anomaly = mean
        for _ in range(100):
            anomaly = mean - e * np.sin(anomaly)
        a = row.apastron_rstar / (1 + e)
        projected = a * np.sqrt(1 - e**2) * np.sin(anomaly)
        assert abs(projected - 1 - np.sqrt(row.ppm / 1e6)) < 1e-8
    # Unit normalization, sign and timing in a noiseless synthetic visit.
    t = 3000 + np.arange(-350, 350) / 1440
    clock = (1.21, 3000, 2.8)
    level = 74.0
    y = 1 - level * shape(t, clock) / 1e6
    toy = (
        t.min(),
        t,
        y,
        np.full(len(t), 1e-4),
        np.arange(len(t)) * 2 * np.pi / 98.77,
        np.sin(35 * t),
    )
    assert abs(fit(toy, clock, level)["depth"] - level) < 1e-6
    print(
        "Verified the CHEOPS selection, fixed-depth fits, orbital geometry and known planets."
    )


if __name__ == "__main__":
    validate()
