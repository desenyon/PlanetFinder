"""Exercise the folding code with labelled synthetic dips in real training light curves."""

import numpy as np
import pandas as pd

from assess3 import measure, stat
from hunt3 import R, binned, fold, observations
from inspect_lc import phase
from vet import model


def inject(tic, p, h, lo, hi, width, minutes):
    obs = observations(tic)
    e = obs[0][1][0] + 0.35 * p
    d = 18 * stat(measure(obs, p, e, h))[1]
    sim = []
    for s, t, y, sig in obs:
        sim.append((s, t, y - d * model(phase(t, p, e) * 24, h), sig))
    t, y, w = binned(sim, minutes / 1440)
    periods = np.exp(np.arange(np.log(lo), np.log(hi), 0.41 * width / 24 / np.ptp(t)))
    q, x, _, _ = fold(t - t.min(), y, w, periods, width / 24)
    j = q.argmax()
    best = periods[j]
    err = np.max(abs(phase(e + p * np.rint((t - e) / p), best, t.min() + x[j]))) * 24
    print(tic, p, best, err, q[j], flush=True)
    return [tic, p, h, d, best, err, q[j], err < h * 0.5]


if __name__ == "__main__":
    rows = [
        inject(10837041, *c)
        for c in [
            (0.35311, 0.81, 0.235, 0.63, 0.82, 10),
            (1.25042, 1.3, 0.63, 1.6, 1.12, 12),
            (3.67321, 1.95, 1.6, 4, 1.52, 15),
            (7.2339, 2.5, 4, 10, 2.08, 18),
            (16.552, 3.0, 10, 22, 2.65, 20),
        ]
    ]
    pd.DataFrame(
        rows,
        columns="tic injected_days hours synthetic_ppm recovered_days max_drift_hours score pass".split(),
    ).to_csv(R / "injections.csv", index=False)
