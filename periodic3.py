"""Look for simple repeating stellar variations and compare predictions at shorter periods."""

import numpy as np
import pandas as pd

from assess3 import measure, stat
from hunt3 import R, observations


def check(r):
    obs = observations(r.tic) + observations(r.tic, True)
    intervals = []
    for s, t, y, sig in obs:
        m = abs(y) < 5 * sig
        intervals.append(np.array([t[m], y[m], np.full(m.sum(), sig)]))
    t, y, u = np.hstack(intervals)
    out = []
    for j in range(1, 13):
        freq = j / r.p
        mat = np.stack(
            [
                np.ones(len(t)),
                np.sin(2 * np.pi * t * freq),
                np.cos(2 * np.pi * t * freq),
            ],
            axis=1,
        )
        coef = np.linalg.lstsq(mat / u[:, None], y / u, rcond=None)[0]
        amplitude = np.linalg.norm(coef[1:])
        noise = np.sqrt(2 / np.sum(1 / u**2))
        new = []
        for s, x, z, sig in obs:
            q = (
                z
                - coef[1] * np.sin(2 * np.pi * x * freq)
                - coef[2] * np.cos(2 * np.pi * x * freq)
            )
            new.append((s, x, q, sig))
        d, err = stat(measure(new, r.p, r.epoch, r.h))
        out.append([r.tic, r.p, j, r.p / j, amplitude, amplitude / noise, d, d / err])
    return out


if __name__ == "__main__":
    d = pd.concat([pd.read_csv(f) for f in R.glob("held_*.csv")])
    a = [x for r in d.query("test_snr>2").itertuples() for x in check(r)]
    df = pd.DataFrame(
        a,
        columns="tic days multiple harmonic amplitude ratio remaining remaining_ratio".split(),
    )
    df.to_csv(R / "periodic.csv", index=False)
    print(
        df.sort_values("ratio", ascending=False)
        .drop_duplicates(["tic", "days"])
        .round(4)
        .to_string(index=False)
    )
